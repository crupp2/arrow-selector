import sys

import matplotlib.pyplot as plt
import numpy as np
import pint
from matplotlib import patches
from pint.testing import assert_allclose
from scipy.optimize import brentq

# Initialize Pint unit registry
ureg = pint.UnitRegistry()
Q_ = ureg.Quantity


class solver_params:
    def __init__(self, mu_1, mu_2, xi_1, xi_2):
        self.mu_1 = mu_1
        self.mu_2 = mu_2
        self.xi_1 = xi_1
        self.xi_2 = xi_2


# ==========================================
# 1. Helper Functions
# ==========================================
def calculate_ei_from_spine(L_s, F_s, spine_thou):
    """Computes flexural rigidity (EI) from a static 2-point spine test."""
    L_q = L_s if isinstance(L_s, Q_) else Q_(L_s, "inch")
    F_q = F_s if isinstance(F_s, Q_) else Q_(F_s, "lbf")
    delta_q = (
        spine_thou.to("inch")
        if isinstance(spine_thou, Q_)
        else Q_(spine_thou * 0.001, "inch")
    )
    if delta_q.magnitude <= 0:
        raise ValueError("Spine deflection must be strictly positive.")
    return ((F_q * (L_q**3)) / (48.0 * delta_q)).to("lbf * inch**2")


def calculate_matched_spine(target_freq, rho_linear, L, lam_1, L_s, F_s):
    """Solves for static spine (in thousandths of an inch) so Mode 1 frequency equals target_freq."""
    freq_hz = (
        target_freq.to("Hz").magnitude
        if isinstance(target_freq, Q_)
        else float(target_freq)
    )
    if freq_hz <= 0 or not np.isfinite(freq_hz):
        return np.nan

    rho_si = rho_linear.to("kg / meter").magnitude
    L_si = L.to("meter").magnitude

    EI_req_si = rho_si * ((2.0 * np.pi * freq_hz * (L_si**2)) / (lam_1**2)) ** 2
    EI_req = Q_(EI_req_si, "newton * meter**2").to("lbf * inch**2")

    delta_req = ((F_s * (L_s**3)) / (48.0 * EI_req)).to("inch")
    return delta_req.magnitude * 1000.0  # Convert inches to thousandths (thou)


def krylov_shear(s, lam):
    return np.where(s > 0, 0.5 * (np.sinh(lam * s) - np.sin(lam * s)), 0.0)


def krylov_shear_d2(s, lam):
    return np.where(s > 0, 0.5 * (np.sinh(lam * s) + np.sin(lam * s)), 0.0)


def krylov_shear_d3(s, lam):
    return np.where(s > 0, 0.5 * (np.cosh(lam * s) + np.cos(lam * s)), 0.0)


def evaluate_system(lam, params):

    M11 = np.sinh(lam) - np.sin(lam)
    M12 = np.cosh(lam) - np.cos(lam) + 2.*params.mu_1*lam*np.sinh(lam)
    M21 = np.cosh(lam) - np.cos(lam) + params.mu_2*lam*(np.sinh(lam) + np.sin(lam))
    M22 = np.sinh(lam) + np.sin(lam) + (2.*params.mu_1 + params.mu_2)*lam*np.cosh(lam) + params.mu_2*lam*np.cos(lam) + 2.*params.mu_1*params.mu_2*lam*lam*np.sinh(lam)

    det = M11 * M22 - M12 * M21

    sigma = (np.cosh(lam) - np.cos(lam) + 2.*params.mu_1*lam*np.sinh(lam))/(np.sinh(lam) - np.sin(lam))
    C1 = -0.5*sigma
    C2 = 0.5
    C3 = params.mu_1*lam - 0.5*sigma
    C4 = 0.5

    return det, (M11, M12, C1, C2, C3, C4)

    p1_x1 = np.cos(lam * params.xi_1) + np.cosh(lam * params.xi_1)
    p2_x1 = np.sin(lam * params.xi_1) + np.sinh(lam * params.xi_1)
    a1_A = -params.mu_1 * lam * p1_x1
    a1_B = -params.mu_1 * lam * p2_x1

    dx12 = params.xi_2 - params.xi_1
    p1_x2 = (
        np.cos(lam * params.xi_2) + np.cosh(lam * params.xi_2) + a1_A * krylov_shear(dx12, lam)
    )
    p2_x2 = (
        np.sin(lam * params.xi_2) + np.sinh(lam * params.xi_2) + a1_B * krylov_shear(dx12, lam)
    )
    a2_A = -params.mu_2 * lam * p1_x2
    a2_B = -params.mu_2 * lam * p2_x2

    dx1_end = 1.0 - params.xi_1
    dx2_end = 1.0 - params.xi_2

    M11 = (
        (-np.cos(lam) + np.cosh(lam))
        + a1_A * krylov_shear_d2(dx1_end, lam)
        + a2_A * krylov_shear_d2(dx2_end, lam)
    )
    M12 = (
        (-np.sin(lam) + np.sinh(lam))
        + a1_B * krylov_shear_d2(dx1_end, lam)
        + a2_B * krylov_shear_d2(dx2_end, lam)
    )
    M21 = (
        (np.sin(lam) + np.sinh(lam))
        + a1_A * krylov_shear_d3(dx1_end, lam)
        + a2_A * krylov_shear_d3(dx2_end, lam)
    )
    M22 = (
        (-np.cos(lam) + np.cosh(lam))
        + a1_B * krylov_shear_d3(dx1_end, lam)
        + a2_B * krylov_shear_d3(dx2_end, lam)
    )

    det = M11 * M22 - M12 * M21
    return det, (M11, M12, a1_A, a1_B, a2_A, a2_B)


def eval_mode_shape(xi, lam, params: solver_params):
    _, (M11, M12, C1, C2, C3, C4) = evaluate_system(lam, params)

    return (
            C1 * np.sin(lam * xi)
          + C2 * np.cos(lam * xi)
          + C3 * np.sinh(lam * xi)
          + C4 * np.cosh(lam * xi)
        )

    _, (M11, M12, a1_A, a1_B, a2_A, a2_B) = evaluate_system(lam, params)
    if abs(M12) >= 1e-9:
        C_A, C_B = 1.0, -M11 / M12
    else:
        C_B, C_A = 1.0, -M12 / M11

    alpha_1 = a1_A * C_A + a1_B * C_B
    alpha_2 = a2_A * C_A + a2_B * C_B
    return (
        C_A * (np.cos(lam * xi) + np.cosh(lam * xi))
        + C_B * (np.sin(lam * xi) + np.sinh(lam * xi))
        + alpha_1 * krylov_shear(xi - params.xi_1, lam)
        + alpha_2 * krylov_shear(xi - params.xi_2, lam)
    )
    

def print_res(res):
    print("=== BEAM & MODAL RESULTS ===")
    print(f"Derived EI:        {res['EI']:.2f}")
    print(f"Total Mass:        {res['total_mass']:.2f}")
    print(f"CG from Left End:  {res['cg_from_left']:.2f}")
    print(f"CG from Right End: {res['cg_from_right']:.2f}\n")

    for m in res["modes"]:
        left_str = ", ".join([f"{n:.3f} in" for n in m["nodes_left_in"]])
        right_str = ", ".join([f"{n:.3f} in" for n in m["nodes_right_in"]])
        print(f"Mode {m['mode']}: {m['freq_hz']:.2f}")
        print(f"   Nodes from Left End:  {left_str}")
        print(f"   Nodes from Right End: {right_str}")

    print("\n=== PROJECTILE LAUNCH & PLUNGER TRANSIT ===")
    print(f"Exit Velocity v0:        {res['v0'].to('ft/s'):.2f} ({res['v0']:.2f})")
    print(
        f"Primary Transit Time t:  {res['t_primary'].to('ms'):.2f}"
        f" ({res['t_primary']:.5f})"
    )
    print(f"Primary Cycle Freq f:    {res['f_primary']:.2f}")
    print(
        f"Plunger Transit Time tn: {res['t_plunger'].to('ms'):.2f}"
        f" ({res['t_plunger']:.5f})"
    )
    print(f"Plunger Cycle Freq fn:   {res['f_plunger']:.2f}")

    print("\n=== INDEPENDENT MATCHED SPINE TARGETS (READ-ONLY) ===")
    print(f"Matched Spine for t  (f1 = f):  {res['matched_spine_t_thou']:.1f} thou")
    print(f"Matched Spine for tn (f1 = fn): {res['matched_spine_tn_thou']:.1f} thou")

def plot_fig(ing, res):
    # Plot Top Schematic + Bottom Mode Shapes
    fig, (ax_schem, ax_modes) = plt.subplots(
        2,
        1,
        figsize=(10, 7),
        gridspec_kw={"height_ratios": [1, 1.6]},
        constrained_layout=True,
    )

    L_val = inp["L_in"]
    ax_schem.set_title(
        f"Input Geometry Schematic (L = {L_val:.2f} in)", fontweight="bold"
    )
    ax_schem.set_xlim(-L_val * 0.08, L_val * 1.08)
    ax_schem.set_ylim(-1.2, 1.4)
    ax_schem.axis("off")

    ax_schem.add_patch(
        patches.Rectangle(
            (0, -0.1), L_val, 0.2, edgecolor="#1e293b", facecolor="#93c5fd", lw=1.5
        )
    )
    ax_schem.scatter(
        [inp["d1_in"]], [0], color="#ef4444", edgecolor="black", s=90, zorder=4
    )
    ax_schem.text(
        inp["d1_in"],
        0.25,
        f'M1={inp["M1_gr"]:.0f}gr (d1={inp["d1_in"]:.2f}")',
        ha="left",
        fontsize=9,
        fontweight="bold",
        color="#991b1b",
    )
    ax_schem.scatter(
        [L_val - inp["d2_in"]], [0], color="#10b981", edgecolor="black", s=110, zorder=4
    )
    ax_schem.text(
        L_val - inp["d2_in"],
        0.25,
        f'M2={inp["M2_gr"]:.0f}gr (d2={inp["d2_in"]:.2f}")',
        ha="right",
        fontsize=9,
        fontweight="bold",
        color="#065f46",
    )
    cg_x = res["cg_from_left"].magnitude
    ax_schem.scatter(
        [cg_x], [-0.22], marker="^", color="#f59e0b", edgecolor="black", s=90, zorder=4
    )
    ax_schem.text(
        cg_x, -0.58, f'CG ({cg_x:.2f}")', ha="center", fontsize=9, color="#b45309"
    )

    ax_modes.axhline(0, color="black", linestyle="--", lw=0.8, alpha=0.6)
    colors = ["#2563eb", "#d97706"]
    for m, col in zip(res["modes"], colors):
        ax_modes.plot(
            m["x_in"],
            m["W_norm"],
            color=col,
            lw=2.2,
            label=f"Mode {m['mode']}: {m['freq_hz'].magnitude:.1f} Hz",
        )
        ax_modes.scatter(
            m["nodes_left_in"],
            np.zeros(len(m["nodes_left_in"])),
            color=col,
            edgecolor="black",
            s=50,
            zorder=5,
        )

    ax_modes.set_title(
        "Normalized Elastic Mode Shapes & Node Locations", fontweight="bold"
    )
    ax_modes.set_xlabel("Position from Left End x (inches)")
    ax_modes.set_ylabel("Normalized Deflection W(x)")
    ax_modes.set_xlim(0, L_val)
    ax_modes.set_ylim(-1.25, 1.3)
    ax_modes.grid(True, linestyle=":", alpha=0.6)
    ax_modes.legend(loc="upper right")

    return (fig, ax_schem, ax_modes)

# ==========================================
# 2. Main Solver Function
# ==========================================
def solve_beam_and_launch(
    L_in,
    rho_gpi,
    M1_gr,
    d1_in,
    M2_gr,
    d2_in,
    Ls_in,
    Fs_lbf,
    spine_thou,
    Fd_lbf,
    Ld_in,
    Lp_in,
    cycle_factor,
):
    # Assign units
    L = Q_(L_in, "inch")
    rho_linear = Q_(rho_gpi, "grain / inch")
    M1 = Q_(M1_gr, "grain")
    d1 = Q_(d1_in, "inch")
    M2 = Q_(M2_gr, "grain")
    d2 = Q_(d2_in, "inch")
    L_s = Q_(Ls_in, "inch")
    F_s = Q_(Fs_lbf, "lbf")
    Fd = Q_(Fd_lbf, "lbf")
    Ld = Q_(Ld_in, "inch")
    Lp = Q_(Lp_in, "inch")

    # Validate geometry
    xi_1 = (d1 / L).to_base_units().magnitude
    xi_2 = ((L - d2) / L).to_base_units().magnitude
    if not (0.0 <= xi_1 < xi_2 <= 1.0):
        raise ValueError("Mass positions must satisfy 0 <= d1 and d1 + d2 < L.")

    # Mass & Center of Gravity (CG)
    beam_mass = (rho_linear * L).to("grain")
    total_mass = beam_mass + M1 + M2
    cg_from_left = ((beam_mass * (L / 2.0) + M1 * d1 + M2 * (L - d2)) / total_mass).to(
        "inch"
    )
    cg_from_right = (L - cg_from_left).to("inch")

    # Flexural Rigidity (EI)
    EI = calculate_ei_from_spine(L_s, F_s, spine_thou)

    # Convert to SI for eigenvalue solver
    L_si = L.to("meter").magnitude
    EI_si = EI.to("newton * meter**2").magnitude
    rhoA_si = rho_linear.to("kg / meter").magnitude

    mu_1 = (M1 / beam_mass).to_base_units().magnitude
    mu_2 = (M2 / beam_mass).to_base_units().magnitude
    params = solver_params(mu_1, mu_2, xi_1, xi_2)

    # Find first 2 elastic eigenvalues (lambda_1, lambda_2)
    lam_grid = np.linspace(0.2, 4.0 * np.pi, 8000)
    dets = np.array([evaluate_system(l, params)[0] for l in lam_grid])

    roots = []
    for i in range(len(lam_grid) - 1):
        if dets[i] * dets[i + 1] < 0:
            root = brentq(lambda l: evaluate_system(l, params)[0], lam_grid[i], lam_grid[i + 1])
            roots.append(root)
            if len(roots) == 2:
                break

    # Compute modal frequencies and node locations from both ends
    xi_grid = np.linspace(0.0, 1.0, 2000)
    x_in_grid = xi_grid * L_in
    modes = []

    for idx, lam in enumerate(roots, start=1):
        omega = ((lam / L_si) ** 2) * np.sqrt(EI_si / rhoA_si)
        freq_hz = Q_(omega / (2.0 * np.pi), "Hz")

        W_vals = eval_mode_shape(xi_grid, lam, params)
        W_norm = W_vals / np.max(np.abs(W_vals))

        nodes_left = []
        for j in range(len(xi_grid) - 1):
            if W_vals[j] * W_vals[j + 1] < 0:
                xn = brentq(eval_mode_shape, xi_grid[j], xi_grid[j + 1], args=(lam, params,))
                nodes_left.append(xn * L_in)

        nodes_right = [L_in - n for n in nodes_left]
        modes.append(
            {
                "mode": idx,
                "lambda": lam,
                "freq_hz": freq_hz,
                "nodes_left_in": nodes_left,
                "nodes_right_in": nodes_right,
                "x_in": x_in_grid,
                "W_norm": W_norm,
            }
        )

    # Projectile launch calculations (linear force from Fd at -Ld to 0 at 0)
    m_kg = total_mass.to("kg").magnitude
    Fd_N = Fd.to("newton").magnitude
    Ld_m = Ld.to("meter").magnitude

    v0 = Q_(np.sqrt((Fd_N * Ld_m) / m_kg), "m / s")
    t_primary = Q_((np.pi / 2.0) * np.sqrt((m_kg * Ld_m) / Fd_N), "second")
    f_primary = Q_(cycle_factor / t_primary.magnitude, "Hz")

    # Second transit time: t_n = t + (L_p - n1) / v0
    n1 = Q_(modes[0]["nodes_left_in"][0], "inch")
    t_plunger = (t_primary + (Lp - n1) / v0).to("second")
    f_plunger = (
        Q_(cycle_factor / t_plunger.magnitude, "Hz")
        if t_plunger.magnitude > 0
        else Q_(np.nan, "Hz")
    )

    # Separate, read-only matched spine calculations (f_1 = f and f_1 = f_n)
    lam_1 = modes[0]["lambda"]
    matched_spine_t = calculate_matched_spine(f_primary, rho_linear, L, lam_1, L_s, F_s)
    matched_spine_tn = calculate_matched_spine(
        f_plunger, rho_linear, L, lam_1, L_s, F_s
    )

    return {
        "inputs": {
            "L_in": L_in,
            "rho_gpi": rho_gpi,
            "M1_gr": M1_gr,
            "d1_in": d1_in,
            "M2_gr": M2_gr,
            "d2_in": d2_in,
            "Ls_in": Ls_in,
            "Fs_lbf": Fs_lbf,
            "spine_thou": spine_thou,
            "Fd_lbf": Fd_lbf,
            "Ld_in": Ld_in,
            "Lp_in": Lp_in,
            "cycle_factor": cycle_factor,
        },
        "EI": EI,
        "total_mass": total_mass,
        "cg_from_left": cg_from_left,
        "cg_from_right": cg_from_right,
        "modes": modes,
        "v0": v0,
        "t_primary": t_primary,
        "f_primary": f_primary,
        "t_plunger": t_plunger,
        "f_plunger": f_plunger,
        "matched_spine_t_thou": matched_spine_t,
        "matched_spine_tn_thou": matched_spine_tn,
        "params": params,
        "roots": roots,
    }


# ==========================================
# 3. Print Results & Plot Schematic + Modes
# ==========================================
if __name__ == "__main__":
    # Sanity check: M1=M2=0.0
    beta1 = 1.5056187311420053*np.pi
    beta2 = 2.499752670073803*np.pi
    L_in=29.75
    rho_gpi=8.06
    M1_gr=0.0
    d1_in=0.00
    M2_gr=0.0
    d2_in=0.00
    Ls_in=28.00
    Fs_lbf=1.94
    spine_thou=491.0
    Fd_lbf=27.5
    Ld_in=15.86
    Lp_in=8.50
    cycle_factor=1.0
    res = solve_beam_and_launch(
        L_in=L_in,
        rho_gpi=rho_gpi,
        M1_gr=M1_gr,
        d1_in=d1_in,
        M2_gr=M2_gr,
        d2_in=d2_in,
        Ls_in=Ls_in,
        Fs_lbf=Fs_lbf,
        spine_thou=spine_thou,
        Fd_lbf=Fd_lbf,
        Ld_in=Ld_in,
        Lp_in=Lp_in,
        cycle_factor=cycle_factor,
    )
    inp = res["inputs"]
    print("=== Sanity check: M1=M2=0 ===")
    print_res(res)
    assert_allclose(res["total_mass"], Q_(L_in * rho_gpi, "grain"), rtol=1e-7, atol=0)
    assert_allclose(res["cg_from_left"], Q_(L_in / 2, "in"), rtol=1e-7, atol=0)
    assert_allclose(res["cg_from_right"], Q_(L_in / 2, "in"), rtol=1e-7, atol=0)
    assert_allclose(res["EI"], Q_(Fs_lbf, "lbf")*Q_(Ls_in, "in")**3/48/Q_(spine_thou/1000., "in"), rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_1, 0., rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_2, 0., rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_1, 0., rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_2, 1., rtol=1e-7, atol=0)
    assert_allclose(res["roots"][0], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["roots"][1], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["lambda"], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["freq_hz"], (beta1**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][0], 0.2241575227*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][1], 0.7758424773*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][0], (1-0.2241575227)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][1], (1-0.7758424773)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["lambda"], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["freq_hz"], (beta2**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][0], 0.1321079552*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][1], 0.5*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][2], 0.8678920448*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][0], (1-0.1321079552)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][1], (1-0.5)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][2], (1-0.8678920448)*L_in, rtol=1e-7, atol=0)
    # figdata = plot_fig(inp, res)
    # plt.show()

    # Sanity check: M1=M2=100 grain, d1=d2=0.0
    beta1 = 3.6339665950
    beta2 = 6.5885693863
    L_in=29.75
    rho_gpi=8.06
    M1_gr=100.0
    d1_in=0.00
    M2_gr=100.0
    d2_in=0.00
    Ls_in=28.00
    Fs_lbf=1.94
    spine_thou=491.0
    Fd_lbf=27.5
    Ld_in=15.86
    Lp_in=8.50
    cycle_factor=1.0
    res = solve_beam_and_launch(
        L_in=L_in,
        rho_gpi=rho_gpi,
        M1_gr=M1_gr,
        d1_in=d1_in,
        M2_gr=M2_gr,
        d2_in=d2_in,
        Ls_in=Ls_in,
        Fs_lbf=Fs_lbf,
        spine_thou=spine_thou,
        Fd_lbf=Fd_lbf,
        Ld_in=Ld_in,
        Lp_in=Lp_in,
        cycle_factor=cycle_factor,
    )
    inp = res["inputs"]
    print("=== Sanity check: M1=M2=100 grain, d1=d2=0.0 ===")
    print_res(res)
    assert_allclose(res["total_mass"], Q_(L_in * rho_gpi + M1_gr + M2_gr, "grain"), rtol=1e-7, atol=0)
    assert_allclose(res["cg_from_left"], Q_(L_in / 2, "in"), rtol=1e-7, atol=0)
    assert_allclose(res["cg_from_right"], Q_(L_in / 2, "in"), rtol=1e-7, atol=0)
    assert_allclose(res["EI"], Q_(Fs_lbf, "lbf")*Q_(Ls_in, "in")**3/48/Q_(spine_thou/1000., "in"), rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_1, M1_gr/(L_in * rho_gpi), rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_2, M2_gr/(L_in * rho_gpi), rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_1, 0., rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_2, 1., rtol=1e-7, atol=0)
    assert_allclose(res["roots"][0], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["roots"][1], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["lambda"], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["freq_hz"], (beta1**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][0], 0.1137810100*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][1], 0.8862189900*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][0], (1-0.1137810100)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][1], (1-0.8862189900)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["lambda"], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["freq_hz"], (beta2**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][0], 0.0408372713*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][1], 0.5*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][2], 0.9591627287*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][0], (1-0.0408372713)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][1], (1-0.5)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][2], (1-0.9591627287)*L_in, rtol=1e-7, atol=0)
    # figdata = plot_fig(inp, res)
    # plt.show()

    # Sanity check: M1=7, M2=100 grain, d1=d2=0.0
    beta1 = 4.0554232272
    beta2 = 7.0438006519
    L_in=29.75
    rho_gpi=8.06
    M1_gr=7.0
    d1_in=0.00
    M2_gr=100.0
    d2_in=0.00
    Ls_in=28.00
    Fs_lbf=1.94
    spine_thou=491.0
    Fd_lbf=27.5
    Ld_in=15.86
    Lp_in=8.50
    cycle_factor=1.0
    res = solve_beam_and_launch(
        L_in=L_in,
        rho_gpi=rho_gpi,
        M1_gr=M1_gr,
        d1_in=d1_in,
        M2_gr=M2_gr,
        d2_in=d2_in,
        Ls_in=Ls_in,
        Fs_lbf=Fs_lbf,
        spine_thou=spine_thou,
        Fd_lbf=Fd_lbf,
        Ld_in=Ld_in,
        Lp_in=Lp_in,
        cycle_factor=cycle_factor,
    )
    inp = res["inputs"]
    figdata = plot_fig(inp, res)
    plt.show()
    print("=== Sanity check: M1=7, M2=100 grain, d1=d2=0.0 ===")
    print_res(res)
    assert_allclose(res["total_mass"], Q_(L_in * rho_gpi + M1_gr + M2_gr, "grain"), rtol=1e-7, atol=0)
    assert_allclose(res["EI"], Q_(Fs_lbf, "lbf")*Q_(Ls_in, "in")**3/48/Q_(spine_thou/1000., "in"), rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_1, M1_gr/(L_in * rho_gpi), rtol=1e-7, atol=0)
    assert_allclose(res["params"].mu_2, M2_gr/(L_in * rho_gpi), rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_1, 0., rtol=1e-7, atol=0)
    assert_allclose(res["params"].xi_2, 1., rtol=1e-7, atol=0)
    assert_allclose(res["roots"][0], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["roots"][1], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["lambda"], beta1, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["freq_hz"], (beta1**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][0], 0.2323164634*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_left_in"][1], 0.9033015435*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][0], (1-0.2323164634)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][0]["nodes_right_in"][1], (1-0.9033015435)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["lambda"], beta2, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["freq_hz"], (beta2**2/Q_(L_in, "in")**2*np.sqrt(res["EI"]/Q_(rho_gpi, "grain / inch"))/2/np.pi).to("hertz"), rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][0], 0.1224536514*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][1], 0.5323355458*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_left_in"][2], 0.9637095909*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][0], (1-0.1224536514)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][1], (1-0.5323355458)*L_in, rtol=1e-7, atol=0)
    assert_allclose(res["modes"][1]["nodes_right_in"][2], (1-0.9637095909)*L_in, rtol=1e-7, atol=0)
    # figdata = plot_fig(inp, res)
    # plt.show()

    # General solve
    L_in=29.75
    rho_gpi=8.06
    M1_gr=7.0
    d1_in=0.10
    M2_gr=100.0
    d2_in=0.5
    Ls_in=28.00
    Fs_lbf=1.94
    spine_thou=491.0
    Fd_lbf=27.5
    Ld_in=15.86
    Lp_in=8.50
    cycle_factor=1.0
    res = solve_beam_and_launch(
        L_in=L_in,
        rho_gpi=rho_gpi,
        M1_gr=M1_gr,
        d1_in=d1_in,
        M2_gr=M2_gr,
        d2_in=d2_in,
        Ls_in=Ls_in,
        Fs_lbf=Fs_lbf,
        spine_thou=spine_thou,
        Fd_lbf=Fd_lbf,
        Ld_in=Ld_in,
        Lp_in=Lp_in,
        cycle_factor=cycle_factor,
    )
    inp = res["inputs"]

    print("=== General calculation ===")
    print_res(res)

    sys.exit(0)

    figdata = plot_fig(inp, res)
    plt.show()
    