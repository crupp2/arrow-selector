import pint
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.optimize import brentq
import ipywidgets as widgets
from IPython.display import display, clear_output

# Initialize Pint unit registry
ureg = pint.UnitRegistry()
Q_ = ureg.Quantity


# ==========================================
# 1. Physics & Unit Helper Functions
# ==========================================
def calculate_ei_from_spine(L_s, F_s, spine):
  """Computes EI in lbf*in^2 from static 2-point spine test."""
  L_q = L_s if isinstance(L_s, Q_) else Q_(L_s, "inch")
  F_q = F_s if isinstance(F_s, Q_) else Q_(F_s, "lbf")
  delta_q = (
      spine.to("inch")
      if isinstance(spine, Q_)
      else Q_(spine * 0.001, "inch")
  )

  if delta_q.magnitude <= 0:
    raise ValueError("Spine deflection must be > 0.")

  return ((F_q * (L_q**3)) / (48.0 * delta_q)).to("lbf * inch**2")


def krylov_shear(s, lam):
  return np.where(s > 0, 0.5 * (np.sinh(lam * s) - np.sin(lam * s)), 0.0)


def krylov_shear_d2(s, lam):
  return np.where(s > 0, 0.5 * (np.sinh(lam * s) + np.sin(lam * s)), 0.0)


def krylov_shear_d3(s, lam):
  return np.where(s > 0, 0.5 * (np.cosh(lam * s) + np.cos(lam * s)), 0.0)


def solve_beam(L_in, rho_gpi, M1_gr, M2_gr, d1_in, d2_in, L_s_in, F_s_lbf, spine_thou):
  """Solves for the first 3 frequencies (Hz) and node locations (inches)."""
  L = Q_(L_in, "inch")
  rho_linear = Q_(rho_gpi, "grain / inch")
  M1 = Q_(M1_gr, "grain")
  M2 = Q_(M2_gr, "grain")
  d1 = Q_(d1_in, "inch")
  d2 = Q_(d2_in, "inch")

  EI = calculate_ei_from_spine(L_s_in, F_s_lbf, spine_thou)

  L_si = L.to("meter").magnitude
  EI_si = EI.to("newton * meter**2").magnitude
  rhoA_si = rho_linear.to("kg / meter").magnitude

  xi_1 = (d1 / L).to_base_units().magnitude
  xi_2 = ((L - d2) / L).to_base_units().magnitude

  if not (0.0 <= xi_1 < xi_2 <= 1.0):
    raise ValueError(
        "Mass locations overlap or exceed beam length (require d1 + d2 < L)."
    )

  mu_1 = (M1 / (rho_linear * L)).to_base_units().magnitude
  mu_2 = (M2 / (rho_linear * L)).to_base_units().magnitude

  def evaluate_system(lam):
    p1_x1 = np.cos(lam * xi_1) + np.cosh(lam * xi_1)
    p2_x1 = np.sin(lam * xi_1) + np.sinh(lam * xi_1)
    a1_A = -mu_1 * lam * p1_x1
    a1_B = -mu_1 * lam * p2_x1

    dx12 = xi_2 - xi_1
    p1_x2 = (
        np.cos(lam * xi_2)
        + np.cosh(lam * xi_2)
        + a1_A * krylov_shear(dx12, lam)
    )
    p2_x2 = (
        np.sin(lam * xi_2)
        + np.sinh(lam * xi_2)
        + a1_B * krylov_shear(dx12, lam)
    )
    a2_A = -mu_2 * lam * p1_x2
    a2_B = -mu_2 * lam * p2_x2

    dx1_end = 1.0 - xi_1
    dx2_end = 1.0 - xi_2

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

  lam_grid = np.linspace(0.2, 5.0 * np.pi, 8000)
  dets = np.array([evaluate_system(l)[0] for l in lam_grid])

  roots = []
  for i in range(len(lam_grid) - 1):
    if dets[i] * dets[i + 1] < 0:
      root = brentq(
          lambda l: evaluate_system(l)[0], lam_grid[i], lam_grid[i + 1]
      )
      roots.append(root)
      if len(roots) == 3:
        break

  def eval_mode_shape(xi, lam):
    _, (M11, M12, a1_A, a1_B, a2_A, a2_B) = evaluate_system(lam)
    C_A = 1.0
    C_B = -M11 / M12
    alpha_1 = a1_A * C_A + a1_B * C_B
    alpha_2 = a2_A * C_A + a2_B * C_B
    return (
        C_A * (np.cos(lam * xi) + np.cosh(lam * xi))
        + C_B * (np.sin(lam * xi) + np.sinh(lam * xi))
        + alpha_1 * krylov_shear(xi - xi_1, lam)
        + alpha_2 * krylov_shear(xi - xi_2, lam)
    )

  results = []
  xi_plot = np.linspace(0, 1, 1500)
  for lam in roots:
    omega = ((lam / L_si) ** 2) * np.sqrt(EI_si / rhoA_si)
    freq_hz = omega / (2.0 * np.pi)
    W_vals = eval_mode_shape(xi_plot, lam)
    W_norm = W_vals / np.max(np.abs(W_vals))

    nodes_in = []
    for j in range(len(xi_plot) - 1):
      if W_vals[j] * W_vals[j + 1] < 0:
        xn = brentq(eval_mode_shape, xi_plot[j], xi_plot[j + 1], args=(lam,))
        nodes_in.append(xn * L_in)

    results.append((freq_hz, nodes_in, xi_plot * L_in, W_norm))

  return EI.magnitude, results


# ==========================================
# 2. Schematic + Mode Shape Plotting
# ==========================================
def draw_dashboard(L_in, rho_gpi, M1_gr, M2_gr, d1_in, d2_in, L_s_in, F_s_lbf, spine_thou):
  EI_val, modes = solve_beam(
      L_in, rho_gpi, M1_gr, M2_gr, d1_in, d2_in, L_s_in, F_s_lbf, spine_thou
  )

  fig, (ax_schem, ax_modes) = plt.subplots(
      2,
      1,
      figsize=(9, 7.5),
      gridspec_kw={"height_ratios": [1.05, 1.6]},
      constrained_layout=True,
  )

  # --- TOP PANEL: Input Dimensions & Parameter Schematic ---
  ax_schem.set_title("Input Geometry & Parameter Schematic", fontsize=12, fontweight="bold")
  pad = max(L_in * 0.12, 2.0)
  ax_schem.set_xlim(-pad, L_in + pad)
  ax_schem.set_ylim(-1.6, 1.8)
  ax_schem.axis("off")

  # Draw the main beam body
  beam_h = 0.22
  beam_rect = patches.Rectangle(
      (0, -beam_h / 2),
      L_in,
      beam_h,
      linewidth=1.5,
      edgecolor="#1f2937",
      facecolor="#93c5fd",
      zorder=3,
  )
  ax_schem.add_patch(beam_rect)

  # End markers (x=0 and x=L)
  ax_schem.plot([0, 0], [-0.45, 0.45], color="#374151", linestyle="--", linewidth=1)
  ax_schem.plot([L_in, L_in], [-0.45, 0.45], color="#374151", linestyle="--", linewidth=1)
  ax_schem.text(0, -0.62, "x = 0", ha="center", va="top", fontsize=9, color="#374151")
  ax_schem.text(
      L_in, -0.62, f"x = {L_in:.2f} in", ha="center", va="top", fontsize=9, color="#374151"
  )

  # Total length L dimension line
  y_dim_L = -1.15
  ax_schem.annotate(
      "",
      xy=(0, y_dim_L),
      xytext=(L_in, y_dim_L),
      arrowprops=dict(arrowstyle="<->", color="#111827", lw=1.3),
  )
  ax_schem.text(
      L_in / 2,
      y_dim_L - 0.12,
      f"Total Length L = {L_in:.2f} in",
      ha="center",
      va="top",
      fontsize=10,
      fontweight="bold",
  )

  # Mass M1 marker and offset d1
  x1 = d1_in
  r1 = np.clip(0.14 + 0.0012 * M1_gr, 0.16, 0.35)
  m1_circle = patches.Circle(
      (x1, 0), r1, edgecolor="#991b1b", facecolor="#ef4444", lw=1.5, zorder=4
  )
  ax_schem.add_patch(m1_circle)
  ax_schem.text(
      x1,
      r1 + 0.18,
      f"M1 = {M1_gr:.1f} gr",
      ha="center",
      va="bottom",
      fontsize=9.5,
      fontweight="bold",
      color="#991b1b",
  )
  if d1_in > 0:
    ax_schem.annotate(
        "",
        xy=(0, 0.48),
        xytext=(x1, 0.48),
        arrowprops=dict(arrowstyle="<->", color="#b91c1c", lw=1.1),
    )
    ax_schem.text(
        x1 / 2, 0.56, f"d1={d1_in:.2f}\"", ha="center", va="bottom", fontsize=8.5, color="#b91c1c"
    )

  # Mass M2 marker and offset d2
  x2 = L_in - d2_in
  r2 = np.clip(0.14 + 0.0012 * M2_gr, 0.16, 0.35)
  m2_circle = patches.Circle(
      (x2, 0), r2, edgecolor="#065f46", facecolor="#10b981", lw=1.5, zorder=4
  )
  ax_schem.add_patch(m2_circle)
  ax_schem.text(
      x2,
      r2 + 0.18,
      f"M2 = {M2_gr:.1f} gr",
      ha="center",
      va="bottom",
      fontsize=9.5,
      fontweight="bold",
      color="#065f46",
  )
  if d2_in > 0:
    ax_schem.annotate(
        "",
        xy=(x2, 0.48),
        xytext=(L_in, 0.48),
        arrowprops=dict(arrowstyle="<->", color="#047857", lw=1.1),
    )
    ax_schem.text(
        (x2 + L_in) / 2,
        0.56,
        f"d2={d2_in:.2f}\"",
        ha="center",
        va="bottom",
        fontsize=8.5,
        color="#047857",
    )

  # Summary callout box for material & spine test inputs
  info_text = (
      f"Linear Density ρ = {rho_gpi:.2f} gr/in\n"
      f"Spine Test: Span L_s = {L_s_in:.2f} in, Load F_s = {F_s_lbf:.2f} lbf, "
      f"Spine = {spine_thou:.1f} thou  →  EI = {EI_val:.1f} lbf·in²"
  )
  ax_schem.text(
      L_in / 2,
      1.58,
      info_text,
      ha="center",
      va="top",
      fontsize=9.2,
      bbox=dict(boxstyle="round,pad=0.4", facecolor="#f3f4f6", edgecolor="#d1d5db"),
  )

  # --- BOTTOM PANEL: Calculated Mode Shapes & Nodes ---
  ax_modes.axhline(0, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
  colors = ["#2563eb", "#d97706", "#7c3aed"]

  for idx, (freq_hz, nodes_in, x_in, W_norm) in enumerate(modes, start=1):
    c = colors[(idx - 1) % len(colors)]
    nodes_lbl = ", ".join([f"{n:.2f}\"" for n in nodes_in])
    ax_modes.plot(
        x_in,
        W_norm,
        color=c,
        linewidth=2.2,
        label=f"Mode {idx}: {freq_hz:.1f} Hz (Nodes: {nodes_lbl})",
    )
    ax_modes.scatter(
        nodes_in,
        np.zeros(len(nodes_in)),
        color=c,
        s=50,
        zorder=5,
        edgecolors="black",
    )

  ax_modes.axvline(x1, color="#ef4444", linestyle=":", alpha=0.7)
  ax_modes.axvline(x2, color="#10b981", linestyle=":", alpha=0.7)

  ax_modes.set_title("Normalized Mode Shapes & Node Locations", fontsize=12, fontweight="bold")
  ax_modes.set_xlabel("Position Measured from Left End x (inches)", fontsize=10.5)
  ax_modes.set_ylabel("Normalized Deflection W(x)", fontsize=10.5)
  ax_modes.set_xlim(0, L_in)
  ax_modes.set_ylim(-1.25, 1.35)
  ax_modes.grid(True, linestyle=":", alpha=0.6)
  ax_modes.legend(loc="upper right", fontsize=9)

  plt.show()

  # Print clean numeric summary below plot for easy copying
  print(f"Derived Flexural Rigidity (EI): {EI_val:.2f} lbf·in²")
  print("-" * 62)
  for idx, (freq_hz, nodes_in, _, _) in enumerate(modes, start=1):
    nodes_from_left = ", ".join([f"{n:.3f} in" for n in nodes_in])
    print(f"Mode {idx}: {freq_hz:7.2f} Hz  |  Nodes (from x=0): {nodes_from_left}")


# ==========================================
# 3. Mobile-Friendly Interactive GUI
# ==========================================
style = {"description_width": "155px"}
layout = widgets.Layout(width="320px")

w_L = widgets.FloatText(value=28.0, step=0.25, description="Beam Length L (in):", style=style, layout=layout)
w_rho = widgets.FloatText(value=8.5, step=0.1, description="Linear Density ρ (gr/in):", style=style, layout=layout)

w_M1 = widgets.FloatText(value=100.0, step=5.0, description="Mass M1 (grains):", style=style, layout=layout)
w_d1 = widgets.FloatText(value=0.5, step=0.1, description="M1 from Left End (in):", style=style, layout=layout)

w_M2 = widgets.FloatText(value=30.0, step=5.0, description="Mass M2 (grains):", style=style, layout=layout)
w_d2 = widgets.FloatText(value=1.0, step=0.1, description="M2 from Right End (in):", style=style, layout=layout)

w_Ls = widgets.FloatText(value=28.0, step=0.5, description="Spine Span L_s (in):", style=style, layout=layout)
w_Fs = widgets.FloatText(value=1.94, step=0.05, description="Spine Load F_s (lbf):", style=style, layout=layout)
w_spine = widgets.FloatText(value=340.0, step=5.0, description="Spine (thou / 0.001 in):", style=style, layout=layout)

calc_button = widgets.Button(
    description="Calculate & Update Plot",
    button_style="primary",
    icon="calculator",
    layout=widgets.Layout(width="320px", height="40px"),
)
output_area = widgets.Output()


def on_calculate_clicked(_):
  with output_area:
    clear_output(wait=True)
    try:
      draw_dashboard(
          w_L.value,
          w_rho.value,
          w_M1.value,
          w_M2.value,
          w_d1.value,
          w_d2.value,
          w_Ls.value,
          w_Fs.value,
          w_spine.value,
      )
    except Exception as e:
      print(f"Input Error: {e}")


calc_button.on_click(on_calculate_clicked)

# Group inputs cleanly into a vertical mobile-friendly layout
ui = widgets.VBox([
    widgets.HTML("<h3>Free-Free Beam Vibration Calculator</h3>"),
    widgets.HTML("<b>1. Beam Geometry & Mass Properties</b>"),
    w_L,
    w_rho,
    widgets.HTML("<b>2. End / Offset Masses</b>"),
    w_M1,
    w_d1,
    w_M2,
    w_d2,
    widgets.HTML("<b>3. Static Spine Test (for EI)</b>"),
    w_Ls,
    w_Fs,
    w_spine,
    widgets.HTML("<br>"),
    calc_button,
    output_area,
])

display(ui)
# Run initial calculation on startup
on_calculate_clicked(None)
