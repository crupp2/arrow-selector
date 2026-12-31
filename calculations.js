(function(root) {
  "use strict";

  const GRAIN_TO_KG = 6.479891e-5;
  const IN_TO_M = 0.0254;
  const LBF_TO_N = 4.4482216152605;

  const DEFAULTS = {
    L: "28.00", rho: "8.50", M1: "10", d1: "0.00", M2: "100", d2: "0.00",
    Ls: "28.00", Fs: "1.94", spine: "500", Fd: "30.0", Ld: "16.00", Lp: "8.50", cf: "1.0"
  };

  function parseInputs(values) {
    return Object.fromEntries(Object.keys(DEFAULTS).map(key => [key, Number.parseFloat(values[key])]));
  }

  function validateInputs(input) {
    if (Object.values(input).some(value => !Number.isFinite(value)) ||
        input.L <= 0 || input.rho <= 0 || input.Ls <= 0 || input.Fs <= 0 ||
        input.spine <= 0 || input.Fd <= 0 || input.Ld <= 0 ||
        input.d1 < 0 || input.d2 < 0 || input.d1 + input.d2 >= input.L) {
      return "Invalid input: Check positive dimensions and ensure d₁ + d₂ < L.";
    }
    return null;
  }

  function calculateBeamProperties(input) {
    const beamMass = input.rho * input.L;
    const totalMass = beamMass + input.M1 + input.M2;
    const xCG = (beamMass * (input.L / 2) + input.M1 * input.d1 + input.M2 * (input.L - input.d2)) / totalMass;
    const EI_imp = (input.Fs * Math.pow(input.Ls, 3)) / (48 * input.spine * 0.001);
    return {
      beamMass,
      totalMass,
      xCG,
      xCGRight: input.L - xCG,
      EI_imp,
      L_si: input.L * IN_TO_M,
      EI_si: EI_imp * LBF_TO_N * IN_TO_M * IN_TO_M,
      rhoA_si: (input.rho * GRAIN_TO_KG) / IN_TO_M
    };
  }

  function krylovShear(s, lam) {
    return s > 0 ? 0.5 * (Math.sinh(lam * s) - Math.sin(lam * s)) : 0;
  }

  function krylovD2(s, lam) {
    return s > 0 ? 0.5 * (Math.sinh(lam * s) + Math.sin(lam * s)) : 0;
  }

  function krylovD3(s, lam) {
    return s > 0 ? 0.5 * (Math.cosh(lam * s) + Math.cos(lam * s)) : 0;
  }

  function bisectRoot(fn, a, b, tol = 1e-11, maxIter = 100) {
    let fa = fn(a);
    let fb = fn(b);
    if (fa === 0) return a;
    if (fb === 0) return b;
    if (fa * fb > 0) throw new RangeError("Root must be bracketed by the interval endpoints.");

    for (let i = 0; i < maxIter; i++) {
      const midpoint = (a + b) / 2;
      const fm = fn(midpoint);
      if (fm === 0 || Math.abs(b - a) / 2 <= tol) return midpoint;
      if (fa * fm < 0) {
        b = midpoint;
        fb = fm;
      } else {
        a = midpoint;
        fa = fm;
      }
    }
    return (a + b) / 2;
  }

  function evaluateModalSystem(lam, input, beam) {
    // const xi1 = input.d1 / input.L;
    // const xi2 = (input.L - input.d2) / input.L;
    const mu1 = input.M1 / beam.beamMass;
    const mu2 = input.M2 / beam.beamMass;
    // const p1_x1 = Math.cos(lam * xi1) + Math.cosh(lam * xi1);
    // const p2_x1 = Math.sin(lam * xi1) + Math.sinh(lam * xi1);
    // const a1_A = -mu1 * lam * p1_x1;
    // const a1_B = -mu1 * lam * p2_x1;
    // const dx12 = xi2 - xi1;
    // const p1_x2 = Math.cos(lam * xi2) + Math.cosh(lam * xi2) + a1_A * krylovShear(dx12, lam);
    // const p2_x2 = Math.sin(lam * xi2) + Math.sinh(lam * xi2) + a1_B * krylovShear(dx12, lam);
    // const a2_A = -mu2 * lam * p1_x2;
    // const a2_B = -mu2 * lam * p2_x2;
    // const dx1_e = 1 - xi1;
    // const dx2_e = 1 - xi2;
    // const M11 = (-Math.cos(lam) + Math.cosh(lam)) + a1_A * krylovD2(dx1_e, lam) + a2_A * krylovD2(dx2_e, lam);
    // const M12 = (-Math.sin(lam) + Math.sinh(lam)) + a1_B * krylovD2(dx1_e, lam) + a2_B * krylovD2(dx2_e, lam);
    // const M21 = (Math.sin(lam) + Math.sinh(lam)) + a1_A * krylovD3(dx1_e, lam) + a2_A * krylovD3(dx2_e, lam);
    // const M22 = (-Math.cos(lam) + Math.cosh(lam)) + a1_B * krylovD3(dx1_e, lam) + a2_B * krylovD3(dx2_e, lam);
    
    // return { det: M11 * M22 - M12 * M21, M11, M12, a1_A, a1_B, a2_A, a2_B };

    const M11 = Math.sinh(lam) - Math.sin(lam)
    const M12 = Math.cosh(lam) - Math.cos(lam) + 2.0*mu1*lam*Math.sinh(lam)
    const M21 = Math.cosh(lam) - Math.cos(lam) + mu2*lam*(Math.sinh(lam) + Math.sin(lam))
    const M22 = Math.sinh(lam) + Math.sin(lam) + (2.0*mu1 + mu2)*lam*Math.cosh(lam) + mu2*lam*Math.cos(lam) + 2.0*mu1*mu2*lam*lam*Math.sinh(lam)
    const sigma = (Math.cosh(lam) - Math.cos(lam) + 2.0*mu1*lam*Math.sinh(lam))/(Math.sinh(lam) - Math.sin(lam))
    const C1 = -0.5*sigma
    const C2 = 0.5
    const C3 = mu1*lam - 0.5*sigma
    const C4 = 0.5

    return { det: M11 * M22 - M12 * M21, M11, M12, C1, C2, C3, C4 };
  }

  function findModeRoots(input, beam, modeCount = 2) {
    const roots = [];
    const gridCount = 6000;
    const min = 0.2;
    const max = 4 * Math.PI;
    let prevLambda = min;
    let prevDet = evaluateModalSystem(prevLambda, input, beam).det;
    for (let i = 1; i <= gridCount; i++) {
      const lambda = min + (i / gridCount) * (max - min);
      const determinant = evaluateModalSystem(lambda, input, beam).det;
      if (prevDet * determinant < 0) {
        roots.push(bisectRoot(value => evaluateModalSystem(value, input, beam).det, prevLambda, lambda));
        if (roots.length === modeCount) break;
      }
      prevLambda = lambda;
      prevDet = determinant;
    }
    return roots;
  }

  function evaluateModeShape(xi, lam, system, input, beam) {
    const sys = evaluateModalSystem(lam, input, beam)

    return (
            sys.C1 * Math.sin(lam * xi)
          + sys.C2 * Math.cos(lam * xi)
          + sys.C3 * Math.sinh(lam * xi)
          + sys.C4 * Math.cosh(lam * xi)
        )
    const xi1 = input.d1 / input.L;
    const xi2 = (input.L - input.d2) / input.L;
    let CA = 1;
    let CB = -system.M11 / system.M12;
    if (Math.abs(system.M12) < 1e-9) {
      CB = 1;
      CA = -system.M12 / system.M11;
    }
    const alpha1 = system.a1_A * CA + system.a1_B * CB;
    const alpha2 = system.a2_A * CA + system.a2_B * CB;
    return CA * (Math.cos(lam * xi) + Math.cosh(lam * xi)) +
      CB * (Math.sin(lam * xi) + Math.sinh(lam * xi)) +
      alpha1 * krylovShear(xi - xi1, lam) +
      alpha2 * krylovShear(xi - xi2, lam);
  }

  function calculateMode(lam, modeNumber, input, beam, samples = 1200) {
    const omega = Math.pow(lam / beam.L_si, 2) * Math.sqrt(beam.EI_si / beam.rhoA_si);
    const freqHz = omega / (2 * Math.PI);
    const system = evaluateModalSystem(lam, input, beam);
    const xs = [];
    const ws = [];
    let maxW = 0;
    for (let j = 0; j <= samples; j++) {
      const xi = j / samples;
      const w = evaluateModeShape(xi, lam, system, input, beam);
      xs.push(xi * input.L);
      ws.push(w);
      maxW = Math.max(maxW, Math.abs(w));
    }
    if (maxW === 0) throw new RangeError("Cannot normalize a mode shape with zero amplitude.");
    const wNorm = ws.map(w => w / maxW);
    const nodesLeft = [];
    for (let j = 0; j < samples; j++) {
      if (ws[j] * ws[j + 1] < 0) {
        const node = bisectRoot(x => evaluateModeShape(x, lam, system, input, beam), j / samples, (j + 1) / samples);
        nodesLeft.push(node * input.L);
      }
    }
    return {
      mode: modeNumber,
      lam,
      freqHz,
      xs,
      wNorm,
      nodesLeft,
      nodesRight: nodesLeft.map(node => input.L - node)
    };
  }

  function calculateModes(input, beam) {
    const roots = findModeRoots(input, beam);
    if (roots.length !== 2) throw new RangeError("Unable to find two vibration modes for these inputs.");
    return roots.map((lam, index) => calculateMode(lam, index + 1, input, beam));
  }

  function calculateLaunch(input, beam, modes) {
    const massKg = beam.totalMass * GRAIN_TO_KG;
    const forceN = input.Fd * LBF_TO_N;
    const drawLengthM = input.Ld * IN_TO_M;
    const velocityMs = Math.sqrt((forceN * drawLengthM) / massKg);
    const velocityFps = velocityMs / 0.3048;
    const velocityIns = velocityMs / IN_TO_M;
    const transitSeconds = (Math.PI / 2) * Math.sqrt((massKg * drawLengthM) / forceN);
    const frequencyHz = input.cf / transitSeconds;
    const firstNode = modes[0]?.nodesLeft[0] ?? 0;
    const nodeTransitSeconds = transitSeconds + (input.Lp - firstNode) / velocityIns;
    const nodeFrequencyHz = nodeTransitSeconds > 0 ? input.cf / nodeTransitSeconds : NaN;
    return {
      velocityMs,
      velocityFps,
      transitSeconds,
      frequencyHz,
      nodeTransitSeconds,
      nodeFrequencyHz
    };
  }

  function calculateMatchedSpine(targetFreq, input, beam, lam) {
    if (!Number.isFinite(targetFreq) || targetFreq <= 0) return NaN;
    const EI_required_si = beam.rhoA_si *
      Math.pow((2 * Math.PI * targetFreq * beam.L_si * beam.L_si) / (lam * lam), 2);
    const EI_required_imp = EI_required_si / (LBF_TO_N * IN_TO_M * IN_TO_M);
    return (input.Fs * Math.pow(input.Ls, 3)) / (48 * EI_required_imp * 0.001);
  }

  function createSnapshot(input, beam, modes, launch, matchedSpine, matchedNodeSpine) {
    return {
      L_in: input.L.toFixed(2),
      rho_gr_in: input.rho.toFixed(2),
      M1_gr: input.M1.toFixed(0),
      d1_in: input.d1.toFixed(2),
      M2_gr: input.M2.toFixed(0),
      d2_in: input.d2.toFixed(2),
      Ls_in: input.Ls.toFixed(2),
      Fs_lbf: input.Fs.toFixed(2),
      spine_thou: input.spine.toFixed(0),
      EI_lbf_in2: beam.EI_imp.toFixed(2),
      total_mass_gr: beam.totalMass.toFixed(2),
      cg_left_in: beam.xCG.toFixed(2),
      cg_right_in: beam.xCGRight.toFixed(2),
      mode1_hz: modes[0].freqHz.toFixed(2),
      mode1_nodes_left_in: modes[0].nodesLeft.map(node => node.toFixed(3)).join("; "),
      mode1_nodes_right_in: modes[0].nodesRight.map(node => node.toFixed(3)).join("; "),
      mode2_hz: modes[1].freqHz.toFixed(2),
      mode2_nodes_left_in: modes[1].nodesLeft.map(node => node.toFixed(3)).join("; "),
      mode2_nodes_right_in: modes[1].nodesRight.map(node => node.toFixed(3)).join("; "),
      Fd_lbf: input.Fd.toFixed(1),
      Ld_in: input.Ld.toFixed(2),
      Lp_in: input.Lp.toFixed(2),
      cycle_factor_c: input.cf.toFixed(1),
      v0_fps: launch.velocityFps.toFixed(2),
      v0_ms: launch.velocityMs.toFixed(2),
      t_ms: (launch.transitSeconds * 1000).toFixed(3),
      f_hz: launch.frequencyHz.toFixed(2),
      tn_ms: launch.nodeTransitSeconds > 0 ? (launch.nodeTransitSeconds * 1000).toFixed(3) : "",
      fn_hz: launch.nodeTransitSeconds > 0 ? launch.nodeFrequencyHz.toFixed(2) : "",
      matched_spine_t_thou: Number.isFinite(matchedSpine) ? matchedSpine.toFixed(1) : "",
      matched_spine_tn_thou: Number.isFinite(matchedNodeSpine) ? matchedNodeSpine.toFixed(1) : ""
    };
  }

  function calculateAll(values) {
    const input = parseInputs(values);
    const error = validateInputs(input);
    if (error) return { error, input };
    const beam = calculateBeamProperties(input);
    const modes = calculateModes(input, beam);
    const launch = calculateLaunch(input, beam, modes);
    const matchedSpine = calculateMatchedSpine(launch.frequencyHz, input, beam, modes[0].lam);
    const matchedNodeSpine = calculateMatchedSpine(launch.nodeFrequencyHz, input, beam, modes[0].lam);
    const snapshot = createSnapshot(input, beam, modes, launch, matchedSpine, matchedNodeSpine);
    return { input, beam, modes, launch, matchedSpine, matchedNodeSpine, snapshot };
  }

  const api = {
    DEFAULTS,
    GRAIN_TO_KG,
    IN_TO_M,
    LBF_TO_N,
    parseInputs,
    validateInputs,
    calculateBeamProperties,
    krylovShear,
    krylovD2,
    krylovD3,
    bisectRoot,
    evaluateModalSystem,
    findModeRoots,
    evaluateModeShape,
    calculateMode,
    calculateModes,
    calculateLaunch,
    calculateMatchedSpine,
    createSnapshot,
    calculateAll
  };
  root.BeamCalculations = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})(typeof globalThis !== "undefined" ? globalThis : this);
