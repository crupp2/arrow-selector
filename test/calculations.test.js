const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");
const calculations = require("../calculations");

const html = fs.readFileSync(path.join(__dirname, "..", "index.html"), "utf8");
const script = html.match(/<script>([\s\S]*)<\/script>/)[1];

function createCalculator(overrides = {}) {
  const elements = {};
  const inputHandlers = {};
  const inputs = [];
  const plotCalls = [];

  for (const match of html.matchAll(/<input\b([^>]*)>/g)) {
    const attributes = match[1];
    const id = attributes.match(/\bid="([^"]+)"/)[1];
    const input = {
      id,
      value: overrides[id] ?? attributes.match(/\bvalue="([^"]+)"/)[1],
      dataset: { dec: attributes.match(/\bdata-dec="([^"]+)"/)[1] },
      addEventListener(event, handler) {
        (inputHandlers[id] ??= {})[event] = handler;
      }
    };
    elements[id] = input;
    inputs.push(input);
  }

  for (const match of html.matchAll(/\bid="([^"]+)"/g)) {
    const id = match[1];
    if (elements[id]) continue;
    elements[id] = {
      innerHTML: "",
      style: {},
      addEventListener() {},
      appendChild() {},
      getContext() {
        return new Proxy({}, {
          get: (_, property) => property === "measureText"
            ? () => ({ width: 0 })
            : (...args) => plotCalls.push([property, ...args])
        });
      }
    };
  }

  let urlUpdates = 0;
  const document = {
    getElementById: id => elements[id],
    querySelectorAll: () => inputs,
    createElement: () => ({})
  };
  const context = {
    document,
    BeamCalculations: calculations,
    window: {
      location: { search: "", pathname: "/index.html" },
      history: { replaceState() { urlUpdates++; } }
    },
    URLSearchParams,
    localStorage: { getItem: () => null, setItem() {}, removeItem() {} },
    navigator: {},
    console,
    Math,
    Number,
    isNaN,
    isFinite,
    JSON,
    setTimeout() {}
  };

  vm.createContext(context);
  vm.runInContext(script, context);

  return {
    elements,
    inputHandlers,
    getPlotCalls() {
      return plotCalls;
    },
    getSnapshot() {
      return JSON.parse(JSON.stringify(vm.runInContext("latestSnapshot", context)));
    },
    getUrlUpdateCount() {
      return urlUpdates;
    }
  };
}

test("default inputs produce the expected beam, modal, launch, and matched-spine results", () => {
  const calculator = createCalculator();

  assert.deepStrictEqual(calculator.getSnapshot(), {
    L_in: "28.00",
    rho_gr_in: "8.50",
    M1_gr: "10",
    d1_in: "0.00",
    M2_gr: "100",
    d2_in: "0.00",
    Ls_in: "28.00",
    Fs_lbf: "1.94",
    spine_thou: "340",
    EI_lbf_in2: "2609.49",
    total_mass_gr: "348.00",
    cg_left_in: "17.62",
    cg_right_in: "10.38",
    mode1_hz: "145.50",
    mode1_nodes_left_in: "7.338; 22.055",
    mode1_nodes_right_in: "20.662; 5.945",
    mode2_hz: "407.57",
    mode2_nodes_left_in: "5.017; 14.839; 24.520",
    mode2_nodes_right_in: "22.983; 13.161; 3.480",
    Fd_lbf: "30.0",
    Ld_in: "16.00",
    Lp_in: "8.50",
    cycle_factor_c: "1.0",
    v0_fps: "160.89",
    v0_ms: "49.04",
    t_ms: "13.017",
    f_hz: "76.82",
    tn_ms: "13.619",
    fn_hz: "73.43",
    matched_spine_t_thou: "1219.7",
    matched_spine_tn_thou: "1335.1"
  });
});

test("changed inputs recalculate all beam, modal, launch, and matched-spine results", () => {
  const calculator = createCalculator({
    L: "30",
    rho: "9",
    M1: "20",
    d1: "1.5",
    M2: "80",
    d2: "2",
    Ls: "28",
    Fs: "2",
    spine: "320",
    Fd: "35",
    Ld: "18",
    Lp: "9",
    cf: "1.2"
  });

  assert.deepStrictEqual(calculator.getSnapshot(), {
    L_in: "30.00",
    rho_gr_in: "9.00",
    M1_gr: "20",
    d1_in: "1.50",
    M2_gr: "80",
    d2_in: "2.00",
    Ls_in: "28.00",
    Fs_lbf: "2.00",
    spine_thou: "320",
    EI_lbf_in2: "2858.33",
    total_mass_gr: "370.00",
    cg_left_in: "17.08",
    cg_right_in: "12.92",
    mode1_hz: "21.78",
    mode1_nodes_left_in: "10.512",
    mode1_nodes_right_in: "19.488",
    mode2_hz: "303.45",
    mode2_nodes_left_in: "5.824; 16.829",
    mode2_nodes_right_in: "24.176; 13.171",
    Fd_lbf: "35.0",
    Ld_in: "18.00",
    Lp_in: "9.00",
    cycle_factor_c: "1.2",
    v0_fps: "178.76",
    v0_ms: "54.49",
    t_ms: "13.180",
    f_hz: "91.04",
    tn_ms: "12.476",
    fn_hz: "96.19",
    matched_spine_t_thou: "18.3",
    matched_spine_tn_thou: "16.4"
  });
});

test("blur recalculates modal results after rounding an edited input", () => {
  const calculator = createCalculator();
  const initial = calculator.getSnapshot();

  calculator.elements.L.value = "28.876";
  calculator.inputHandlers.L.input();
  const beforeBlur = calculator.getSnapshot();
  const urlUpdatesBeforeBlur = calculator.getUrlUpdateCount();

  calculator.inputHandlers.L.blur();
  const afterBlur = calculator.getSnapshot();

  assert.equal(calculator.elements.L.value, "28.88");
  assert.equal(afterBlur.L_in, "28.88");
  assert.notEqual(beforeBlur.mode1_hz, afterBlur.mode1_hz);
  assert.notEqual(beforeBlur.mode1_nodes_left_in, afterBlur.mode1_nodes_left_in);
  assert.notEqual(afterBlur.mode1_hz, initial.mode1_hz);
  assert.equal(calculator.getUrlUpdateCount(), urlUpdatesBeforeBlur + 1);
});

test("input changes refresh the mode table and redraw the plot", () => {
  const calculator = createCalculator();
  const initialTable = calculator.elements.modeTable.innerHTML;
  const initialPlotCalls = calculator.getPlotCalls().length;

  calculator.elements.M1.value = "25";
  calculator.inputHandlers.M1.input();

  assert.notEqual(calculator.elements.modeTable.innerHTML, initialTable);
  assert.match(calculator.elements.modeTable.innerHTML, /Mode 1/);
  assert.ok(calculator.getPlotCalls().length > initialPlotCalls);
});

test("invalid inputs clear stale modal results and plot", () => {
  const calculator = createCalculator();
  const initialPlotCalls = calculator.getPlotCalls().length;
  calculator.elements.L.value = "0";
  calculator.inputHandlers.L.input();

  assert.equal(calculator.elements.modeTable.innerHTML, "");
  assert.equal(calculator.getSnapshot(), null);
  assert.equal(calculator.elements.errBox.style.display, "block");
  assert.ok(calculator.getPlotCalls().length > initialPlotCalls);
});

test("input parsing and validation cover defaults and invalid values", () => {
  const parsed = calculations.parseInputs(calculations.DEFAULTS);
  assert.equal(parsed.L, 28);
  assert.equal(calculations.validateInputs(parsed), null);
  assert.match(calculations.validateInputs({ ...parsed, L: NaN }), /Invalid input/);
});

test("beam properties and Krylov functions return expected values", () => {
  const input = calculations.parseInputs(calculations.DEFAULTS);
  const beam = calculations.calculateBeamProperties(input);
  assert.equal(beam.beamMass, 238);
  assert.ok(beam.totalMass > beam.beamMass);
  assert.equal(beam.xCG + beam.xCGRight, input.L);
  assert.equal(calculations.krylovShear(0, 1), 0);
  assert.equal(calculations.krylovD2(0, 1), 0);
  assert.equal(calculations.krylovD3(0, 1), 0);
  assert.ok(calculations.krylovShear(0.5, 1) > 0);
  assert.ok(calculations.krylovD2(0.5, 1) > 0);
});

test("root finding handles roots, endpoints, and invalid brackets", () => {
  assert.ok(Math.abs(calculations.bisectRoot(x => x * x - 2, 0, 2) - Math.sqrt(2)) < 1e-10);
  assert.equal(calculations.bisectRoot(x => x, 0, 2), 0);
  assert.throws(() => calculations.bisectRoot(x => x * x + 1, 0, 2), RangeError);
});

test("modal system, mode shape, modes, and roots are calculated", () => {
  const input = calculations.parseInputs(calculations.DEFAULTS);
  const beam = calculations.calculateBeamProperties(input);
  const roots = calculations.findModeRoots(input, beam);
  const system = calculations.evaluateModalSystem(roots[0], input, beam);
  const mode = calculations.calculateMode(roots[0], 1, input, beam, 100);
  const modes = calculations.calculateModes(input, beam);

  assert.equal(roots.length, 2);
  assert.ok(Number.isFinite(system.det));
  assert.ok(Number.isFinite(calculations.evaluateModeShape(0.5, roots[0], system, input)));
  assert.equal(mode.xs.length, 101);
  assert.equal(mode.wNorm.length, 101);
  assert.equal(mode.mode, 1);
  assert.equal(modes.length, 2);
  assert.ok(modes[0].freqHz > 0);
});

test("launch, matched spine, snapshot, and aggregate calculations are tested", () => {
  const input = calculations.parseInputs(calculations.DEFAULTS);
  const beam = calculations.calculateBeamProperties(input);
  const modes = calculations.calculateModes(input, beam);
  const launch = calculations.calculateLaunch(input, beam, modes);
  const matched = calculations.calculateMatchedSpine(launch.frequencyHz, input, beam, modes[0].lam);
  const snapshot = calculations.createSnapshot(input, beam, modes, launch, matched, matched);
  const aggregate = calculations.calculateAll(calculations.DEFAULTS);

  assert.ok(launch.velocityMs > 0);
  assert.ok(launch.transitSeconds > 0);
  assert.ok(Number.isFinite(matched));
  assert.ok(Number.isNaN(calculations.calculateMatchedSpine(0, input, beam, modes[0].lam)));
  assert.equal(snapshot.mode1_hz, modes[0].freqHz.toFixed(2));
  assert.equal(aggregate.snapshot.mode1_hz, snapshot.mode1_hz);
  assert.match(calculations.calculateAll({ ...calculations.DEFAULTS, L: "0" }).error, /Invalid input/);
});
