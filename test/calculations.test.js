const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const html = fs.readFileSync(path.join(__dirname, "..", "index.html"), "utf8");
const script = html.match(/<script>([\s\S]*)<\/script>/)[1];

function createCalculator(overrides = {}) {
  const elements = {};
  const inputHandlers = {};
  const inputs = [];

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
            : () => {}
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
