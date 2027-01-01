// Inputs of the model in its own order (docs/tokamak-limits-course.md), with ranges.
export const PARAMETERS = [
  {key: "R0", group: "machine", label: "Major radius", unit: "m", min: 0.5, max: 10, step: 0.05},
  {key: "a", group: "machine", label: "Minor radius", unit: "m", min: 0.15, max: 3.5, step: 0.05},
  {key: "kappa", group: "machine", label: "Elongation", unit: "", min: 1, max: 2.2, step: 0.05},
  {key: "delta", group: "machine", label: "Triangularity", unit: "", min: 0, max: 0.6, step: 0.01},
  {key: "B0", group: "machine", label: "Magnetic field on the axis", unit: "T", min: 0.5, max: 13, step: 0.1},
  {key: "Ip", group: "plasma", label: "Plasma current", unit: "MA", min: 0.1, max: 25, step: 0.1},
  {key: "q0", group: "details", label: "Safety factor on the axis", unit: "", min: 0.7, max: 2, step: 0.05},
  {key: "n", group: "plasma", label: "Density, line average", unit: "10²⁰ m⁻³", min: 0.05, max: 6, step: 0.05},
  {key: "npeak", group: "details", label: "Exponent of the density profile", unit: "", min: 0, max: 2, step: 0.1},
  {key: "T0", group: "plasma", label: "Temperature on the axis", unit: "keV", min: 0.5, max: 40, step: 0.5},
  {key: "Tpeak", group: "details", label: "Exponent of the temperature profile", unit: "", min: 0.5, max: 4, step: 0.1},
  {key: "Zeff", group: "details", label: "Effective charge", unit: "", min: 1, max: 4, step: 0.1},
  {key: "fimp", group: "plasma", label: "Light impurity, share of the density", unit: "%", scale: 0.01, min: 0, max: 5, step: 0.1},
  {key: "wall", group: "machine", label: "Wall radius over minor radius", unit: "", min: 1.05, max: 2, step: 0.05},
  {key: "tauw", group: "machine", label: "Time constant of the wall", unit: "ms", scale: 0.001, min: 1, max: 1000, step: 1},
  {key: "H", group: "plasma", label: "Confinement relative to the scaling law", unit: "", min: 0.3, max: 2, step: 0.05},
  {key: "M", group: "details", label: "Ion mass", unit: "u", min: 1, max: 3, step: 0.1},
  {key: "Tedge", group: "details", label: "Temperature at the edge", unit: "eV", scale: 0.001, min: 10, max: 500, step: 10},
];
// A target left empty keeps the starting value.
export const RAMP = [
  {key: "dur", label: "Length of the ramp", unit: "s", min: 0.05, max: 20, step: 0.05},
  {key: "n2", label: "Density at its end", unit: "10²⁰ m⁻³", min: 0.05, max: 10, step: 0.05, target: 0},
  {key: "P2", label: "Heating at its end", unit: "MW", min: 0, max: 800, step: 1, target: -1},
  {key: "I2", label: "Current at its end", unit: "MA", min: 0.1, max: 30, step: 0.1, target: 0},
  {key: "end", label: "End of the discharge", unit: "s", min: 0.1, max: 30, step: 0.1},
  {key: "settle", label: "Start of the ramp", unit: "s", min: 0, max: 5, step: 0.05},
];
export const GROUPS = {ramp: "Ramp", plasma: "Plasma at the start", machine: "Machine", details: "Profiles and composition"};

const LARGE = {R0: 6.2, a: 2, kappa: 1.75, delta: 0.33, B0: 5.3, Ip: 15, q0: 1, n: 1, npeak: 0.3, T0: 20, Tpeak: 1, Zeff: 1.7,
  fimp: 0.5, wall: 1.3, tauw: 300, H: 1, M: 2.5, Tedge: 100, dur: 3, n2: null, P2: null, I2: null, end: 6, settle: 1};
const MEDIUM = {...LARGE, R0: 1.65, a: 0.5, kappa: 1.6, delta: 0.2, B0: 2.5, Ip: 1, n: 0.6, npeak: 0.5, T0: 3, Tpeak: 1.5, fimp: 1,
  tauw: 10, M: 2, Tedge: 50, dur: 1, end: 1.5, settle: 0.2};
export const PRESETS = [
  {name: "Inside the limits", values: {...LARGE, n2: 1.05, dur: 2, end: 4, settle: 0.5}},
  {name: "Too much density", values: {...LARGE, T0: 10, n2: 2.4, dur: 4, end: 8}},
  {name: "Too much heating", values: {...LARGE, H: 1.5, P2: 400}},
  {name: "Too much current", values: {...LARGE, I2: 24}},
  {name: "Too many impurities", values: {...LARGE, fimp: 3, n2: 2.4, dur: 4, end: 8}},
  {name: "Heating switched off", values: {...LARGE, P2: 0, dur: 1}},
  {name: "Density in a smaller machine", values: {...MEDIUM, n2: 2}},
];

const plain = (x) => Number(x.toPrecision(12));
export function modelInput(v) {
  return {
    par: PARAMETERS.map(({key, scale = 1}) => plain(v[key] * scale)),
    ramp: RAMP.map(({key, target}) => v[key] ?? target),
  };
}

// The first reason why the model cannot run these values, or null.
export function problemWith(v) {
  for (const p of [...PARAMETERS, ...RAMP]) {
    if (v[p.key] === null && "target" in p) continue;
    if (!(v[p.key] >= p.min && v[p.key] <= p.max))
      return `${p.label}: enter a number from ${p.min} to ${p.max}${p.unit && ` ${p.unit}`}.`;
  }
  if (v.a >= v.R0) return "The minor radius has to be smaller than the major radius.";
  if (v.T0 * 1000 <= v.Tedge) return "The temperature on the axis has to exceed that at the edge.";
  return null;
}
