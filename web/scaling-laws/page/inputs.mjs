// The nine inputs of the tokamak set in the order of the Fortran source, and plasmas to start from.
export const INPUTS = [
  {id: "current", symbol: "I", name: "Plasma current", unit: "MA", trend: "plasma current"},
  {id: "field", symbol: "B", name: "Magnetic field", unit: "T", trend: "field"},
  {id: "density", symbol: "n", name: "Density", unit: "10¹⁹ m⁻³", trend: "density"},
  {id: "power", symbol: "P", name: "Loss power", unit: "MW", trend: "power"},
  {id: "size", symbol: "R", name: "Major radius", unit: "m", trend: "major radius"},
  {id: "triangularity", symbol: "1 + δ", name: "1 + triangularity", unit: "", trend: "triangularity"},
  {id: "elongation", symbol: "κ", name: "Elongation", unit: "", trend: "elongation"},
  {id: "aspect", symbol: "a/R", name: "Inverse aspect ratio", unit: "", trend: "inverse aspect ratio"},
  {id: "mass", symbol: "M", name: "Ion mass", unit: "u", trend: "ion mass"},
];
// Sources: ITER as in docs/scaling-laws.md. SPARC: 10.1017/S0022377820001257, tables 1 and 2. EXL-50:
// 10.1088/1741-4326/ac71b6, geometric mean of the ranges of three discharges, elongation and hydrogen assumed. ASDEX Upgrade: mean of its rows
export const PRESETS = [
  {name: "ITER", values: [15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5]},
  {name: "SPARC", values: [8.7, 12.2, 31, 29, 1.85, 1.54, 1.75, 0.308, 2.5]},
  {name: "Start of EXL-50", values: [0.08, 0.46, 0.045, 0.05, 0.52, 1, 1.4, 0.63, 1]},
  {name: "ASDEX Upgrade", values: [0.932, 2.22, 7.19, 5.81, 1.642, 1.242, 1.602, 0.3086, 1.98]},
];
export const NUMBERS = [
  {symbol: "ρ*", name: "Gyroradius over minor radius"}, {symbol: "β", name: "Plasma over magnetic pressure"},
  {symbol: "ν*", name: "Collisionality"}, {symbol: "q", name: "Safety factor"},
  {symbol: "1 + δ", name: "1 + triangularity"}, {symbol: "κ", name: "Elongation"}, {symbol: "a/R", name: "Inverse aspect ratio"},
  {symbol: "M", name: "Ion mass"},
];
