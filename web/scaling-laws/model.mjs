// Calls of the WebAssembly build of milca_scaling_law and milca_scaling_diagnosis (docs/scaling-laws.md).
export const VERDICTS = ["agree", "open", "size", "sign"];

export async function loadModel(factory, rows) {
  const mod = await factory(), n = rows.length / 12;
  const f64 = (k) => mod._malloc(8 * k), i32 = (k) => mod._malloc(4 * k);
  const reals = (at, k) => Array.from(mod.HEAPF64.subarray(at / 8, at / 8 + k));
  const ints = (at, k) => Array.from(mod.HEAP32.subarray(at / 4, at / 4 + k));
  const values = f64(10 * n), device = i32(n), shot = i32(n), flags = i32(2);
  for (let k = 0; k < n; k++) {
    mod.HEAP32[device / 4 + k] = rows[12 * k];
    mod.HEAP32[shot / 4 + k] = rows[12 * k + 1];
    for (let j = 0; j < 10; j++) mod.HEAPF64[values / 8 + 10 * k + j] = Math.log(rows[12 * k + 2 + j]);
  }
  mod._sl_load(n, values, device, shot, flags, flags + 4);
  const [devices] = ints(flags, 1);
  const out = f64(90), part = f64(6), means = f64(9 * devices), counts = i32(devices), at = f64(9);
  return {
    devices,
    // raw numbers in the order of native.f90
    trends(input) {
      mod._sl_trends(input, out, flags);
      return [...reals(out, input ? 10 : 90), ...ints(flags, 1)];
    },
    slopes(input) {
      mod._sl_slopes(input, means, means + 8 * devices, counts);
      return [...reals(means, 2 * devices), ...ints(counts, devices)];
    },
    fit(without) {
      mod._sl_fit(without, part, flags);
      return [...reals(part, 5), ...ints(flags, 1)];
    },
    predict(point) {
      mod.HEAPF64.set(point, at / 8);
      mod._sl_predict(at, part);
      return reals(part, 3);
    },
    distance(kind, point, time) {
      mod.HEAPF64.set(point, at / 8);
      mod.HEAPF64.fill(0, means / 8, means / 8 + 9 * devices);
      mod._sl_distance(kind, at, time, out, part, means);
      return [...reals(out, 90), ...reals(part, 6), ...reals(means, 9 * devices)];
    },
  };
}
