// Calls of the WebAssembly build of milca_operating_map (browser.f90).
export const STATE = ["density", "temperature", "needed", "fusion", "energy", "confinement", "helium", "zeff", "beta",
  "bremsstrahlung", "line", "synchrotron", "growth"];
const MOST = 8, NAME = 80;

export async function loadMap(factory, tables, text) {
  const mod = await factory();
  mod.FS.mkdir("knowledge");
  for (const name in tables) mod.FS.writeFile(`knowledge/${name}`, tables[name]);
  mod.FS.writeFile("case.nml", text);
  const f64 = (n) => mod._malloc(8 * n), i32 = (n) => mod._malloc(4 * n);
  const doubles = (at, n) => mod.HEAPF64.slice(at / 8, at / 8 + n);
  const put = (at, values) => { mod.HEAPF64.set(values, at / 8); return at; };
  const ints = i32(2), chars = mod._malloc(NAME);
  const name = (kind, k) => {
    mod._milca_map_names(kind, k, chars);
    return String.fromCharCode(...mod.HEAPU8.subarray(chars, chars + NAME)).trim();
  };
  mod._milca_map_open(ints);
  if (mod.HEAP32[ints / 4] !== 0) throw new Error(name(0, 0));
  const six = f64(6);
  mod._milca_map_sizes(ints, ints + 4, six);
  const [nodes, limits] = mod.HEAP32.slice(ints / 4, ints / 4 + 2), options = doubles(six, 6);
  const value = f64(nodes), sigma = f64(nodes), given = i32(nodes), change = f64(nodes);
  mod._milca_map_nodes(value, sigma, given);
  const values = f64(STATE.length * MOST), used = f64(limits * MOST);
  const state = (k) => ({...Object.fromEntries(doubles(values + 8 * k * STATE.length, STATE.length).entries().map(([i, v]) => [STATE[i], v])),
    used: doubles(used + 8 * k * limits, limits)});
  return {
    options, limitCount: limits,
    node: Object.fromEntries(Array.from({length: nodes}, (_, k) => [name(1, k + 1), {at: k, label: name(2, k + 1),
      value: mod.HEAPF64[value / 8 + k], sigma: mod.HEAPF64[sigma / 8 + k], given: mod.HEAP32[given / 4 + k] === 1}])),
    limits: Array.from({length: limits}, (_, k) => ({quantity: name(3, k + 1), bound: name(4, k + 1)})),
    change(length, field) {
      mod._milca_map_change(length, field, change);
      return doubles(change, nodes);
    },
    grid(delta, density, temperature) {
      const nn = density.length, nt = temperature.length, all = nn * nt;
      const d = put(f64(nn), density), t = put(f64(nt), temperature), v = f64(2 * all), u = f64(limits * all);
      mod._milca_map_grid(put(change, delta), nn, nt, d, t, v, u);
      const result = {values: doubles(v, 2 * all), used: doubles(u, limits * all)};
      for (const p of [d, t, v, u]) mod._free(p);
      return result;
    },
    states(delta, density, heating) {
      mod._milca_map_states(put(change, delta), density, heating, ints, values, used);
      return Array.from({length: mod.HEAP32[ints / 4]}, (_, k) => state(k));
    },
    best(delta) {
      mod._milca_map_best(put(change, delta), ints, ints + 4, values, used);
      const [found, ignited] = mod.HEAP32.slice(ints / 4, ints / 4 + 2);
      return {found: found === 1, ignited: ignited === 1, ...state(0)};
    },
    draw(first, count, delta, density, heating) {
      const f = f64(count);
      mod._milca_map_draw(first ? 1 : 0, count, put(change, delta), density, heating, f);
      const result = doubles(f, count);
      mod._free(f);
      return result;
    },
  };
}
