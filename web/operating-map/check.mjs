// Compares the WebAssembly build of the operating map with the native program number by number:
//   node check.mjs OUTDIR NATIVE_DIRECTORY
// NATIVE_DIRECTORY holds the program `native` and knowledge/, the tables of the repository.
// The browser reads them as tables.mjs rewrites them. The limits come from the rounding of
// both programs (../rounding.mjs).
import {spawnSync} from "node:child_process";
import {copyFileSync} from "node:fs";
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {STATE, loadMap} from "./model.mjs";
import {compare, finish, heading, lastPlaces} from "../rounding.mjs";

const REPEATS = 8, POINTS = 12, DRAWS = 200;
const [out, work] = process.argv.slice(2).map((d) => resolve(d));
const load = (name) => import(pathToFileURL(join(out, name)).href);
const {default: factory} = await load("milca_map.mjs"), {tables, cases} = await load("tables.mjs");
const steps = (lo, hi) => Array.from({length: POINTS}, (_, k) => lo * (hi / lo) ** (k / (POINTS - 1)));
const PARTS = ["tables", "map of heating", "map of limits", "steady states", "best state", "drawn errors"];

let failed = 0;
console.log(heading);
for (const name in cases) {
  const map = await loadMap(factory, tables, cases[name]), {node, options} = map;
  // The design, and a smaller device with a higher field, better confinement and less density.
  const changes = {[name]: [1, 1, 0, 1], [`${name}, changed`]: [0.8, 1.2, 0.2, 0.9]};
  for (const title in changes) {
    const [length, field, confinement, part] = changes[title];
    const heating = options[5] || node.auxiliary_power.value;
    const inputs = Array.from({length: REPEATS + 1}, (_, r) => {
      const off = () => 1 + (r && lastPlaces());
      const delta = Array.from(map.change(length, field));
      delta[node.confinement_time.at] += confinement;
      return {density: part * node.density.value * off(), heating: heating * off(), delta: delta.map((d) => d + off() - 1),
        n: steps(node.density.value * options[0], node.density.value * options[1]).map((v) => v * off()), t: steps(options[2], options[3]).map((v) => v * off())};
    });
    const nodes = Object.values(node);
    const browser = inputs.map(({density, heating, n, t, delta}) => {
      const grid = map.grid(delta, n, t), states = map.states(delta, density, heating), best = map.best(delta);
      const flat = (s) => STATE.map((k) => s[k]);
      return [[states.length, Number(best.found), Number(best.ignited)], [...nodes.map((d) => d.value), ...nodes.map((d) => d.sigma)], [...grid.values], [...grid.used],
        [...states.flatMap(flat), ...states.flatMap((s) => [...s.used])], [...flat(best), ...best.used],
        [...map.draw(true, DRAWS, delta, density, heating)]];
    });
    copyFileSync(new URL(`../../examples/operating-map/${name}.nml`, import.meta.url), join(work, "case.nml"));
    const text = inputs.map(({density, heating, n, t, delta}) => `${[density, heating, ...n, ...t, ...delta].join("\n")}\n`).join("");
    const child = spawnSync(join(work, "native"), {cwd: work, input: text, maxBuffer: 2 ** 30});
    if (child.status !== 0) throw new Error(`native program: ${child.error ?? child.stderr}`);
    const lines = child.stdout.toString().replace(/\n$/, "").split("\n").map((l) => l.trim().split(/\s+/).filter(Boolean).map(Number));
    const size = PARTS.length + 1, native = inputs.map((_, r) => lines.slice(size * r, size * (r + 1)));
    const counts = new Set([...native, ...browser].map((r) => String(r[0])));
    if (counts.size > 1) {
      failed++;
      console.log(`${title}: number of states, best state found, ignited: native ${native[0][0]}, browser ${browser[0][0]}`);
      continue;
    }
    // Points of the map and drawn values are many samples of the same error, as in a history.
    const stride = [0, 2, map.limits.length, 0, 0, 1];
    PARTS.forEach((p, k) => { failed += compare(title, p, native.map((r) => r[k + 1]), browser.map((r) => r[k + 1]), stride[k]); });
  }
}
finish(failed);
