// Compares the page's calls with the native program:
//   node check.mjs OUTDIR NATIVE [SCALING_LAW INPUT]
// Same Fortran source, two compilers and two sets of matrix routines. The maximum of the likelihood stops at a gradient
// of 1e-6, which leaves up to 1e-5 between the two (3e-6 seen). Least squares inside of a device
// have to agree to 1e-9. With the program scaling_law the printed ITER prediction has to be the same as well.
import {execFileSync} from "node:child_process";
import {readFileSync} from "node:fs";
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {loadModel} from "./model.mjs";
import {PRESETS} from "./page/inputs.mjs";

const dir = resolve(process.argv[2]), load = (f) => import(pathToFileURL(join(dir, f)).href);
const {rows, devices} = await load("measurements.mjs");
const started = performance.now();
const model = await loadModel((await load("milca_scaling.mjs")).default, rows.flat());
const points = PRESETS.map((p) => p.values.map(Math.log));
const native = execFileSync(resolve(process.argv[3]), [join(dir, "rows.txt")], {input: points.map((p) => p.join(" ")).join("\n") + "\n", maxBuffer: 1e8})
  .toString().trim().split("\n").map((l) => { const [name, ...v] = l.trim().split(/\s+/); return {name, v: v.map(Number)}; });
const browser = [], add = (name, v) => browser.push({name, v});
for (let k = 0; k <= 9; k++) {
  add("trends", model.trends(k));
  if (k) add("slopes", model.slopes(k));
}
for (let k = 0; k <= devices.length; k++) add("fit", model.fit(k));
for (const p of points) {
  const predicted = model.predict(p);
  add("predict", predicted);
  for (const kind of [0, 1]) add("distance", model.distance(kind, p, predicted[0]));
}
const worst = {};
let failed = browser.length !== native.length;
browser.forEach((b, i) => {
  const n = native[i];
  if (b.name !== n?.name || b.v.length !== n.v.length || !b.v.every(Number.isFinite)) { failed = true; console.log("unlike", i, b.name, n?.name); return; }
  b.v.forEach((v, k) => {
    // Integers and verdicts are equal, other numbers within the limit times their size, at least 1e-3
    const limit = {trends: 1e-5, slopes: 1e-9, fit: 1e-5, predict: 1e-5, distance: 1e-5}[b.name];
    const d = Math.abs(v - n.v[k]) / Math.max(1e-3, Math.abs(n.v[k]));
    worst[b.name] = Math.max(worst[b.name] ?? 0, d);
    if (!(d < limit)) { failed = true; console.log(b.name, i, k, v, n.v[k]); }
  });
});
console.log("largest relative difference", worst, `${((performance.now() - started) / 1000).toFixed(1)} s`);
if (process.argv[4]) {
  const [time, sigma] = model.predict(PRESETS[0].values.map(Math.log));
  const text = execFileSync(resolve(process.argv[4]), [resolve(process.argv[5])], {cwd: dir, maxBuffer: 1e8}).toString();
  const printed = text.match(/^ITER.*: +(\S+), one sigma from +(\S+) +to +(\S+)/m).slice(1).map(Number);
  [time, time - sigma, time + sigma].forEach((v, k) => {
    if (Math.abs(Math.exp(v) / printed[k] - 1) > 5e-3) { failed = true; console.log("program", printed[k], "page", Math.exp(v)); }
  });
  console.log("program", printed, "page", [time, time - sigma, time + sigma].map((v) => Math.exp(v).toPrecision(4)));
}
if (failed) { console.log("FAILED"); process.exit(1); }
