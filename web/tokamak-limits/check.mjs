// Compares the WebAssembly build with the native program number by number:
//   node check.mjs OUTDIR/milca_tokamak.mjs NATIVE_PROGRAM
// The limits come from the rounding of both programs (../rounding.mjs).
import {spawnSync} from "node:child_process";
import {pathToFileURL} from "node:url";
import {loadModel} from "./model.mjs";
import {compare, finish, heading, lastPlaces} from "../rounding.mjs";

const REPEATS = 8;
// The ITER-like case of test_tokamak_discharge with its four ramps.
const PAR = [6.2, 2.0, 1.75, 0.33, 5.3, 15.0, 1.0, 1.0, 0.3, 20.0, 1.0, 1.7, 0.005, 1.3, 0.3, 1.0, 2.5, 0.1, 0, 0];
const RAMPS = {
  "density ramp": [4, 2.4, -1, 15, 8, 1, 0, 0],
  "power ramp": [3, 1, 400, 15, 6, 1, 0, 0],
  "current ramp": [3, 1, -1, 24, 6, 1, 0, 0],
  "safe ramp": [2, 1.05, -1, 15, 4, 0.5, 0, 0],
};
const INTEGERS = {phase: 20, cause: 21, mode: 24};

const model = await loadModel((await import(pathToFileURL(process.argv[2]).href)).default);
const cases = Object.values(RAMPS).flatMap((ramp) => Array.from({length: REPEATS + 1}, (_, k) =>
  [PAR.map((v) => v * (1 + (k && lastPlaces()))), ramp]));

const browser = cases.map(([par, ramp]) => {
  const limits = model.limits(par), run = model.run(par, ramp);
  return [[limits.status, run.status, run.nrec], [...limits.out, ...limits.prof], run.series,
    run.profiles.slice(-model.nx * model.nprof)];
});
const child = spawnSync(process.argv[3], {input: cases.map((c) => c.flat().join(" ") + "\n").join(""), maxBuffer: 2 ** 30});
if (child.status !== 0) throw new Error(`native program: ${child.error ?? child.stderr}`);
const lines = child.stdout.toString().trim().split("\n").map((l) => l.trim().split(/\s+/).map(Number));
if (lines.length !== 4 * cases.length) throw new Error(`native program: ${lines.length} lines`);
const native = cases.map((_, k) => lines.slice(4 * k, 4 * k + 4));

const PARTS = ["limits", "history", "final profiles"];

let failed = 0;
console.log(heading);
Object.keys(RAMPS).forEach((name, c) => {
  const [a, b] = [native, browser].map((runs) => runs.slice(c * (REPEATS + 1), (c + 1) * (REPEATS + 1)));
  const exact = new Set([...a, ...b].map(discrete));
  if (exact.size > 1) {
    failed++;
    console.log(`${name}: native ${discrete(a[0])}, browser ${discrete(b[0])}, ${exact.size} versions in all runs`);
    return;
  }
  PARTS.forEach((part, p) => {
    failed += compare(name, part, a.map((r) => r[p + 1]), b.map((r) => r[p + 1]), part === "history" ? model.nser : 0);
  });
});
finish(failed);

// What rounding may not change: status, number of records, and the records at which the
// phase, the cause and the growing mode change.
function discrete([counts, , series]) {
  const changes = Object.entries(INTEGERS).map(([name, k]) => {
    const list = [];
    for (let i = 0, old; i < counts[2]; i++) {
      const v = series[i * model.nser + k];
      if (v !== old) list.push(`${v} from ${i}`);
      old = v;
    }
    return `${name} ${list.join(", ")}`;
  });
  return `status ${counts[0]} ${counts[1]}, ${counts[2]} records, ${changes.join("; ")}`;
}
