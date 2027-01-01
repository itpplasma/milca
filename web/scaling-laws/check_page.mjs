// Drives the page about scaling laws in a headless Chromium as a reader with a keyboard:
//   node check_page.mjs OUTDIR [SCREENSHOT_DIRECTORY]
// The page has to show the exponents, the count of hidden tokamaks and the interval that the model gives directly, and
// the warnings of docs/scaling-laws.md. Every control needs a name, the page may not be wider than a phone, and it may
// not ask any other server.
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {loadModel} from "./model.mjs";
import {PRESETS} from "./page/inputs.mjs";
import {openPage} from "../page_driver.mjs";

const dir = resolve(process.argv[2]), load = (name) => import(pathToFileURL(join(dir, name)).href);
const {rows, devices} = await load("measurements.mjs"), model = await loadModel((await load("milca_scaling.mjs")).default, rows.flat());
const {run, key, size, shot, expect, pause, dark, go, accessible, close, problems} = await openPage(dir, process.argv[3]);
const text = (id) => run(`document.getElementById("${id}").textContent`);
const seconds = (s) => [...s.matchAll(/([\d.]+) (ms|s)\b/g)].map(([, v, u]) => Number(v) / (u === "ms" ? 1000 : 1));
const until = (test) => run(`new Promise((done, fail) => {
  const end = Date.now() + 90000;
  (function look() {
    if (${test}) return setTimeout(done, 150);
    if (Date.now() > end) return fail(new Error("no result: " + document.getElementById("problem").textContent));
    setTimeout(look, 30);
  })();
})`);
const answer = (id, word) => until(`document.getElementById("${id}").textContent.includes("${word}")`);

try {
  // Power: the two exponents have opposite signs, and agree once the other inputs are held.
  await answer("held", "other eight inputs held");
  const alone = model.trends(4), slopes = await text("slopes");
  const shown = (v, e) => `${v < 0 ? "−" : ""}${Math.abs(v).toFixed(2)} ± ${e.toFixed(2)}`;
  expect(slopes.includes(shown(alone[2], alone[3])) && slopes.includes(shown(alone[4], alone[5])), `exponents of the power: ${slopes}`);
  expect((await text("trend")) === "From tokamak to tokamak the confinement time rises with power. Inside a tokamak it falls.", await text("trend"));
  expect((await text("held")).includes("agree within their errors"), await text("held"));

  // The lines in the picture have these slopes, one per tokamak with an exponent, and the points are drawn.
  const drawn = await run(`(() => { const ends = (e) => ["x1", "y1", "x2", "y2"].map((k) => Number(e.getAttribute(k)));
    const canvas = document.querySelector("#cloud canvas"), dots = canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data.filter((_, i) => i % 4 === 3).filter(Boolean).length;
    return {between: ends(document.querySelector("#cloud .between")), inside: [...document.querySelectorAll("#cloud .inside")].map(ends), dots}; })()`);
  const steep = ([x1, y1, x2, y2]) => -(y2 - y1) / (x2 - x1), known = model.slopes(4).slice(0, 16).filter((_, g) => model.slopes(4)[16 + g] >= 0);
  const ratio = steep(drawn.between) / alone[2];
  expect(drawn.dots > 5000, `only ${drawn.dots} pixels of measurements`);
  expect(drawn.inside.length === known.length && drawn.inside.every((e, g) => Math.abs(steep(e) / ratio - known[g]) < 1e-3), `slopes in the picture: ${drawn.inside.map((e) => steep(e) / ratio)}, expected ${known}`);

  // Hidden tokamaks: counted here from the same fits.
  await answer("score", "expected");
  const off = devices.map((_, g) => { const [measured, predicted, sigma] = model.fit(g + 1); return Math.abs(measured - predicted) / sigma; });
  const count = (limit) => off.filter((d) => d < limit).length;
  const score = await text("score");
  console.log(score);
  expect(score.startsWith(`${count(1)} of 16 `) && score.includes(`. ${count(1.96)} of 16 lie inside 95 %`) && score.endsWith("fails for TCV."), score);
  expect(await run(`document.querySelector("#hidden .row-name").textContent`) === "JT-60U", "hidden tokamaks are not in the order of their size");
  await shot("power");

  // Own plasma: every preset, with the warnings of the description.
  const warned = {ITER: ["Plasma current is 4.2", "2.9 times the largest"], SPARC: ["Plasma current is 3.5", "No tokamak is near"],
    "Start of EXL-50": ["All together", "Density is 8.4", "26 times below"], "ASDEX Upgrade": ["No warning"]};
  model.fit(0);
  for (const [k, p] of PRESETS.entries()) {
    await run(`document.querySelectorAll("#presets button")[${k}].focus()`);
    await key("Enter", 13);
    const [t, sigma] = model.predict(p.values.map(Math.log)), expected = [t, t - sigma, t + sigma].map(Math.exp);
    await pause(200);
    await answer("warnings", warned[p.name].at(-1));
    const got = seconds(await text("verdict")), list = await text("warnings");
    console.log(p.name, await text("verdict"), list);
    expect(got.length === 3 && got.every((v, j) => Math.abs(v / expected[j] - 1) < 6e-3), `${p.name}: ${await text("verdict")}, expected ${expected}`);
    for (const w of warned[p.name]) expect(list.includes(w), `${p.name}: no warning with "${w}"`);
    if (p.name === "SPARC") {
      await run(`document.querySelector("#kind [value='1']").click()`);
      expect((await text("warnings")).startsWith("No warning"), `SPARC in dimensionless numbers: ${await text("warnings")}`);
      await run(`document.querySelector("#kind [value='0']").click()`);
    }
  }
  await run(`(() => { const e = document.getElementById("in-field"); e.value = 90; e.dispatchEvent(new Event("input")); })()`);
  await pause(300);
  expect((await text("problem")).startsWith("Magnetic field: enter"), "no message about a wrong value");

  await dark(true);
  await go("?dark#over=density");
  await answer("score", "expected");
  expect((await text("trend")).includes("density"), `address does not restore the input: ${await text("trend")}`);
  await answer("verdict", "68 %");
  await shot("dark");
  await dark(false);
  await accessible();
  await pause(500);
  await shot("phone");
} catch (error) {
  problems.push(String(error));
}
await close();
