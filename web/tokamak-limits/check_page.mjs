// Drives the page in a headless Chromium as a reader with a keyboard would:
//   node check_page.mjs OUTDIR [SCREENSHOT_DIRECTORY]
// Needs CHROMIUM (default chromium). Every example has to report the end of the discharge that
// the model gives directly, every control needs a name, the page may not be wider than a
// phone, and it may not ask any other server.
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {loadModel} from "./model.mjs";
import {PRESETS, modelInput} from "./page/inputs.mjs";
import {openPage} from "../page_driver.mjs";

const dir = resolve(process.argv[2]), shots = process.argv[3];
const model = await loadModel((await import(pathToFileURL(join(dir, "milca_tokamak.mjs")).href)).default);
const {run, key, shot, expect, pause, dark, go, accessible, close, problems} = await openPage(dir, shots);
const settled = () => run(`new Promise((done, fail) => {
  const end = Date.now() + 60000;
  (function look() {
    const text = document.getElementById("verdict").textContent;
    if (/isruption|stopped/.test(text) && !document.getElementById("results").classList.contains("old")) return setTimeout(() => done(text), 100);
    if (Date.now() > end) return fail(new Error("no result: " + text + document.getElementById("problem").textContent));
    setTimeout(look, 30);
  })();
})`);

try {
  await settled();
  for (const [k, preset] of PRESETS.entries()) {
    await run(`document.querySelectorAll("#presets button")[${k}].focus()`);
    await key("Enter", 13);
    const text = await settled(), {par, ramp} = modelInput(preset.values), {series, nrec} = model.run(par, ramp);
    let quench = 0;
    while (quench < nrec && !(series[quench * model.nser + 20] >= 3 && series[quench * model.nser + 20] <= 5)) quench++;
    const expected = quench < nrec ? `after ${series[quench * model.nser].toFixed(3)} s` : "No disruption in";
    console.log(`${preset.name}: ${text}`);
    expect(text.includes(expected), `${preset.name}: expected "${expected}"`);
    expect(await run(`document.querySelectorAll("#limits .hit").length`) === (quench < nrec ? 1 : 0), `${preset.name}: limit that ended it is not marked`);
    await shot(`example-${k}`);
  }
  // Arrow keys move the time.
  await run(`document.getElementById("time").focus()`);
  const before = await run(`document.getElementById("now").textContent`);
  for (let k = 0; k < 30; k++) await key("ArrowRight", 39);
  await pause(200);
  expect(before !== await run(`document.getElementById("now").textContent`), "arrow keys do not move the time");
  await run(`document.querySelector("#window [value=quench]").click()`);
  await shot("disruption");
  await dark(true);
  await shot("dark");
  await dark(false);
  // A wrong value gets an answer.
  await run(`(() => { const e = document.getElementById("in-a"); e.value = 9; e.dispatchEvent(new Event("input")); })()`);
  expect((await run(`document.getElementById("problem").textContent`)).includes("Minor radius"), "no message about a wrong value");
  await accessible();
  await go("#n2=2.4&T0=10&dur=4&end=8");
  expect((await settled()).includes("radiation"), "address does not restore the discharge");
  await shot("phone");
} catch (error) {
  problems.push(String(error));
}
await close();
