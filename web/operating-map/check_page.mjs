// Drives the page of the operating map in a headless Chromium as a reader with a keyboard:
//   node check_page.mjs OUTDIR [SCREENSHOT_DIRECTORY]
// Both plants have to show the power, the gain and its probability that the model gives
// directly, every control needs a name, the page may not be wider than a phone, and it may
// not ask any other server.
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {loadMap} from "./model.mjs";
import {openPage} from "../page_driver.mjs";

const dir = resolve(process.argv[2]), load = (name) => import(pathToFileURL(join(dir, name)).href);
const {default: factory} = await load("milca_map.mjs"), {tables, cases} = await load("tables.mjs");
const {run, key, size, shot, expect, pause, dark, go, accessible, close, problems} = await openPage(dir, process.argv[3]);
const text = (id) => run(`document.getElementById("${id}").textContent`);
const number = (s) => { // as the page writes it, 1.1·10⁵ or −3
  const [, m, e] = s.match(/(−?\d+(?:\.\d+)?)(?:·10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+))?/);
  return Number(m.replace("−", "-")) * 10 ** Number([...(e ?? "⁰")].map((c) => "-0123456789"["⁻⁰¹²³⁴⁵⁶⁷⁸⁹".indexOf(c)]).join(""));
};
// The page recomputes 60 ms after a change.
const settled = () => run(`new Promise((done, fail) => {
  const end = Date.now() + 60000;
  (function look() {
    if (/^2000 plants/.test(document.getElementById("chance-note").textContent) && !/^Drawing/.test(document.getElementById("chance").textContent)
      && !document.getElementById("results").classList.contains("old")) return setTimeout(done, 100);
    if (Date.now() > end) return fail(new Error("no result: " + document.getElementById("verdict").textContent + document.getElementById("problem").textContent));
    setTimeout(look, 30);
  })();
})`);

try {
  for (const plant of ["iter", "stellaris"]) {
    if (plant !== "iter") await run(`document.querySelector("#plants [value=${plant}]").click()`);
    await pause(100);
    await settled();
    const map = await loadMap(factory, tables, cases[plant]), delta = map.change(1, 1);
    const n = map.node.density.value, heating = map.options[5] || map.node.auxiliary_power.value, hot = map.states(delta, n, heating).at(-1);
    const share = map.draw(true, 2000, delta, n, heating).filter((f) => f >= map.options[4] * heating).length / 20;
    const verdict = await text("verdict"), chance = await text("chance");
    console.log(`${plant}: ${verdict} ${chance} ${await text("best")}`);
    expect(Math.abs(number(verdict) / hot.fusion - 1) < 6e-3, `${plant}: fusion power ${verdict}, expected ${hot.fusion}`);
    expect(Math.abs(number(verdict.split("gain")[1]) / (hot.fusion / heating) - 1) < 6e-3, `${plant}: gain ${verdict}`);
    expect(Math.abs(number(chance) - share) <= 0.51, `${plant}: ${chance}, expected ${share}`);
    await shot(plant);
  }
  // The best point from the keyboard keeps all limits, the limits of the table agree.
  await go("");
  await settled();
  await run(`document.getElementById("go-best").focus()`);
  await key("Enter", 13);
  await pause(100);
  await settled();
  expect(Math.abs(number((await text("verdict")).split("gain")[1]) / number((await text("best")).split("gain")[1]) - 1) < 0.03, `best point: ${await text("verdict")} ${await text("best")}`);
  expect(await run(`[...document.querySelectorAll("#limits .amount")].every((e) => parseFloat(e.textContent.match(/[\\d.]+/)[0]) < 101)`), "best point beyond a limit");
  // A click on the map moves the operating point there.
  const before = await text("verdict");
  await run(`(() => { const b = document.getElementById("map").getBoundingClientRect();
    document.getElementById("map").dispatchEvent(new MouseEvent("click", {clientX: b.left + 0.5 * b.width, clientY: b.top + 0.5 * b.height, bubbles: true})); })()`);
  await pause(100);
  await settled();
  expect(before !== await text("verdict"), "a click on the map changes nothing");
  // Worse confinement lowers the power.
  await go("");
  await settled();
  const power = number(await text("verdict"));
  await run(`(() => { const e = document.getElementById("in-confinement_time"); e.value = 0.8; e.dispatchEvent(new Event("input")); })()`);
  await pause(150);
  await settled();
  expect(number(await text("verdict")) < 0.8 * power, `confinement has no effect: ${await text("verdict")}`);
  await run(`(() => { const e = document.getElementById("in-density"); e.value = 90; e.dispatchEvent(new Event("input")); })()`);
  expect((await text("problem")).includes("Density"), "no message about a wrong value");
  await dark(true);
  await go("");
  await settled();
  await shot("dark");
  await dark(false);
  await accessible();
  await go("#plant=stellaris&heating=0");
  await settled();
  expect((await text("chance")).includes("burn without heating"), `address does not restore the point: ${await text("chance")}`);
  await shot("phone");
} catch (error) {
  problems.push(String(error));
}
await close();
