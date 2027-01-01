// Drives the page in a headless Chromium as a reader with a keyboard would:
//   node check_page.mjs OUTDIR [SCREENSHOT_DIRECTORY]
// Needs CHROMIUM (default chromium). Every example has to report the end of the discharge that
// the model gives directly, every control needs a name, the page may not be wider than a
// phone, and it may not ask any other server.
import {spawn} from "node:child_process";
import {createServer} from "node:http";
import {mkdtempSync, readFileSync, rmSync, writeFileSync} from "node:fs";
import {tmpdir} from "node:os";
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {loadModel} from "./model.mjs";
import {PRESETS, modelInput} from "./page/inputs.mjs";

const dir = resolve(process.argv[2]), shots = process.argv[3];
const model = await loadModel((await import(pathToFileURL(join(dir, "milca_tokamak.mjs")).href)).default);
const types = {html: "text/html", css: "text/css", mjs: "text/javascript"};
const server = createServer((request, response) => {
  try {
    const name = new URL(request.url, "http://x").pathname.slice(1) || "index.html";
    response.setHeader("Content-Type", types[name.split(".").pop()] ?? "text/plain");
    response.end(readFileSync(join(dir, name)));
  } catch {
    response.writeHead(404).end();
  }
}).listen(0, "127.0.0.1");
await new Promise((done) => server.on("listening", done));
const home = `http://127.0.0.1:${server.address().port}/`;
const user = mkdtempSync(join(tmpdir(), "page-"));
const browser = spawn(process.env.CHROMIUM ?? "chromium", ["--headless=new", "--no-sandbox", "--disable-gpu", "--remote-debugging-port=0",
  `--user-data-dir=${user}`, "about:blank"]);
const address = await new Promise((done, fail) => {
  let text = "";
  browser.stderr.on("data", (d) => { const m = (text += d).match(/ws:\/\/\S+/); if (m) done(m[0]); });
  browser.on("exit", () => fail(new Error(text)));
  browser.on("error", fail);
});
const targets = await (await fetch(`http://${new URL(address).host}/json`)).json();
const socket = new WebSocket(targets.find((t) => t.type === "page").webSocketDebuggerUrl);
await new Promise((done) => { socket.onopen = done; });
const waiting = new Map(), problems = [], foreign = [];
let count = 0;
socket.onmessage = ({data}) => {
  const m = JSON.parse(data);
  if (m.id) return waiting.get(m.id)(m);
  if (m.method === "Runtime.exceptionThrown") problems.push(m.params.exceptionDetails.exception?.description ?? m.params.exceptionDetails.text);
  if (m.method === "Runtime.consoleAPICalled" && m.params.type === "error") problems.push(JSON.stringify(m.params.args));
  if (m.method === "Network.requestWillBeSent" && !/^(data|blob):/.test(m.params.request.url) && !m.params.request.url.startsWith(home)) foreign.push(m.params.request.url);
};
const send = (method, params = {}) => new Promise((done, fail) => {
  waiting.set(++count, (m) => (m.error ? fail(new Error(`${method}: ${m.error.message}`)) : done(m.result)));
  socket.send(JSON.stringify({id: count, method, params}));
});
const run = async (expression) => {
  const r = await send("Runtime.evaluate", {expression, awaitPromise: true, returnByValue: true});
  if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception.description);
  return r.result.value;
};
const key = async (name, code) => {
  const text = name === "Enter" ? "\r" : undefined;
  await send("Input.dispatchKeyEvent", {type: "keyDown", key: name, windowsVirtualKeyCode: code, text});
  await send("Input.dispatchKeyEvent", {type: "keyUp", key: name, windowsVirtualKeyCode: code});
};
const settled = () => run(`new Promise((done, fail) => {
  const end = Date.now() + 60000;
  (function look() {
    const text = document.getElementById("verdict").textContent;
    if (/isruption|stopped/.test(text) && !document.getElementById("results").classList.contains("old")) return setTimeout(() => done(text), 100);
    if (Date.now() > end) return fail(new Error("no result: " + text + document.getElementById("problem").textContent));
    setTimeout(look, 30);
  })();
})`);
const size = (width, height) => send("Emulation.setDeviceMetricsOverride", {width, height, deviceScaleFactor: 1, mobile: width < 500});
const shot = async (name) => {
  if (!shots) return;
  const {data} = await send("Page.captureScreenshot", {captureBeyondViewport: true, clip: {...(await send("Page.getLayoutMetrics")).cssContentSize, scale: 1}});
  writeFileSync(join(shots, `${name}.png`), Buffer.from(data, "base64"));
};
const expect = (ok, text) => { if (!ok) problems.push(text); };

try {
  for (const domain of ["Runtime", "Network", "Page"]) await send(`${domain}.enable`);
  await size(1400, 900);
  await send("Page.navigate", {url: home});
  await new Promise((done) => setTimeout(done, 500));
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
  await new Promise((done) => setTimeout(done, 200));
  expect(before !== await run(`document.getElementById("now").textContent`), "arrow keys do not move the time");
  await run(`document.querySelector("#window [value=quench]").click()`);
  await shot("disruption");
  await send("Emulation.setEmulatedMedia", {features: [{name: "prefers-color-scheme", value: "dark"}]});
  await shot("dark");
  await send("Emulation.setEmulatedMedia", {features: []});
  // A wrong value gets an answer.
  await run(`(() => { const e = document.getElementById("in-a"); e.value = 9; e.dispatchEvent(new Event("input")); })()`);
  expect((await run(`document.getElementById("problem").textContent`)).includes("Minor radius"), "no message about a wrong value");
  expect(await run(`[...document.querySelectorAll("input, button, svg[role=img]")].filter((e) => !(e.labels?.length || e.getAttribute("aria-label") || e.getAttribute("aria-labelledby") || e.textContent.trim())).length`) === 0, "control without a name");
  await run(`document.getElementById("input-box").open = true`);
  for (const width of [320, 390]) {
    await size(width, 800);
    await new Promise((done) => setTimeout(done, 300));
    const wide = await run("document.documentElement.scrollWidth");
    expect(wide <= width, `page is ${wide} wide on a screen of ${width}`);
  }
  await send("Page.navigate", {url: "about:blank"});
  await send("Page.navigate", {url: `${home}#n2=2.4&T0=10&dur=4&end=8`});
  await new Promise((done) => setTimeout(done, 500));
  expect((await settled()).includes("radiation"), "address does not restore the discharge");
  await shot("phone");
  expect(foreign.length === 0, `requests to other servers: ${foreign}`);
} finally {
  browser.removeAllListeners("exit");
  const closed = new Promise((done) => browser.on("exit", done));
  browser.kill();
  await closed;
  server.close();
  server.closeAllConnections();
  rmSync(user, {recursive: true, force: true, maxRetries: 5});
}
console.log(problems.length ? `FAIL\n${problems.join("\n")}` : "PASS");
process.exit(problems.length ? 1 : 0);
