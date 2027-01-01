// A headless Chromium with a page from a directory, for the checks of the pages.
// CHROMIUM names the program (default chromium).
import {spawn} from "node:child_process";
import {createServer} from "node:http";
import {mkdtempSync, readFileSync, rmSync, writeFileSync} from "node:fs";
import {tmpdir} from "node:os";
import {join} from "node:path";

/** Opens the page of a directory. shots: directory for screenshots, or nothing. */
export async function openPage(dir, shots) {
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
  const size = (width, height) => send("Emulation.setDeviceMetricsOverride", {width, height, deviceScaleFactor: 1, mobile: width < 500});
  const shot = async (name) => {
    if (!shots) return;
    const {data} = await send("Page.captureScreenshot", {captureBeyondViewport: true, clip: {...(await send("Page.getLayoutMetrics")).cssContentSize, scale: 1}});
    writeFileSync(join(shots, `${name}.png`), Buffer.from(data, "base64"));
  };
  const expect = (ok, text) => { if (!ok) problems.push(text); };
  const pause = (ms) => new Promise((done) => setTimeout(done, ms));
  const dark = (on) => send("Emulation.setEmulatedMedia", {features: on ? [{name: "prefers-color-scheme", value: "dark"}] : []});
  const go = async (address) => {
    await send("Page.navigate", {url: "about:blank"});
    await send("Page.navigate", {url: home + address});
    await pause(500);
  };
  /** Every control has a name, and the page fits a phone. */
  const accessible = async () => {
    expect(await run(`[...document.querySelectorAll("input, button, svg[role=img]")].filter((e) => !(e.labels?.length || e.getAttribute("aria-label") || e.getAttribute("aria-labelledby") || e.textContent.trim())).length`) === 0, "control without a name");
    await run(`document.getElementById("input-box").open = true`);
    for (const width of [320, 390]) {
      await size(width, 800);
      await pause(300);
      const wide = await run("document.documentElement.scrollWidth");
      expect(wide <= width, `page is ${wide} wide on a screen of ${width}`);
    }
  };
  /** Closes the browser, prints the verdict and ends the program. */
  const close = async () => {
    expect(foreign.length === 0, `requests to other servers: ${foreign}`);
    browser.removeAllListeners("exit");
    const closed = new Promise((done) => browser.on("exit", done));
    browser.kill();
    await closed;
    server.close();
    server.closeAllConnections();
    rmSync(user, {recursive: true, force: true, maxRetries: 5});
    console.log(problems.length ? `FAIL\n${problems.join("\n")}` : "PASS");
    process.exit(problems.length ? 1 : 0);
  };
  for (const domain of ["Runtime", "Network", "Page"]) await send(`${domain}.enable`);
  await size(1400, 900);
  await go("");
  return {run, key, size, shot, expect, pause, dark, go, accessible, close, send, problems};
}
