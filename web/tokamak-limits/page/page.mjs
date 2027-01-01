import {GROUPS, PARAMETERS, PRESETS, RAMP, modelInput, problemWith} from "./inputs.mjs";
import {format, html, linePlot, svg} from "./plot.mjs";

const NX = 65, NSER = 28, NPROF = 5;
// Columns of the history (docs/tokamak-limits-course.md).
const S = {t: 0, Ip: 1, T0: 2, W: 3, n: 4, fGW: 5, betaN: 6, q0: 7, q95: 8, li: 9, Z: 10, minor: 11, w21: 12, w32: 13, x21: 14, x32: 15,
  Prad: 16, Pohm: 17, Paux: 18, V: 19, phase: 20, cause: 21, ballooning: 22};
const PHASES = ["steady", "islands grow", "ideal mode grows", "thermal quench", "current quench", "ended", "completed"];
const [THERMAL_QUENCH, TERMINATED, SURVIVED] = [3, 5, 6];
const CAUSES = {
  1: ["magnetic islands", "Two chains of magnetic islands overlapped. Field lines then wander through the plasma and carry the heat out."],
  2: ["an external kink", "The twist of the field lines at the edge came too close to two turns around the ring per turn around the cross-section. The whole column bends, and nothing at the edge holds it."],
  3: ["the pressure limit", "The pressure fell off so steeply that the plasma bulged outwards on the side of weak field. This is the ballooning limit."],
  4: ["radiation", "The edge radiated more than the heat that reached it and turned cold. The cold zone moved inwards to r = 0.8 and the current channel shrank."],
};
const AT_EDGE = ["the surface q = 2 at the edge", "The surface where the field lines turn twice around the ring per turn around the cross-section reached the edge with its magnetic island. Field lines then lead out of the plasma and carry the heat along."];
const $ = (id) => document.getElementById(id);
const initial = PRESETS[0];
let values = {...initial.values}, result = null, shown = 0, plots = [], timer = 0, playing = 0, worker, jobs = 0;

// ---------------------------------------------------------------- inputs

function field(p) {
  const id = `in-${p.key}`, hint = `${id}-hint`;
  const number = html("input", {type: "number", id, min: p.min, max: p.max, step: "any", "aria-describedby": hint});
  const range = html("input", {type: "range", min: p.min, max: p.max, step: p.step, "aria-label": p.label, tabindex: "-1"});
  const row = html("div", {class: "field"},
    html("label", {for: id}, p.label), html("span", {class: "value"}, number, html("span", {class: "unit"}, p.unit)), range,
    html("small", {id: hint}, `${format(p.min)} to ${format(p.max)}${"target" in p ? ", empty: stays" : ""}`));
  const show = () => {
    const v = values[p.key];
    number.value = v ?? "";
    range.value = v ?? startOf(p.key) ?? p.min;
    range.classList.toggle("unused", v === null);
  };
  number.addEventListener("input", () => {
    values[p.key] = number.value === "" ? ("target" in p ? null : NaN) : Number(number.value);
    range.value = values[p.key] ?? startOf(p.key) ?? p.min;
    range.classList.toggle("unused", values[p.key] === null);
    changed();
  });
  range.addEventListener("input", () => {
    values[p.key] = Number(range.value);
    show();
    changed();
  });
  return {row, show};
}
const startOf = (key) => ({n2: values.n, I2: values.Ip, P2: result?.limits.out[12]})[key];

const fields = [];
for (const group in GROUPS) {
  const list = group === "ramp" ? RAMP : PARAMETERS.filter((p) => p.group === group);
  const box = html("fieldset", {}, html("legend", {}, GROUPS[group]));
  for (const p of list) {
    fields.push(field(p));
    box.append(fields.at(-1).row);
  }
  $("fields").append(box);
}
for (const preset of PRESETS) {
  const b = html("button", {type: "button", "aria-pressed": "false"}, preset.name);
  b.addEventListener("click", () => {
    values = {...preset.values};
    for (const f of fields) f.show();
    changed(0);
  });
  preset.button = b;
  $("presets").append(b);
}
$("inputs").addEventListener("submit", (e) => e.preventDefault());

// The address holds all values that differ from the first example, so a link repeats a discharge.
function fromAddress() {
  values = {...initial.values};
  for (const [k, v] of new URLSearchParams(location.hash.slice(1)))
    if (k in values) values[k] = v === "" ? null : Number(v);
  for (const f of fields) f.show();
}
function toAddress() {
  const changedValues = Object.entries(values).filter(([k, v]) => v !== initial.values[k]).map(([k, v]) => [k, v ?? ""]);
  history.replaceState(null, "", changedValues.length ? `#${new URLSearchParams(changedValues)}` : location.pathname + location.search);
}
addEventListener("hashchange", () => { fromAddress(); changed(0); });

function changed(delay = 300) {
  for (const p of PRESETS) p.button.setAttribute("aria-pressed", String(Object.keys(values).every((k) => values[k] === p.values[k])));
  clearTimeout(timer);
  stop();
  const problem = problemWith(values);
  $("problem").hidden = !problem;
  $("problem").textContent = problem ?? "";
  $("results").classList.toggle("old", true);
  if (!problem) timer = setTimeout(compute, delay);
}

// -------------------------------------------------------------- computing

let busy = false;
function compute() {
  toAddress();
  // A run that nobody waits for any more ends with its worker.
  if (!worker || busy) {
    worker?.terminate();
    worker = new Worker(new URL("worker.mjs", import.meta.url), {type: "module"});
    worker.onmessage = ({data}) => { if (data.id === jobs) finished(data); };
    worker.onerror = () => finished({error: "The model could not be loaded. Reload the page."});
  }
  busy = true;
  if (result) $("verdict").textContent = "Computing";
  worker.postMessage({id: ++jobs, ...modelInput(values)});
}

function finished(data) {
  busy = false;
  if (data.error || data.run.status) {
    $("problem").hidden = false;
    $("problem").textContent = data.error ?? "The model cannot run these values. Go back to an example and change one value at a time.";
    return;
  }
  const {run, limits} = data, n = run.nrec;
  const column = (k) => Float64Array.from({length: n}, (_, i) => run.series[i * NSER + k]);
  const c = Object.fromEntries(Object.entries(S).map(([k, j]) => [k, column(j)]));
  let quench = c.phase.findIndex((p) => p >= THERMAL_QUENCH && p <= TERMINATED);
  result = {limits, c, n, quench, profiles: run.profiles, ae: values.a * Math.sqrt(values.kappa), values: {...values}};
  // The record of the quench still holds the islands that set it off.
  if (quench >= 0) result.trigger = islandShares(c.w21[quench], c.w32[quench], c.x21[quench], c.x32[quench], result.ae);
  for (const k of ["x21", "x32"]) c[k] = c[k].map((x) => (x < 0 ? NaN : x));
  for (const k of ["21", "32"]) c[`w${k}`] = c[`w${k}`].map((w, i) => (Number.isNaN(c[`x${k}`][i]) || i >= quench && quench >= 0 ? NaN : 100 * w));
  for (const f of fields) f.show();
  $("results").classList.remove("old");
  $("time").max = n - 1;
  const q = document.querySelector("#window [value=quench]");
  q.disabled = quench < 0;
  if (quench < 0) document.querySelector("#window [value=all]").checked = true;
  verdict();
  tables();
  shown = quench < 0 ? n - 1 : Math.max(0, quench - 1);
  draw();
}

function verdict() {
  const {c, n, quench, limits} = result, end = c.t[n - 1];
  if (quench < 0) {
    $("verdict").textContent = c.phase[n - 1] === SURVIVED ? `No disruption in ${format(end)} s.` : `The computation stopped after ${format(end)} s at its largest number of steps, without a disruption.`;
    const near = limitRows(n - 1).filter((r) => r.acts).sort((a, b) => b.share - a.share)[0];
    $("why").textContent = `The nearest limit at the end is ${near.name.toLowerCase()}, at ${format(100 * near.share)} % of its bound.`;
    return;
  }
  const t = c.t[quench], cause = c.cause[n - 1];
  const [name, text] = cause === 1 && result.trigger.edge >= 1 ? AT_EDGE : CAUSES[cause];
  const lost = c.t.findIndex((_, i) => i >= quench && c.phase[i] > THERMAL_QUENCH);
  $("verdict").textContent = `Disruption after ${t.toFixed(3)} s, caused by ${name}.`;
  $("why").textContent = `${text} ${lost > 0 ? `The heat was lost in ${format(1000 * (c.t[lost] - t))} ms, ` : "Then "}the current of ${format(c.Ip[Math.max(0, quench - 1)])} MA in ${format(1000 * (end - t))} ms.`;
}

// ---------------------------------------------------------------- limits

const profile = (i, k) => result.profiles.subarray((i * NPROF + k) * NX, (i * NPROF + k + 1) * NX);

// Half widths of the islands over the distance to the edge and to each other.
function islandShares(w21, w32, x21, x32, ae) {
  return {edge: w21 > 0 ? w21 / (2 * ae * (1 - x21)) : 0, overlap: w21 > 0 && w32 > 0 ? (w21 + w32) / (2 * ae * Math.abs(x21 - x32)) : 0};
}

function limitRows(i, end = false) {
  const {c, ae} = result;
  const front = 0.8 * (NX - 1), j = Math.floor(front), T = profile(i, 0);
  const T8 = T[j] + (front - j) * (T[j + 1] - T[j]);
  const {edge, overlap} = end ? result.trigger : islandShares(c.w21[i] / 100, c.w32[i] / 100, c.x21[i], c.x32[i], ae);
  const islands = Math.max(edge, overlap);
  return [
    {cause: 3, acts: true, name: "Pressure gradient in the core", share: c.ballooning[i], value: `${format(c.ballooning[i])} of the ballooning limit`,
      note: "Ends the discharge at 1, where the shear is 0.4 or more and r is below 0.7."},
    {cause: 4, acts: true, name: "Cold radiating edge", share: 0.3 / T8, value: `${format(T8)} keV at r = 0.8, limit 0.3 keV`,
      note: "Ends the discharge when this place has become cold."},
    {cause: 1, acts: true, name: "Magnetic islands", share: islands, value: `${format(100 * Math.min(1, islands))} % of the way to ${edge > overlap ? "the edge" : "overlap"}`,
      note: "Ends the discharge when two chains touch or one reaches the edge."},
    {cause: 2, acts: true, name: "Safety factor at the edge", share: 2 / c.q95[i], value: `q = ${format(c.q95[i])}, limit about 2`,
      note: "Acts through the energy of the kink mode with m = 2, which turns negative near q = 2."},
    {acts: false, name: "Greenwald density", share: c.fGW[i], value: `${format(c.fGW[i])} of the limit`, note: "Measured rule for many tokamaks. The model does not use it."},
    {acts: false, name: "Troyon pressure", share: c.betaN[i] / 2.8, value: `normalised beta ${format(c.betaN[i])}, limit 2.8`, note: "Calculated rule for many tokamaks. The model does not use it."},
  ];
}

function showLimits(i) {
  const {c, quench, n} = result, at = quench >= 0 && i >= quench ? Math.max(0, quench - 1) : i;
  $("limits-when").textContent = at === i ? `At ${c.t[i].toFixed(3)} s.` : "At the last step before the disruption.";
  const cause = quench >= 0 && at === quench - 1 ? c.cause[n - 1] : 0;
  $("limits").replaceChildren(...limitRows(at, cause === 1).map((r) => {
    const hit = r.cause === cause && cause > 0;
    const bar = html("span", {class: "bar", "aria-hidden": "true"}, html("span", {style: `width:${Math.min(100, 80 * r.share)}%`}));
    return html("li", {class: `${r.acts ? "acts" : "shown"}${hit ? " hit" : ""}`},
      html("span", {class: "what"}, html("b", {}, r.name), html("span", {class: "role"}, hit ? "ended the discharge" : r.acts ? "can end it" : "for comparison")),
      bar, html("span", {class: "amount"}, r.value), html("small", {}, r.note));
  }));
}

// --------------------------------------------------------- cross-section

function mix(t) { // temperature as a share of the start, one hue, pale to dark
  return `color-mix(in oklab, var(--hot) ${(100 * Math.min(1, Math.max(0, t))).toFixed(0)}%, var(--cold))`;
}
function showSection(i) {
  const {c, ae, values: v} = result, root = $("section");
  const W = 320, H = 340, outer = v.wall * v.a, scale = Math.min((W - 20) / (2 * outer), (H - 20) / (2 * outer * v.kappa));
  const z = c.Z[i];
  const point = (x, th, dz) => [W / 2 + scale * x * v.a * Math.cos(th + v.delta * x * Math.sin(th)), H / 2 - scale * (x * v.a * v.kappa * Math.sin(th) + dz)];
  const surface = (x, dz = z, bend = () => 0) => {
    let d = "";
    for (let k = 0; k <= 180; k++) {
      const th = 2 * Math.PI * k / 180, [X, Y] = point(x + bend(th), th, dz);
      d += `${k ? "L" : "M"}${X.toFixed(1)} ${Y.toFixed(1)}`;
    }
    return `${d}Z`;
  };
  root.setAttribute("viewBox", `0 0 ${W} ${H}`);
  const clip = svg("clipPath", {id: "inside"});
  clip.append(svg("path", {d: surface(v.wall, 0)}));
  const plasma = svg("g", {"clip-path": "url(#inside)"});
  const T = profile(i, 0), T0 = profile(0, 0)[0], rest = c.minor[i] / v.a;
  for (let k = NX - 1; k >= 0; k -= 4) if (k / (NX - 1) <= rest + 1e-9)
    plasma.append(svg("path", {d: surface(k / (NX - 1)), style: `fill:${mix(T[Math.max(0, k - 2)] / T0)}`}));
  plasma.append(svg("path", {class: "edge", d: surface(rest)}));
  for (const [x, w, m] of [[c.x21[i], c.w21[i], 2], [c.x32[i], c.w32[i], 3]]) if (w > 0) {
    const half = w / 200 / ae, bend = (s) => (th) => s * half * Math.abs(Math.cos(m * th / 2));
    plasma.append(svg("path", {class: "island", "fill-rule": "evenodd", d: surface(x, z, bend(1)) + surface(x, z, bend(-1))}));
  }
  root.replaceChildren(clip, svg("path", {class: "wall", d: surface(v.wall, 0)}), plasma);
  $("hottest").textContent = `${format(T0)} keV`;
  const islands = [[c.w21[i], "2/1"], [c.w32[i], "3/2"]].filter(([w]) => w > 0).map(([w, name]) => `${name} ${format(w)} cm`);
  $("section-text").textContent = `Temperature on the axis ${format(c.T0[i])} keV. ` +
    (islands.length ? `Outlined: magnetic islands, width ${islands.join(" and ")}. ` : "No islands are followed. ") +
    `${Math.abs(z) > 1e-4 ? `The plasma has moved by ${format(100 * z)} cm. ` : ""}The outer line is the wall. The shape is drawn for orientation, the model is a cylinder.`;
}

// ------------------------------------------------------------- time plots

function draw() {
  if (!result) return;
  const {c, n, quench, limits} = result;
  const zoom = quench >= 0 && document.querySelector("#window [value=quench]").checked;
  const t = zoom ? c.t.map((v) => 1000 * (v - c.t[quench])) : c.t;
  const length = t[n - 1];
  const common = {x: t, xLabel: zoom ? "Time after the thermal quench begins [ms]" : "Time [s]", xRange: zoom ? [-0.05 * length, length] : [0, length], onPick: select};
  const defs = [
    {title: "Plasma current", unit: "MA", series: [{y: c.Ip, color: "--c1"}]},
    {title: "Temperature on the axis", unit: "keV", series: [{y: c.T0, color: "--c1"}]},
    {title: "Density over the Greenwald density", unit: "", series: [{y: c.fGW, color: "--c1"}], limits: [{name: "Greenwald", value: 1, always: true}]},
    {title: "Normalised beta", unit: "", series: [{y: c.betaN, color: "--c1"}], limits: [{name: "Troyon", value: 2.8, always: true}]},
    {title: "Safety factor", unit: "", series: [{name: "edge", y: c.q95, color: "--c1"}, {name: "axis", y: c.q0, color: "--c2"}], limits: [{name: "kink", value: 2, always: true}]},
    {title: "Power", unit: "MW", log: true, series: [{name: "heating", y: c.Paux, color: "--c1"}, {name: "radiated", y: c.Prad, color: "--c2"}, {name: "Ohmic", y: c.Pohm, color: "--c3"}]},
    {title: "Width of the islands", unit: "cm", series: [{name: "2/1", y: c.w21, color: "--c1"}, {name: "3/2", y: c.w32, color: "--c2"}]},
    {title: "Pressure gradient over the ballooning limit", unit: "", series: [{y: c.ballooning.map((b, i) => (quench >= 0 && i >= quench ? NaN : b)), color: "--c1"}], limits: [{name: "ballooning", value: 1, always: true}]},
  ];
  if (zoom) defs.splice(6); // neither islands nor the ballooning limit are followed through a quench
  // Ratios to the vanishing current of a disruption have no meaning and would squeeze the rest.
  const gone = c.Ip.map((I) => I < 0.5 * c.Ip[0]);
  for (const d of [defs[2], defs[3], defs[4]]) for (const s of d.series) s.y = s.y.map((v, i) => (gone[i] ? NaN : v));
  const r = Float64Array.from({length: NX}, (_, k) => k / (NX - 1));
  const shapes = [["Temperature", "keV"], ["Density", "10²⁰ m⁻³"], ["Safety factor q", ""], ["Current density", "MA/m²"], ["Pressure gradient over the ballooning limit, shown up to 2", ""]];
  plots = [];
  const width = (box) => {
    const style = getComputedStyle($(box)), columns = style.gridTemplateColumns.split(" ").length;
    return Math.floor(($(box).clientWidth - (columns - 1) * parseFloat(style.columnGap || 0)) / columns);
  };
  const wt = width("traces");
  $("traces").replaceChildren(...defs.map((d) => {
    const p = linePlot({...common, ...d}, wt);
    plots.push((i) => p.cursor(i));
    return p.element;
  }));
  const wp = width("profiles");
  const slots = shapes.map(() => html("div"));
  $("profiles").replaceChildren(...slots);
  let at = -1, place = Math.round(0.5 * (NX - 1)), current = [];
  const place_ = (k) => { place = k; for (const p of current) p.cursor(place); };
  plots.push((i) => {
    if (i === at) return;
    at = i;
    current = shapes.map(([title, unit], k) => linePlot({title, unit, x: r, xRange: [0, 1], xLabel: "Minor radius r", max: k === 4 ? 2 : Infinity, series: [{y: profile(i, k), color: "--c1"}],
      before: profile(0, k), limits: k === 4 ? [{name: "ballooning", value: 1, always: true}] : [], onPick: place_}, wp));
    current.forEach((p, k) => slots[k].replaceChildren(p.element));
    place_(place);
  });
  select(shown);
}

function select(i) {
  shown = Math.min(Math.max(0, i), result.n - 1);
  const {c} = result, text = `${c.t[shown].toFixed(4)} s, ${PHASES[c.phase[shown]]}`;
  $("time").value = shown;
  $("time").setAttribute("aria-valuetext", text);
  $("now").textContent = text;
  for (const p of plots) p(shown);
  showLimits(shown);
  showSection(shown);
}

$("time").addEventListener("input", () => { stop(); select(Number($("time").value)); });
for (const r of document.querySelectorAll("#window input")) r.addEventListener("change", draw);
function stop() {
  clearInterval(playing);
  playing = 0;
  $("play").textContent = "Play";
}
$("play").addEventListener("click", () => {
  if (playing) return stop();
  if (!result) return;
  if (shown >= result.n - 1) shown = 0;
  $("play").textContent = "Pause";
  const step = Math.max(1, Math.round(result.n / 200));
  playing = setInterval(() => {
    if (shown >= result.n - 1) return stop();
    select(shown + step);
  }, 50);
});
let drawnWidth = 0;
new ResizeObserver(() => {
  const w = $("traces").clientWidth;
  if (w !== drawnWidth) { drawnWidth = w; draw(); }
}).observe($("traces"));

// ---------------------------------------------------------------- numbers

const COLUMNS = [["t", "Time [s]"], ["Ip", "Current [MA]"], ["n", "Density [10²⁰ m⁻³]"], ["fGW", "over Greenwald"], ["T0", "Axis temperature [keV]"], ["W", "Energy [MJ]"],
  ["betaN", "Normalised beta"], ["q0", "q axis"], ["q95", "q edge"], ["Paux", "Heating [MW]"], ["Prad", "Radiated [MW]"], ["Pohm", "Ohmic [MW]"], ["V", "Loop voltage [V]"],
  ["w21", "2/1 island [cm]"], ["w32", "3/2 island [cm]"], ["ballooning", "over ballooning limit"], ["Z", "Vertical shift [m]"]];

function tables() {
  const {c, n, limits: {out}} = result;
  const rows = [["Safety factor, edge", out[1]], ["Safety factor, axis", out[0]], ["Internal inductance", out[2]], ["Beta, toroidal [%]", out[3]], ["Normalised beta", out[4]],
    ["Greenwald density [10²⁰ m⁻³]", out[6]], ["Stored energy [MJ]", out[8]], ["Energy confinement time [s]", out[9]], ["Ohmic heating [MW]", out[11]],
    ["Further heating that holds the temperature [MW]", out[12]], ["Radiated power [MW]", out[13]], ["Loop voltage [V]", out[14]], ["Alfvén time [s]", out[15]],
    ["Resistive time at the axis [s]", out[38]], ["Tearing index r Δ′ of the 2/1 surface", out[28] > 0 ? out[29] : NaN], ["Tearing index r Δ′ of the 3/2 surface", out[30] > 0 ? out[31] : NaN]];
  $("start").replaceChildren(...rows.map(([name, v]) => html("tr", {}, html("th", {scope: "row"}, name), html("td", {}, format(v)))));
  const count = Math.min(40, n), body = html("tbody");
  for (let k = 0; k < count; k++) {
    const i = Math.round(k * (n - 1) / Math.max(1, count - 1));
    body.append(html("tr", {}, ...COLUMNS.map(([key]) => html("td", {}, key === "t" ? c.t[i].toFixed(5) : format(c[key][i])))));
  }
  $("history").replaceChildren(html("caption", {}, "Every step of a longer history is in the CSV file."), html("thead", {}, html("tr", {}, ...COLUMNS.map(([, name]) => html("th", {scope: "col"}, name)))), body);
}
$("save").addEventListener("click", () => {
  if (!result) return;
  const {c, n} = result, inputs = Object.entries(result.values).map(([k, v]) => `${k}=${v ?? "start"}`).join(" ");
  const lines = [`# ${inputs}`, [...COLUMNS.map(([, name]) => name), "Phase"].join(",")];
  for (let i = 0; i < n; i++) lines.push([...COLUMNS.map(([key]) => c[key][i]), PHASES[c.phase[i]]].join(","));
  const link = html("a", {href: URL.createObjectURL(new Blob([lines.join("\n")], {type: "text/csv"})), download: "discharge.csv"});
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
});

$("input-box").open = matchMedia("(min-width: 60rem)").matches;
fromAddress();
changed(0);
