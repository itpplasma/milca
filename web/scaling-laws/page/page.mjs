import {format, html, svg} from "./plot.mjs";
import {INPUTS, NUMBERS, PRESETS} from "./inputs.mjs";
import {VERDICTS} from "./model.mjs";

const NAMES = {AUG: "ASDEX Upgrade", CMOD: "Alcator C-Mod", D3D: "DIII-D", JFT2M: "JFT-2M", JT60U: "JT-60U", PBXM: "PBX-M", TDEV: "TdeV"};
const LIMITS = [[0.05, 30], [0.1, 20], [0.01, 50], [0.01, 300], [0.1, 15], [0.7, 2], [1, 3], [0.1, 0.9], [1, 3]];
const FALSE_ALARM = 0.05, EDGE = 1e8, ONE_SIGMA = 1, TWO_SIGMA = 1.95996;
const $ = (id) => document.getElementById(id);
const small = (s) => s[0].toLowerCase() + s.slice(1);
const signed = (v) => (v < 0 ? "−" : "") + Math.abs(v).toFixed(2);
const plain = (v) => String(Number(v.toPrecision(3)));
const list = (items) => items.length < 2 ? items.join("") : `${items.slice(0, -1).join(", ")} and ${items.at(-1)}`;

let devices = [], rows = [], input = 4, kind = 0, trend = null, held = null, own = null, shown = null;
const hidden = new Map(), means = [];
const address = new URLSearchParams(location.hash.slice(1));
const values = [...PRESETS[0].values];

const worker = new Worker(new URL("worker.mjs", import.meta.url), {type: "module"});
worker.onerror = () => trouble("The model could not be loaded. Reload the page.");
worker.onmessage = ({data}) => {
  if (data.error) return trouble("The law has no fit for these values. Choose one of the plasmas and change one value at a time.");
  if (data.what === "data") return begin(data);
  if (data.what === "trend" && data.input === input) { trend = data; drawCloud(); describeTrend(); }
  if (data.what === "held") { held = data.held; if (trend) describeTrend(); }
  if (data.what === "hide") { hidden.set(data.device, data.fit); drawHidden(); }
  if (data.what === "own") { own = data; describeOwn(); }
};
function trouble(text) {
  $("problem").hidden = !text;
  $("problem").textContent = text;
}
function begin(data) {
  // One flat list, twelve numbers per measurement: tokamak, discharge, nine inputs and the time
  rows = Array.from({length: data.rows.length / 12}, (_, k) => data.rows.slice(12 * k, 12 * k + 12));
  devices = data.devices.map((d) => NAMES[d] ?? d);
  devices.forEach((_, g) => {
    const mine = rows.filter((r) => r[0] === g + 1);
    means.push(Array.from({length: 10}, (_, j) => mine.reduce((s, r) => s + Math.log(r[2 + j]), 0) / mine.length));
  });
  choose(input);
  worker.postMessage({what: "held"});
  ask();
  for (let g = 1; g <= devices.length; g++) worker.postMessage({what: "hide", device: g});
}
function remember() {
  const q = new URLSearchParams({over: INPUTS[input - 1].id});
  INPUTS.forEach((p, k) => q.set(p.id, values[k]));
  history.replaceState(null, "", `#${q}`);
}

// ---------------------------------------------------------------- two trends

INPUTS.forEach((p, k) => {
  const radio = html("input", {type: "radio", name: "over", value: p.id});
  radio.addEventListener("change", () => { choose(k + 1); remember(); });
  $("choice").append(html("label", {}, radio, ` ${p.trend}`));
  if (address.get("over") === p.id) input = k + 1;
  const given = Number(address.get(p.id));
  if (given >= LIMITS[k][0] && given <= LIMITS[k][1]) values[k] = given;
});
function choose(k) {
  input = k;
  document.querySelector(`#choice [value=${INPUTS[k - 1].id}]`).checked = true;
  worker.postMessage({what: "trend", input});
}
const box = {left: 52, right: 12, top: 10, bottom: 40};
let scale = null, lines = [];
function decades(lo, hi) {
  const ticks = [], few = hi - lo > Math.log(8);
  for (let e = Math.floor(lo / Math.LN10); e <= hi / Math.LN10; e++)
    for (const m of few ? [1] : [1, 1.5, 2, 3, 4, 5, 6, 8]) ticks.push(Number(`${m}e${e}`));
  return ticks.filter((t) => Math.log(t) >= lo && Math.log(t) <= hi);
}
function drawCloud() {
  const width = Math.max(280, Math.round($("cloud").clientWidth)), height = Math.round(Math.min(480, Math.max(300, 0.62 * width)));
  const x = rows.map((r) => Math.log(r[1 + input])), y = rows.map((r) => Math.log(r[11]));
  const range = (v) => { const lo = Math.min(...v), hi = Math.max(...v), m = 0.04 * (hi - lo); return [lo - m, hi + m]; };
  const [x0, x1] = range(x), [y0, y1] = range(y);
  const px = (v) => box.left + (v - x0) / (x1 - x0) * (width - box.left - box.right);
  const py = (v) => height - box.bottom - (v - y0) / (y1 - y0) * (height - box.top - box.bottom);
  scale = {px, py};
  const canvas = document.querySelector("#cloud canvas"), sharp = devicePixelRatio || 1, ink = canvas.getContext("2d");
  canvas.width = width * sharp;
  canvas.height = height * sharp;
  canvas.style.aspectRatio = `${width} / ${height}`;
  ink.scale(sharp, sharp);
  ink.fillStyle = getComputedStyle(document.documentElement).getPropertyValue("--grey");
  ink.globalAlpha = 0.35;
  x.forEach((v, i) => { ink.beginPath(); ink.arc(px(v), py(y[i]), 1.8, 0, 7); ink.fill(); });

  const root = document.querySelector("#cloud svg");
  root.replaceChildren();
  root.setAttribute("viewBox", `0 0 ${width} ${height}`);
  for (const t of decades(y0, y1)) root.append(svg("line", {class: "grid", x1: box.left, x2: width - box.right, y1: py(Math.log(t)), y2: py(Math.log(t))}),
    svg("text", {x: box.left - 6, y: py(Math.log(t)) + 4, "text-anchor": "end"}, format(t * 1000)));
  let last = -Infinity;
  for (const t of decades(x0, x1)) {
    const at = px(Math.log(t));
    if (at - last < 34) continue;
    last = at;
    root.append(svg("line", {class: "axis", x1: at, x2: at, y1: height - box.bottom, y2: height - box.bottom + 5}),
      svg("text", {x: at, y: height - box.bottom + 18, "text-anchor": "middle"}, format(t)));
  }
  const p = INPUTS[input - 1];
  root.append(svg("line", {class: "axis", x1: box.left, x2: width - box.right, y1: height - box.bottom, y2: height - box.bottom}),
    svg("text", {x: (box.left + width) / 2, y: height - 5, "text-anchor": "middle"}, `${p.name}${p.unit && ` [${p.unit}]`}`),
    svg("text", {x: 12, y: (height - box.bottom) / 2, "text-anchor": "middle", transform: `rotate(-90 12 ${(height - box.bottom) / 2})`}, "Confinement time [ms]"));

  // Lines through the centre of their points: of the means, and of each tokamak over its own range.
  const j = input - 1, slope = trend.alone[2], middle = (k) => means.reduce((s, m) => s + m[k], 0) / means.length;
  const cut = (at, high, s, lo, hi) => {
    const inside = (v) => Math.min(y1, Math.max(y0, v));
    if (s) [lo, hi] = [lo, hi].map((v) => at + (inside(high + s * (v - at)) - high) / s);
    return {x1: px(lo), x2: px(hi), y1: py(high + s * (lo - at)), y2: py(high + s * (hi - at))};
  };
  const spread = means.map((m) => m[j]);
  const across = cut(middle(j), middle(9), slope, Math.min(...spread), Math.max(...spread));
  root.append(svg("line", {...across, class: "halo"}), svg("line", {...across, class: "between"}));
  lines = devices.map((name, g) => {
    const group = svg("g"), at = means[g], s = trend.slopes[g], error = trend.slopes[devices.length + g];
    const mine = x.filter((_, i) => rows[i][0] === g + 1);
    if (error >= 0) {
      const ends = cut(at[j], at[9], s, Math.min(...mine), Math.max(...mine));
      group.append(svg("line", {...ends, class: "halo"}), svg("line", {...ends, class: "inside"}));
    } else group.append(svg("circle", {class: "mean", cx: px(at[j]), cy: py(at[9]), r: 5}));
    root.append(group);
    return {name, group, error, slope: s, points: trend.slopes[2 * devices.length + g], x: px(at[j]), y: py(at[9])};
  });
  for (const name of ["JET", "START"]) label(lines.find((l) => l.name === name), root, width);
  shown = null;
}
function label(line, root, width) {
  const end = line.x > width - 90;
  const text = svg("text", {class: "name", x: line.x + (end ? -8 : 8), y: line.y - 10, "text-anchor": end ? "end" : "start"}, line.name);
  root.append(text);
  return text;
}
document.querySelector("#cloud svg").addEventListener("pointermove", (event) => {
  if (!scale) return;
  const root = event.currentTarget, b = root.getBoundingClientRect(), width = root.viewBox.baseVal.width, f = width / b.width;
  const x = (event.clientX - b.left) * f, y = (event.clientY - b.top) * f;
  const away = (l) => {
    const e = l.group.querySelector(".inside");
    if (!e) return Math.hypot(x - l.x, y - l.y);
    const [x1, y1, x2, y2] = ["x1", "y1", "x2", "y2"].map((k) => Number(e.getAttribute(k))), d = (x2 - x1) ** 2 + (y2 - y1) ** 2;
    const t = d ? Math.min(1, Math.max(0, ((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / d)) : 0;
    return Math.hypot(x - x1 - t * (x2 - x1), y - y1 - t * (y2 - y1));
  };
  const line = lines.reduce((a, l) => (away(l) < away(a) ? l : a));
  if (shown?.line === line) return;
  shown?.text.remove();
  lines.forEach((l) => l.group.classList.toggle("rest", l !== line));
  root.append(line.group);
  const named = ["JET", "START"].includes(line.name);
  shown = {line, text: named ? svg("text") : label(line, root, width)};
  $("readout").textContent = `${line.name}, ${line.points} discharges: ${line.error >= 0
    ? `exponent ${signed(line.slope)} ± ${line.error.toFixed(2)}` : "too few to give an exponent"}`;
});
document.querySelector("#cloud svg").addEventListener("pointerleave", () => {
  shown?.text.remove();
  shown = null;
  lines.forEach((l) => l.group.classList.remove("rest"));
});
const way = (s) => (s > 0 ? "rises" : "falls");
function describeTrend() {
  const t = trend.alone, name = INPUTS[input - 1].trend, verdict = VERDICTS[t[9]], apart = trend.alone.at(-1) === 1;
  const first = `From tokamak to tokamak the confinement time ${way(t[2])} with ${name}`;
  let text = {
    sign: `${first}. Inside a tokamak it ${way(t[4])}.`,
    size: `${first}, inside a tokamak it ${way(t[4])} as well, but by another exponent.`,
    agree: `${first}, and inside a tokamak with the same exponent within the errors.`,
    open: `These data cannot tell whether ${name} acts the same from tokamak to tokamak and inside one.`,
  }[verdict];
  if (apart) text += " The tokamaks disagree with each other.";
  $("trend").textContent = text;
  const line = (title, v) => html("tr", {}, html("th", {scope: "row"}, title), ...[2, 4, 0].map((k) => html("td", {}, `${signed(v[k])} ± ${v[k + 1].toFixed(2)}`)));
  const body = html("tbody", {}, line(`${name[0].toUpperCase()}${name.slice(1)} alone`, t));
  const one = held?.slice(10 * (input - 1), 10 * input);
  if (one) body.append(line("other eight inputs held", one));
  $("slopes").replaceChildren(html("caption", {}, `Exponent of ${name}, with its standard error`),
    html("thead", {}, html("tr", {}, html("td"), ...["between tokamaks", "inside a tokamak", "all points"].map((h) => html("th", {scope: "col"}, h)))), body);
  $("held").textContent = one ? {
    sign: "Even with the other inputs held fixed the two exponents have opposite signs. This exponent says nothing about a new tokamak.",
    size: "Even with the other inputs held fixed the two exponents differ. This exponent says little about a new tokamak.",
    agree: `With the other eight inputs held fixed both exponents agree within their errors.${verdict === "sign" ? " The contradiction came from the size of the tokamaks: larger ones have more of everything." : ""}`,
    open: `With the other eight inputs held fixed the two do not contradict each other, but only a difference above ${format(one[7])} would be seen. Sixteen tokamaks are few for nine exponents.`,
  }[VERDICTS[one[9]]] : "";
  $("inside").replaceChildren(html("tbody", {}, ...lines.map((l) => html("tr", {}, html("th", {scope: "row"}, l.name),
    html("td", {}, l.error >= 0 ? `${signed(l.slope)} ± ${l.error.toFixed(2)}` : "unknown"), html("td", {}, `${l.points} discharges`)))));
}

// ---------------------------------------------------------------- one tokamak hidden

const mark = (x, y, out) => (out ? svg("path", {class: "out", d: `M${x} ${y - 8}l8 8l-8 8l-8 -8z`}) : svg("circle", {class: "in", cx: x, cy: y, r: 6.5}));
function drawHidden() {
  const width = Math.max(280, Math.round($("hidden").clientWidth)), left = width < 500 ? 104 : 150, right = 14, step = 24, top = 6;
  const height = top + step * devices.length + 24, span = Math.log(2.5);
  const px = (v) => left + (Math.min(span, Math.max(-span, v)) + span) / (2 * span) * (width - left - right);
  const root = svg("svg", {viewBox: `0 0 ${width} ${height}`, role: "img", "aria-labelledby": "score"}), bottom = top + step * devices.length;
  for (const t of [0.5, 0.7, 1, 1.4, 2]) root.append(svg("line", {class: t === 1 ? "one" : "grid", x1: px(Math.log(t)), x2: px(Math.log(t)), y1: top, y2: bottom}),
    svg("text", {x: px(Math.log(t)), y: bottom + 16, "text-anchor": "middle"}, t));
  // By the major radius, the largest tokamak on top
  const order = devices.map((_, g) => g).sort((a, b) => means[b][4] - means[a][4]);
  let one = 0, two = 0, outside = [];
  order.forEach((g, k) => {
    const y = top + step * (k + 0.5), fit = hidden.get(g + 1);
    root.append(svg("text", {class: "row-name", x: left - 10, y: y + 4, "text-anchor": "end"}, devices[g]));
    if (!fit) return;
    const [measured, predicted, sigma] = fit, d = measured - predicted, out = Math.abs(d) > TWO_SIGMA * sigma;
    if (Math.abs(d) < ONE_SIGMA * sigma) one++;
    if (out) outside.push(devices[g]); else two++;
    const row = svg("g");
    row.append(svg("title", {}, `${devices[g]}: measured ${plain(1000 * Math.exp(measured))} ms, predicted ${plain(1000 * Math.exp(predicted))} ms (68 %: ${plain(1000 * Math.exp(predicted - sigma))} to ${plain(1000 * Math.exp(predicted + sigma))})`),
      svg("rect", {class: "hit", x: 0, y: y - step / 2, width, height: step}),
      svg("line", {class: "thin", x1: px(-TWO_SIGMA * sigma), x2: px(TWO_SIGMA * sigma), y1: y, y2: y}),
      svg("rect", {class: "thick", x: px(-sigma), y: y - 6, width: px(sigma) - px(-sigma), height: 12, rx: 3}),
      svg("line", {class: "one", x1: px(0), x2: px(0), y1: y - 6, y2: y + 6}), mark(px(d), y, out));
    root.append(row);
  });
  $("hidden").replaceChildren(root);
  const n = devices.length, p = 0.6827, s = Math.sqrt(n * p * (1 - p));
  $("score").textContent = hidden.size < n ? `Fitting without ${devices[hidden.size]}`
    : `${one} of ${n} tokamaks lie inside the 68 % interval, where ${Math.round(n * p - s)} to ${Math.round(n * p + s)} are expected. ${two} of ${n} lie inside 95 %.${outside.length ? ` The law fails for ${list(outside)}.` : ""}`;
}

// ---------------------------------------------------------------- own plasma

const fields = INPUTS.map((p, k) => {
  const id = `in-${p.id}`, [min, max] = LIMITS[k];
  const number = html("input", {type: "number", id, step: "any", min, max, "aria-describedby": `${id}-hint`});
  const range = html("input", {type: "range", min: 0, max: 1, step: 0.001, "aria-label": p.name, tabindex: "-1"});
  const show = (slider = true) => { if (slider) range.value = Math.log(values[k] / min) / Math.log(max / min); };
  number.addEventListener("input", () => { values[k] = number.value === "" ? NaN : Number(number.value); show(); edited(); });
  range.addEventListener("input", () => { number.value = values[k] = Number(plain(min * (max / min) ** Number(range.value))); edited(); });
  $("fields").append(html("div", {class: "field"}, html("label", {for: id}, p.name),
    html("span", {class: "value"}, number, html("span", {class: "unit"}, p.unit)), range, html("small", {id: `${id}-hint`}, `${format(min)} to ${format(max)}`)));
  return {show() { number.value = values[k]; show(); }};
});
const buttons = PRESETS.map((p) => {
  const b = html("button", {type: "button"}, p.name);
  b.addEventListener("click", () => { values.splice(0, 9, ...p.values); fields.forEach((f) => f.show()); edited(0); });
  $("presets").append(b);
  return b;
});
$("inputs").addEventListener("submit", (e) => e.preventDefault());
for (const r of document.querySelectorAll("#kind input")) r.addEventListener("change", () => { kind = Number(r.value); if (own) describeOwn(); });
let timer = 0;
function edited(delay = 80) {
  clearTimeout(timer);
  timer = setTimeout(ask, delay);
}
function ask() {
  PRESETS.forEach((p, k) => buttons[k].setAttribute("aria-pressed", String(p.values.every((v, j) => v === values[j]))));
  const wrong = INPUTS.findIndex((_, k) => !(values[k] >= LIMITS[k][0] && values[k] <= LIMITS[k][1]));
  $("results").classList.toggle("old", wrong >= 0);
  trouble(wrong < 0 ? "" : `${INPUTS[wrong].name}: enter a number from ${format(LIMITS[wrong][0])} to ${format(LIMITS[wrong][1])}${INPUTS[wrong].unit && ` ${INPUTS[wrong].unit}`}.`);
  if (wrong >= 0) return;
  remember();
  worker.postMessage({what: "own", point: values.map(Math.log)});
}
const time = (v) => (v >= 1 ? `${plain(v)} s` : `${plain(1000 * v)} ms`);

/** The warnings of the program scaling_law, by the same rules. */
function warnings(d, names) {
  const n = names.length, [, tail, , nearTail, nearest] = d.slice(90, 96), G = devices.length, found = [];
  const one = Array.from({length: n}, (_, k) => d.slice(10 * k, 10 * k + 10));
  const far = one.map((v) => v[2] < FALSE_ALARM / n);
  if (tail < FALSE_ALARM) found.push("All together lie farther from the tokamaks than one tokamak of twenty does.");
  one.forEach((v, k) => {
    const name = names[k].name, beyond = v[6] > EDGE ? `, ${Number(Math.exp(v[0] - v[5]).toPrecision(2))} times the largest measured` : v[5] < -EDGE ? `, ${Number(Math.exp(v[6] - v[0]).toPrecision(2))} times below the smallest measured` : "";
    if (far[k]) found.push(`${name} is ${Math.abs(v[1]).toFixed(1)} standard deviations ${v[1] > 0 ? "above" : "below"} the mean tokamak${beyond}.`);
    if (v[4] < FALSE_ALARM / n) found.push(`${name} is ${v[3] > 0 ? "higher" : "lower"} than tokamaks with the same other values have it.`);
  });
  if (nearTail < 1.5 / (G + 1)) {
    const most = one.reduce((b, v, k) => (Math.abs(v[7]) > Math.abs(one[b][7]) ? k : b), 0);
    found.push(`No tokamak is near. The nearest measurement is from ${devices[nearest - 1]} and differs most in ${small(names[most].name)}.`);
  }
  return {found, far, one};
}
function describeOwn() {
  const [t, sigma, middle] = own.predicted, e = Math.exp;
  $("verdict").textContent = `The law gives ${time(e(t))}, with 68 % probability between ${time(e(t - sigma))} and ${time(e(t + sigma))}.`;
  $("why").textContent = `That is a factor of ${e(sigma).toFixed(2)} up or down. For a tokamak in the middle of the data it is ${e(middle).toFixed(2)}.`;
  const names = kind ? NUMBERS : INPUTS, {found, far, one} = warnings(own.distance[kind], names);
  $("warnings").replaceChildren(...(found.length ? found : ["No warning: the plasma lies among the tokamaks. The law has failed for one such tokamak as well."])
    .map((text) => html("li", found.length ? {} : {class: "fine"}, text)));
  $("kind-note").textContent = kind ? "Plasmas with equal dimensionless numbers behave alike at any size. The confinement time of the law is used for them, and the size itself is left out."
    : "All on one scale: 0 is the mean of the tokamaks, 1 their standard deviation, both of the logarithm.";
  drawStrips(names, one, far);
}
function drawStrips(names, one, far) {
  const width = Math.max(280, Math.round($("strips").clientWidth)), phone = width < 560, left = phone ? 10 : 285, right = 14, top = 4;
  const step = phone ? 50 : 32, bottom = top + step * names.length, G = devices.length, all = own.distance[kind].slice(96);
  const scaled = one.map((v, k) => {
    const m = all.slice(k * G, (k + 1) * G), mean = m.reduce((s, x) => s + x, 0) / G, sd = Math.sqrt(m.reduce((s, x) => s + (x - mean) ** 2, 0) / (G - 1));
    return {at: (v[0] - mean) / sd, lo: (v[8] - mean) / sd, hi: (v[9] - mean) / sd, ticks: m.map((x) => (x - mean) / sd)};
  });
  const most = Math.max(4, ...scaled.flatMap((s) => [s.at, -s.lo, s.hi, -s.at].map((v) => 1.06 * v)));
  const px = (v) => left + 10 + (v + most) / (2 * most) * (width - left - right - 20);
  const root = svg("svg", {viewBox: `0 0 ${width} ${bottom + 38}`, role: "img", "aria-label": `Distance of each of ${names.length} numbers from the tokamaks in standard deviations. The warnings above name the far ones.`});
  const every = most > 7 ? 4 : 2;
  for (let t = -Math.floor(most / every) * every; t <= most; t += every) root.append(svg("line", {class: t ? "grid" : "one", x1: px(t), x2: px(t), y1: top, y2: bottom}),
    svg("text", {x: px(t), y: bottom + 15, "text-anchor": "middle"}, format(t)));
  root.append(svg("text", {x: px(0), y: bottom + 32, "text-anchor": "middle"}, phone ? "Standard deviations between tokamaks" : "Distance from the mean tokamak in standard deviations between tokamaks"));
  scaled.forEach((s, k) => {
    const y = top + step * (k + (phone ? 0.72 : 0.5)), unit = names[k].unit ? ` ${names[k].unit}` : "";
    root.append(svg("text", {class: "row-name", x: phone ? left : left - 10, y: phone ? y - 16 : y + 4, "text-anchor": phone ? "start" : "end"}, `${names[k].name} ${format(Math.exp(one[k][0]))}${unit}`),
      svg("rect", {class: "thick", x: px(s.lo), y: y - 6, width: Math.max(2, px(s.hi) - px(s.lo)), height: 12, rx: 3}));
    s.ticks.forEach((t, g) => {
      const tick = svg("line", {class: "tick", x1: px(t), x2: px(t), y1: y - 6, y2: y + 6});
      tick.append(svg("title", {}, `${devices[g]}: ${format(Math.exp(all[k * G + g]))}${unit}`));
      root.append(tick);
    });
    root.append(mark(px(s.at), y, far[k]));
  });
  $("strips").replaceChildren(root);
}

fields.forEach((f) => f.show());
let wide = innerWidth;
const redraw = () => {
  if (trend) drawCloud();
  if (hidden.size) drawHidden();
  if (own) describeOwn();
};
addEventListener("resize", () => { if (innerWidth !== wide) { wide = innerWidth; redraw(); } });
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", redraw);
