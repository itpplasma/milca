import {format, html, svg} from "./plot.mjs";

const PLANTS = {
  iter: {name: "ITER, a tokamak", heating: [0, 200], law: "IPB98(y,2)"},
  stellaris: {name: "Stellaris, a stellarator", heating: [0, 200], law: "ISS04"},
};
const LIMITS = {
  density: ["Density", "More density makes the edge radiate and the plasma cools from outside."],
  beta: ["Pressure", "Plasma pressure over the pressure of the magnetic field. Above the limit the plasma becomes unstable."],
  separatrix_power: ["Heat for the H-mode", "The good confinement of the H-mode needs a least power through the edge."],
  neutron_wall_load: ["Neutrons on the wall", "Fusion power in neutrons per area of the first wall, at most 4 MW/m²."],
  target_heat_flux: ["Heat on the divertor", "Heat flux on the plates that take the exhaust, at most 10 MW/m²."],
};
// Lower limits need at least the bound, so the bar shows the bound over the value.
const LEAST = new Set(["separatrix_power"]);
const FIELDS = [
  {key: "size", label: "Size", unit: "×", min: 0.5, max: 1.5, step: 0.01, factor: true, hint: "same shape"},
  {key: "field", label: "Magnetic field", unit: "×", min: 0.5, max: 1.7, step: 0.01, factor: true, hint: "same safety factor"},
  {key: "confinement_time", label: "Energy confinement time", unit: "× law", min: 0.5, max: 2, step: 0.01, factor: true},
  {key: "helium_time_ratio", label: "Helium stays", unit: "× conf. time", min: 1, max: 20, step: 0.1},
  {key: "impurity_concentration", label: "Impurity ions per electron", unit: "%", scale: 100, min: 0.1, max: 4, step: 0.05},
];
const GRID = [80, 80], BANDS = [1, 5, 10, 30, Infinity];
const NAMES = ["gain below 1", "1 to 5", "5 to 10", "10 to 30", "above 30", "burns without heating"];
const $ = (id) => document.getElementById(id);
const inText = (s) => s[0].toLowerCase() + s.slice(1);
const plain = (x) => Number(x.toPrecision(3));

let plant = "iter", values = {}, info = null, shown = {}, jobs = 0, timer = 0, axes = null, bestSeen = null;
const infos = {};
const worker = new Worker(new URL("worker.mjs", import.meta.url), {type: "module"});
worker.onerror = () => trouble("The model could not be loaded. Reload the page.");
worker.onmessage = ({data}) => {
  if (data.id !== jobs) return;
  if (data.error) return trouble("The model cannot run these values. Go back to the original plant and change one value at a time.");
  if (data.node) return opened(data);
  Object.assign(shown, data);
  if (data.states) {
    $("results").classList.remove("old");
    if (data.axes) axes = data.axes;
    drawMap();
    describe();
  }
  if (data.best) { bestSeen = data.best; drawMap(); describeBest(); }
  if (data.fusion) chance();
};
function trouble(text) {
  $("problem").hidden = !text;
  $("problem").textContent = text;
}

// ---------------------------------------------------------------- inputs

function field(p, box) {
  const id = `in-${p.key}`;
  const number = html("input", {type: "number", id, step: "any", "aria-describedby": `${id}-hint`});
  const range = html("input", {type: "range", "aria-label": p.label, tabindex: "-1"});
  const hint = html("small", {id: `${id}-hint`});
  box.append(html("div", {class: "field"}, html("label", {for: id}, p.label),
    html("span", {class: "value"}, number, html("span", {class: "unit"}, p.unit)), range, hint));
  const edited = (from) => {
    const before = values[p.key];
    values[p.key] = from.value === "" ? NaN : Number(from.value);
    (from === number ? range : number).value = from.value;
    // The density limit of a tokamak goes with field over size, and the density goes with it.
    const power = {size: -1, field: 1}[p.key];
    if (power && values[p.key] >= p.min && before >= p.min) {
      values.density = plain(values.density * (values[p.key] / before) ** power);
      densityRange();
      density.show();
    }
    changed(p.map !== false);
  };
  number.addEventListener("input", () => edited(number));
  range.addEventListener("input", () => edited(range));
  return {...p, show() {
    const {min, max, step} = this;
    for (const e of [number, range]) { e.min = min; e.max = max; }
    range.step = step;
    number.value = range.value = values[p.key];
    hint.textContent = `${format(min)} to ${format(max)}${p.hint ? `, ${p.hint}` : ""}`;
  }};
}
const density = field({key: "density", label: "Density, line average", unit: "10²⁰ m⁻³", step: 0.01, map: false}, $("point"));
const heating = field({key: "heating", label: "Heating from outside", unit: "MW", step: 0.5, map: false}, $("point"));
const wanted = field({key: "gain", label: "Gain that is wanted", unit: "", min: 1, max: 500, step: 1, map: false}, $("point"));
const fields = FIELDS.map((p) => field(p, $("fields")));
const all = [density, heating, wanted, ...fields];
for (const key in PLANTS) {
  const radio = html("input", {type: "radio", name: "plant", value: key});
  radio.addEventListener("change", () => open(key));
  $("plants").append(html("label", {}, radio, ` ${PLANTS[key].name}`));
}
$("inputs").addEventListener("submit", (e) => e.preventDefault());
$("reset").addEventListener("click", () => { start(); changed(true, 0); });
$("go-best").addEventListener("click", () => {
  if (bestSeen?.found) moveTo(bestSeen.density / 1e20, Math.max(0, bestSeen.needed));
});

function open(key, given) {
  plant = key;
  document.querySelector(`#plants [value=${key}]`).checked = true;
  shown = {given};
  if (infos[key]) return opened(infos[key]);
  $("results").classList.add("old");
  worker.postMessage({id: ++jobs, plant});
}
function opened(data) {
  info = infos[data.plant] = data;
  const given = shown.given;
  start();
  for (const [k, v] of given ?? []) if (k in values) values[k] = Number(v);
  densityRange();
  for (const f of all) f.show();
  changed(true, 0);
}
function start() {
  const {node, options} = info, [lo, hi] = PLANTS[plant].heating;
  values = {density: plain(node.density.value / 1e20), heating: plain(options[5] || node.auxiliary_power.value), gain: options[4]};
  Object.assign(heating, {min: lo, max: hi});
  for (const f of fields) {
    values[f.key] = f.factor ? 1 : plain(node[f.key].value * (f.scale ?? 1));
  }
  densityRange();
  for (const f of all) f.show();
}
function densityRange() {
  const n = info.node.density.value / 1e20 * values.field / values.size;
  Object.assign(density, {min: plain(n * info.options[0]), max: plain(n * info.options[1])});
}
function moveTo(n, p) {
  values.density = plain(n);
  values.heating = plain(p);
  density.show();
  heating.show();
  changed(false, 0);
}

let mapAlso = false;
function changed(map, delay = 60) {
  mapAlso ||= map;
  clearTimeout(timer);
  const wrong = all.find((f) => !(values[f.key] >= f.min && values[f.key] <= f.max));
  trouble(wrong ? `${wrong.label}: enter a number from ${format(wrong.min)} to ${format(wrong.max)}${wrong.unit && ` ${wrong.unit}`}.` : "");
  $("results").classList.toggle("old", Boolean(wrong));
  if (!wrong) timer = setTimeout(compute, delay);
}
const steps = (lo, hi, n) => Float64Array.from({length: n}, (_, k) => lo * (hi / lo) ** (k / (n - 1)));
function compute() {
  const {node, options} = info, n = node.density.value * values.field / values.size;
  const change = {size: values.size, field: values.field};
  for (const f of fields.slice(2)) {
    // An input that shows the rounded original stands for the original itself.
    const original = f.factor ? 1 : node[f.key].value * (f.scale ?? 1);
    change[f.key] = values[f.key] === plain(original) ? 1 : values[f.key] / original;
  }
  worker.postMessage({id: ++jobs, plant, change, density: values.density * 1e20, heating: values.heating,
    axes: mapAlso || !axes ? {density: steps(n * options[0], n * options[1], GRID[0]), temperature: steps(options[2], options[3], GRID[1])} : undefined});
  if (mapAlso) bestSeen = null;
  mapAlso = false;
  shown.fusion = null;
  $("chance").textContent = "Drawing plants within the errors";
  toAddress();
}
function toAddress() {
  history.replaceState(null, "", `#${new URLSearchParams({plant, ...values})}`);
}
function fromAddress() {
  const given = new URLSearchParams(location.hash.slice(1));
  open(given.get("plant") in PLANTS ? given.get("plant") : "iter", [...given]);
}
addEventListener("hashchange", fromAddress);

// ------------------------------------------------------------------- map

const M = {left: 46, right: 10, top: 8, bottom: 40};
let frame = null;

// Grid as a function of the position in cells. Zero of a field means: on the line.
function fieldOf(k) {
  const {grid} = shown, [nn] = GRID, nl = info.limits.length, {values: v, used: u} = grid;
  const at = (i, j) => i + nn * j;
  if (k === "exists") return (i, j) => v[2 * at(i, j) + 1];
  if (k === "needed") return (i, j) => v[2 * at(i, j)];
  if (k === "share") return (i, j) => v[2 * at(i, j)] / v[2 * at(i, j) + 1]; // 1/gain
  return (i, j) => u[nl * at(i, j) + k];
}
const whole = (e, i, j) => e(i, j) >= 0 && e(i + 1, j) >= 0 && e(i, j + 1) >= 0 && e(i + 1, j + 1) >= 0;
function between(f, x, y) {
  const i = Math.min(GRID[0] - 2, Math.floor(x)), j = Math.min(GRID[1] - 2, Math.floor(y)), a = x - i, b = y - j;
  return (1 - b) * ((1 - a) * f(i, j) + a * f(i + 1, j)) + b * ((1 - a) * f(i, j + 1) + a * f(i + 1, j + 1));
}
function at(x, y) { // values of the map at a place
  if (!whole(fieldOf("exists"), Math.min(GRID[0] - 2, Math.floor(x)), Math.min(GRID[1] - 2, Math.floor(y)))) return null;
  return {needed: between(fieldOf("needed"), x, y), fusion: between(fieldOf("exists"), x, y), used: info.limits.map((_, k) => between(fieldOf(k), x, y))};
}

// Line f = level through the cells: pairs of points on the edges of each cell.
function contour(f, level, keep = () => true) {
  const exists = fieldOf("exists"), pieces = [];
  for (let j = 0; j < GRID[1] - 1; j++) for (let i = 0; i < GRID[0] - 1; i++) {
    if (!whole(exists, i, j)) continue;
    const corners = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]], v = corners.map(([a, b]) => f(a, b) - level), cuts = [];
    for (let k = 0; k < 4; k++) {
      const a = v[k], b = v[(k + 1) % 4];
      if (a < 0 === b < 0) continue;
      const s = a / (a - b), [p, q] = [corners[k], corners[(k + 1) % 4]];
      cuts.push([p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])]);
    }
    for (let k = 0; k + 1 < cuts.length; k += 2)
      if (keep((cuts[k][0] + cuts[k + 1][0]) / 2, (cuts[k][1] + cuts[k + 1][1]) / 2)) pieces.push([cuts[k], cuts[k + 1]]);
  }
  return pieces;
}

const pixel = document.createElement("canvas").getContext("2d", {willReadFrequently: true});
function rgb(color) {
  pixel.fillStyle = color;
  pixel.fillRect(0, 0, 1, 1);
  return pixel.getImageData(0, 0, 1, 1).data;
}
function bandColors() {
  const style = getComputedStyle(document.documentElement), v = (name) => style.getPropertyValue(name).trim();
  return {bands: NAMES.map((_, k) => `color-mix(in oklab, ${v("--hot")} ${20 * k}%, ${v("--cold")})`), surface: v("--surface"), line: v("--grey")};
}

function drawMap() {
  if (!shown.grid || !axes) return;
  const box = $("map"), canvas = box.querySelector("canvas"), root = box.querySelector("svg");
  const width = box.clientWidth, height = Math.round(Math.min(560, Math.max(300, 0.66 * width)));
  if (!width) return;
  const W = width - M.left - M.right, H = height - M.top - M.bottom;
  const px = (x) => M.left + x / (GRID[0] - 1) * W, py = (y) => M.top + (1 - y / (GRID[1] - 1)) * H;
  const cell = (list, v) => Math.log(v / list[0]) / Math.log(list.at(-1) / list[0]) * (list.length - 1);
  frame = {W, H, width, height};
  const colors = bandColors(), fill = colors.bands.map(rgb), surface = rgb(colors.surface), line = rgb(colors.line);

  const ratio = Math.min(2, devicePixelRatio || 1);
  canvas.width = width * ratio;
  canvas.height = height * ratio;
  canvas.style.height = `${height}px`;
  const w = Math.round(W * ratio), h = Math.round(H * ratio), image = new ImageData(w, h), share = fieldOf("share"), exists = fieldOf("exists");
  const used = info.limits.map((_, k) => fieldOf(k));
  for (let r = 0; r < h; r++) for (let c = 0; c < w; c++) {
    const x = (c + 0.5) / w * (GRID[0] - 1), y = (1 - (r + 0.5) / h) * (GRID[1] - 1), o = 4 * (r * w + c);
    if (!whole(exists, Math.min(GRID[0] - 2, Math.floor(x)), Math.min(GRID[1] - 2, Math.floor(y)))) continue;
    const s = between(share, x, y);
    let color = fill[s <= 0 ? 5 : BANDS.findIndex((g) => 1 / s < g)], mix = 0;
    if (used.some((f) => between(f, x, y) > 0)) {
      mix = 0.72;
      if ((c + r) % Math.round(8 * ratio) < 1.3 * ratio) { color = line; mix = 0; }
    }
    for (let k = 0; k < 3; k++) image.data[o + k] = color[k] + mix * (surface[k] - color[k]);
    image.data[o + 3] = 255;
  }
  canvas.getContext("2d").putImageData(image, Math.round(M.left * ratio), Math.round(M.top * ratio));

  root.setAttribute("viewBox", `0 0 ${width} ${height}`);
  const add = (...e) => root.append(...e);
  root.replaceChildren();
  const ticks = (list, most) => {
    for (const set of [[1, 2, 3, 5, 7], [1, 2, 5], [1, 3], [1]]) {
      const t = [];
      for (let e = -3; e < 4; e++) for (const m of set) { const v = m * 10 ** e; if (v >= list[0] * 0.999 && v <= list.at(-1) * 1.001) t.push(v); }
      if (t.length <= most) return t;
    }
    return [];
  };
  for (const v of ticks(axes.density.map((n) => n / 1e20), width / 70)) {
    const x = px(cell(axes.density, v * 1e20));
    add(svg("line", {class: "tick", x1: x, x2: x, y1: M.top + H, y2: M.top + H + 5}), svg("text", {x, y: M.top + H + 18, "text-anchor": "middle"}, format(v)));
  }
  for (const v of ticks(axes.temperature, height / 40)) {
    const y = py(cell(axes.temperature, v));
    add(svg("line", {class: "tick", x1: M.left - 5, x2: M.left, y1: y, y2: y}), svg("text", {x: M.left - 8, y: y + 4, "text-anchor": "end"}, format(v)));
  }
  add(svg("rect", {class: "tick", fill: "none", x: M.left, y: M.top, width: W, height: H}),
    svg("text", {x: M.left + W / 2, y: height - 5, "text-anchor": "middle"}, "Density, line average [10²⁰ m⁻³]"),
    svg("text", {x: 12, y: M.top + H / 2, "text-anchor": "middle", transform: `rotate(-90 12 ${M.top + H / 2})`}, "Mean temperature [keV]"));
  const path = (pieces) => pieces.map(([a, b]) => `M${px(a[0]).toFixed(1)} ${py(a[1]).toFixed(1)}L${px(b[0]).toFixed(1)} ${py(b[1]).toFixed(1)}`).join("");
  const supply = path(contour(fieldOf("needed"), values.heating));
  add(svg("path", {class: "supply", d: supply}), svg("path", {class: "supply", d: supply}));
  // A limit is drawn and named where it borders the allowed region.
  const names = [];
  info.limits.forEach((l, k) => {
    const pieces = contour(used[k], 0, (x, y) => used.every((f, m) => m === k || between(f, x, y) <= 0));
    if (!pieces.length) return;
    add(svg("path", {class: "border", d: path(pieces)}));
    const middle = pieces.map(([a]) => a).sort((a, b) => a[1] - b[1] || a[0] - b[0])[Math.floor(pieces.length / 2)];
    names.push({text: LIMITS[l.quantity][0], x: px(middle[0]), y: py(middle[1])});
  });
  const {states} = shown;
  for (const s of states) add(svg("circle", {class: s.growth > 0 ? "unstable" : "state", r: 7, cx: px(cell(axes.density, s.density)), cy: py(cell(axes.temperature, s.temperature))}));
  if (bestSeen?.found) {
    const x = px(cell(axes.density, bestSeen.density)), y = py(cell(axes.temperature, bestSeen.temperature)), d = `M${x - 6} ${y}H${x + 6}M${x} ${y - 6}V${y + 6}`;
    add(svg("path", {class: "best", d}), svg("path", {class: "best", d}));
    names.push({text: "best", x: x - 30, y: y + 22});
  }
  const placed = [];
  for (const n of names) {
    const e = svg("text", {class: "name", "text-anchor": "middle"}, n.text);
    add(e);
    const half = e.getComputedTextLength() / 2 + 4;
    const x = Math.min(width - M.right - half, Math.max(M.left + half, n.x));
    let y = Math.max(M.top + 14, Math.min(M.top + H - 8, n.y - 8));
    while (placed.some((p) => Math.abs(p.y - y) < 16 && Math.abs(p.x - x) < p.half + half)) y += 16;
    e.setAttribute("x", x);
    e.setAttribute("y", y);
    placed.push({x, y, half});
  }
  $("key").replaceChildren(...NAMES.map((n, k) => html("li", {}, html("i", {style: `background:${colors.bands[k]}`}), n)),
    html("li", {}, html("i", {class: "out"}), "beyond a limit"), html("li", {}, html("i", {class: "rule"}), `steady with ${format(values.heating)} MW`));
  const allowed = allowedShare(used, exists);
  $("map-text").textContent = `Each place is a steady state with the heating that it needs. Full circles are stable, open ones unstable at fixed heating. ` +
    (allowed > 0 ? `${format(100 * allowed)} % of the map keeps all limits.` : "No place on this map keeps all limits.");
}
function allowedShare(used, exists) {
  let n = 0;
  for (let j = 0; j < GRID[1]; j++) for (let i = 0; i < GRID[0]; i++) if (exists(i, j) >= 0 && used.every((f) => f(i, j) <= 0)) n++;
  return n / (GRID[0] * GRID[1]);
}

function place(event) {
  if (!frame || !shown.grid) return null;
  const b = $("map").getBoundingClientRect();
  const x = (event.clientX - b.left - M.left) / frame.W * (GRID[0] - 1), y = (1 - (event.clientY - b.top - M.top) / frame.H) * (GRID[1] - 1);
  if (x < 0 || y < 0 || x > GRID[0] - 1 || y > GRID[1] - 1) return null;
  const value = (list, c) => list[0] * (list.at(-1) / list[0]) ** (c / (list.length - 1));
  return {density: value(axes.density, x), temperature: value(axes.temperature, y), state: at(x, y)};
}
const power = (p) => `${format(p)} MW`;
$("map").addEventListener("pointermove", (event) => {
  const p = place(event);
  if (!p) return;
  const where = `${format(p.density / 1e20)}·10²⁰ m⁻³, ${format(p.temperature)} keV: `;
  if (!p.state) { $("readout").textContent = `${where}no steady state, the helium of this burn would displace the fuel.`; return; }
  const {needed, fusion, used} = p.state, broken = info.limits.filter((_, k) => used[k] > 0).map((l) => inText(LIMITS[l.quantity][0]));
  $("readout").textContent = `${where}fusion ${power(fusion)}, ` +
    (needed > 0 ? `needs ${power(needed)} of heating, gain ${format(fusion / needed)}.` : `heats itself with ${power(-needed)} to spare.`) +
    (broken.length ? ` Beyond the limit of: ${broken.join(", ")}.` : " Inside all limits.");
});
$("map").addEventListener("click", (event) => {
  const p = place(event);
  if (p?.state) moveTo(p.density / 1e20, Math.min(heating.max, Math.max(0, p.state.needed)));
});

// --------------------------------------------------------------- results

const gain = (s) => (values.heating > 0 ? format(s.fusion / values.heating) : "without bound");
function describe() {
  const {states} = shown, hot = states.at(-1);
  if (!hot) {
    $("verdict").textContent = "No steady state on this map.";
    $("why").textContent = "At this density the plasma cools below the map or heats up without end. Change the heating or the density.";
  } else {
    const broken = info.limits.filter((_, k) => hot.used[k] > 0).map((l) => inText(LIMITS[l.quantity][0]));
    $("verdict").textContent = `${power(hot.fusion)} of fusion power at ${format(hot.temperature)} keV, gain ${gain(hot)}.`;
    $("why").textContent = (broken.length ? `Not allowed: it lies beyond the limit of ${broken.join(" and ")}. ` : "It keeps all limits. ") +
      (hot.growth > 0 ? "This state is unstable and needs feedback. " : "") +
      (states.length > 1 ? `There ${states.length === 2 ? "is another state" : `are ${states.length - 1} other states`} at the same density and heating.` : "");
  }
  $("limits").replaceChildren(...(hot ? info.limits.map((l, k) => {
    const [name, note] = LIMITS[l.quantity], share = Math.exp(hot.used[k]), over = share > 1;
    return html("li", {class: over ? "over" : ""}, html("span", {class: "what"}, html("b", {}, name), html("span", {class: "role"}, over ? "beyond the limit" : "kept")),
      html("span", {class: "bar", "aria-hidden": "true"}, html("span", {style: `width:${Math.min(100, 80 * share)}%`})),
      html("span", {class: "amount"}, LEAST.has(l.quantity) ? `needs ${format(100 * share)} % of the power that it has` : `${format(100 * share)} % of the limit`), html("small", {}, note));
  }) : []));
  const rows = [["Temperature, mean [keV]", (s) => s.temperature], ["Fusion power [MW]", (s) => s.fusion], ["Stored energy [MJ]", (s) => s.energy],
    ["Energy confinement time [s]", (s) => s.confinement], ["Helium per electron [%]", (s) => 100 * s.helium], ["Effective charge", (s) => s.zeff],
    ["Pressure over field pressure, beta [%]", (s) => 100 * s.beta], ["Bremsstrahlung [MW]", (s) => s.bremsstrahlung], ["Line radiation [MW]", (s) => s.line],
    ["Synchrotron radiation [MW]", (s) => s.synchrotron]];
  const time = (s) => `${s.growth > 0 ? "no, grows" : "yes, decays"} in ${format(1 / Math.abs(s.growth))} s`;
  $("states").replaceChildren(html("thead", {}, html("tr", {}, html("td"), ...states.map((_, k) => html("th", {scope: "col"}, `State ${k + 1}`)))),
    html("tbody", {}, ...rows.map(([name, f]) => html("tr", {}, html("th", {scope: "row"}, name), ...states.map((s) => html("td", {}, format(f(s)))))),
      html("tr", {}, html("th", {scope: "row"}, "Stable at fixed heating"), ...states.map((s) => html("td", {}, time(s))))));
}
function describeBest() {
  const b = bestSeen;
  $("go-best").disabled = !b.found;
  $("best").textContent = !b.found ? "No state of this plant keeps all limits." :
    b.needed > 1e-6 * b.fusion ? `Least heating for its fusion power inside all limits: ${power(b.fusion)} with ${power(b.needed)}, gain ${format(b.fusion / b.needed)}.` :
    b.needed < -1e-6 * b.fusion ? `Inside all limits the plasma heats itself with ${power(-b.needed)} too much, which has to be radiated.` :
    `It burns without heating at ${power(b.fusion)}, the most inside all limits.`;
}

function chance() {
  const {fusion} = shown, n = fusion.length, sorted = Float64Array.from(fusion).sort(), q = (p) => sorted[Math.floor(p * (n - 1))];
  const bound = values.gain * values.heating, free = values.heating === 0;
  const reached = fusion.filter((f) => f > 0 && f >= bound).length / n, percent = Math.round(100 * reached);
  $("chance").textContent = free ? `${percent} of 100 such plants burn without heating.` : `${percent} of 100 such plants reach a gain of ${format(values.gain)}.`;
  const top = Math.max(q(0.98), 1.2 * Math.min(bound, 2 * q(0.98))) || 1, bins = 24, counts = new Array(bins).fill(0);
  const none = fusion.filter((f) => f === 0).length;
  for (const f of fusion) if (f > 0 && f < top) counts[Math.floor(f / top * bins)]++;
  const width = Math.max(240, $("histogram").parentElement.clientWidth), height = 210, left = 8, right = 8, up = 24, down = 36, W = width - left - right, H = height - up - down;
  const most = Math.max(...counts, 1), x = (v) => left + v / top * W;
  const root = svg("svg", {viewBox: `0 0 ${width} ${height}`, width, height, role: "img", "aria-label": `Histogram of the fusion power of ${n} plants. ${$("chance").textContent}`});
  counts.forEach((c, k) => {
    const tall = c / most * H, middle = (k + 0.5) / bins * top;
    root.append(svg("rect", {class: middle >= bound ? "reach" : "miss", x: x(k / bins * top) + 1, width: W / bins - 2, y: up + H - tall, height: tall, rx: Math.min(2, tall / 2)}));
  });
  root.append(svg("line", {class: "axis", x1: left, x2: width - right, y1: up + H, y2: up + H}));
  const step = [1, 2, 5, 10].map((m) => m * 10 ** Math.floor(Math.log10(top / 4))).find((s) => top / s <= 5);
  for (let v = 0; v <= top; v += step) root.append(svg("text", {x: x(v), y: up + H + 15, "text-anchor": v === 0 ? "start" : x(v) > width - 24 ? "end" : "middle"}, format(v)));
  root.append(svg("text", {x: left + W / 2, y: height - 4, "text-anchor": "middle"}, "Fusion power [MW]"));
  if (!free && bound < top) root.append(svg("line", {class: "bound", x1: x(bound), x2: x(bound), y1: up - 6, y2: up + H}),
    svg("text", {class: "bound-name", x: x(bound), y: up - 10, "text-anchor": x(bound) < width / 2 ? "start" : "end"}, `gain ${format(values.gain)} from ${power(bound)}`));
  $("histogram").replaceChildren(root);
  $("chance-note").textContent = `${n} plants with other values of confinement, limits and inputs, each drawn within its error, at the same density and heating. ` +
    (q(0.5) > 0 ? `Half of them have more than ${power(q(0.5))}, two thirds between ${format(q(0.16))} and ${power(q(0.84))}.` : "") +
    (none ? ` ${format(100 * none / n)} % have no steady state on the map.` : "") + ` This counts the gain alone, not the limits. The confinement time follows the law ${PLANTS[plant].law}.`;
}

let drawn = 0;
new ResizeObserver(() => {
  const w = $("map").clientWidth;
  if (w === drawn) return;
  drawn = w;
  drawMap();
  if (shown.fusion) chance();
}).observe($("map"));
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", drawMap);
$("input-box").open = matchMedia("(min-width: 60rem)").matches;
fromAddress();
