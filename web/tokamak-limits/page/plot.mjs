// Line plots as SVG with one vertical axis, limits as dashed lines and a shared cursor.
const NS = "http://www.w3.org/2000/svg";
export function svg(tag, attributes = {}, text) {
  const e = document.createElementNS(NS, tag);
  for (const k in attributes) e.setAttribute(k, attributes[k]);
  if (text !== undefined) e.textContent = text;
  return e;
}
export function html(tag, attributes = {}, ...children) {
  const e = document.createElement(tag);
  for (const k in attributes) e.setAttribute(k, attributes[k]);
  e.append(...children);
  return e;
}

export function format(v) {
  if (!Number.isFinite(v)) return "none";
  const a = Math.abs(v);
  if (a === 0) return "0";
  if (a >= 1e5 || a < 1e-3) {
    const [m, e] = v.toExponential(1).split("e");
    const power = String(Number(e)).replace(/[-\d]/g, (c) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["-0123456789".indexOf(c)]);
    return `${m}·10${power}`;
  }
  return String(Number(v.toPrecision(3))).replace("-", "−");
}

function niceTicks(lo, hi, n) {
  const raw = (hi - lo) / n, p = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].find((m) => m * p >= raw) * p;
  const ticks = [];
  for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + 1e-9 * step; k++) ticks.push(k * step);
  return ticks;
}

/**
 * plot: {title, unit, x, xLabel, xRange, series: [{name, y, color}], limits: [{name, value}],
 *        log, min, max, before: y of the start, onPick(x)}
 * Returns {element, cursor(index)}, where the cursor shows the values of a data point.
 */
export function linePlot(plot, width) {
  const height = 190, left = 46, right = 10, top = 8, bottom = 34;
  const {x, series, log} = plot, [x0, x1] = plot.xRange;
  const figure = html("figure");
  const values = series.map(() => html("b"));
  const caption = html("figcaption", {}, html("span", {class: "name"}, plot.title + (plot.unit && ` [${plot.unit}]`)));
  series.forEach((s, k) => caption.append(html("span", {class: "key"},
    html("i", {style: `background:var(${s.color})`, "aria-hidden": "true"}), s.name ? `${s.name} ` : "", values[k])));
  figure.append(caption);

  let lo = log ? Infinity : plot.min ?? 0, hi = -Infinity;
  for (const s of [...series.map((s) => s.y), ...(plot.before ? [plot.before] : [])])
    for (let i = 0; i < x.length; i++) if (x[i] >= x0 && x[i] <= x1 && Number.isFinite(s[i]) && (!log || s[i] > 0)) {
      lo = Math.min(lo, s[i]);
      hi = Math.max(hi, s[i]);
    }
  hi = Math.min(hi, plot.max ?? Infinity);
  if (!(hi > lo)) hi = lo + 1;
  const limits = (plot.limits ?? []).filter((l) => l.always || l.value < 2 * hi);
  for (const l of limits) hi = Math.max(hi, 1.08 * l.value);
  let ticks;
  if (log) {
    lo = 10 ** Math.floor(Math.log10(Math.max(lo, hi * 1e-5)));
    hi = 10 ** Math.ceil(Math.log10(hi));
    const d = Math.round(Math.log10(hi / lo)), every = Math.ceil(d / 4);
    ticks = Array.from({length: Math.floor(d / every) + 1}, (_, k) => lo * 10 ** (k * every));
  } else {
    hi += 0.04 * (hi - lo);
    ticks = niceTicks(lo, hi, 4);
  }
  const px = (v) => left + (v - x0) / (x1 - x0) * (width - left - right);
  const scale = log ? (v) => Math.log(Math.max(v, lo) / lo) / Math.log(hi / lo) : (v) => (v - lo) / (hi - lo);
  const py = (v) => height - bottom - Math.min(1, Math.max(0, scale(v))) * (height - top - bottom);

  const root = svg("svg", {viewBox: `0 0 ${width} ${height}`, width, height, role: "img",
    "aria-label": `${plot.title} over ${plot.xLabel}. ${series.map((s) => s.name).filter(Boolean).join(", ")}`});
  for (const t of ticks) {
    root.append(svg("line", {class: "grid", x1: left, x2: width - right, y1: py(t), y2: py(t)}),
      svg("text", {x: left - 6, y: py(t) + 4, "text-anchor": "end"}, format(t)));
  }
  root.append(svg("line", {class: "axis", x1: left, x2: width - right, y1: height - bottom, y2: height - bottom}));
  for (const t of niceTicks(x0, x1, width < 300 ? 3 : 5))
    root.append(svg("text", {x: px(t), y: height - bottom + 15, "text-anchor": "middle"}, format(t)));
  root.append(svg("text", {x: (left + width - right) / 2, y: height - 3, "text-anchor": "middle"}, plot.xLabel));
  for (const l of limits) {
    root.append(svg("line", {class: "limit", x1: left, x2: width - right, y1: py(l.value), y2: py(l.value)}),
      svg("text", {class: "limit-name", x: width - right - 2, y: py(l.value) - 4, "text-anchor": "end"}, `${l.name} ${format(l.value)}`));
  }
  const path = (y) => {
    let d = "", pen = false;
    for (let i = 0; i < x.length; i++) {
      const ok = x[i] >= x0 && x[i] <= x1 && Number.isFinite(y[i]) && !(log && y[i] <= 0);
      if (ok) d += `${pen ? "L" : "M"}${px(x[i]).toFixed(1)} ${py(y[i]).toFixed(1)}`;
      pen = ok;
    }
    return d;
  };
  if (plot.before) root.append(svg("path", {class: "before", d: path(plot.before)}));
  for (const s of series) root.append(svg("path", {class: "line", d: path(s.y), style: `stroke:var(${s.color})`}));
  const mark = svg("g", {class: "cursor"});
  const line = svg("line", {y1: top, y2: height - bottom});
  const dots = series.map((s) => svg("circle", {r: 4, style: `fill:var(${s.color})`}));
  mark.append(line, ...dots);
  root.append(mark);
  const index = (v) => {
    let a = 0, b = x.length - 1;
    while (b - a > 1) {
      const m = (a + b) >> 1;
      if (x[m] > v) b = m; else a = m;
    }
    return v - x[a] < x[b] - v ? a : b;
  };
  const cursor = (i) => {
    const inside = i >= 0 && x[i] >= x0 && x[i] <= x1;
    mark.style.display = inside ? "" : "none";
    series.forEach((s, k) => {
      const ok = i >= 0 && Number.isFinite(s.y[i]);
      values[k].textContent = ok ? format(s.y[i]) : "none";
      dots[k].style.display = ok && !(log && s.y[i] <= 0) ? "" : "none";
      if (inside && ok) {
        dots[k].setAttribute("cx", px(x[i]));
        dots[k].setAttribute("cy", py(s.y[i]));
      }
    });
    if (inside) for (const k of ["x1", "x2"]) line.setAttribute(k, px(x[i]));
  };
  const pick = (event) => {
    const box = root.getBoundingClientRect();
    const v = x0 + ((event.clientX - box.left) * width / box.width - left) / (width - left - right) * (x1 - x0);
    plot.onPick(index(Math.min(x1, Math.max(x0, v))));
  };
  root.addEventListener("pointermove", pick);
  root.addEventListener("pointerdown", pick);
  figure.append(root);
  return {element: figure, cursor};
}
