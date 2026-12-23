import {
  contributions,
  thermoneutralVoltage,
  molarity,
  KELVIN,
} from "./model.js";
import { initStack3D } from "./stack3d.js";
import { initUnivpm } from "./univpm.js";

const NS = "http://www.w3.org/2000/svg";
const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

// ---------------------------------------------------------------- helpers
function el(name, attrs = {}, parent) {
  const node = document.createElementNS(NS, name);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  if (parent) parent.appendChild(node);
  return node;
}

function text(parent, x, y, str, attrs = {}) {
  const t = el("text", { x, y, ...attrs }, parent);
  t.textContent = str;
  return t;
}

// Text with a subscript, e.g. sub(svg, x, y, "T", "in") for T_in.
function sub(parent, x, y, base, subscript, attrs = {}) {
  const t = el("text", { x, y, ...attrs }, parent);
  const b = el("tspan", { "font-style": "italic" }, t);
  b.textContent = base;
  const s = el("tspan", { dy: "0.3em", "font-size": "0.75em" }, t);
  s.textContent = subscript;
  return t;
}

function hexToRgb(h) {
  const n = parseInt(h.slice(1), 16);
  return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
}

function mix(a, b, t) {
  const [r1, g1, b1] = hexToRgb(a);
  const [r2, g2, b2] = hexToRgb(b);
  const c = (x, y) => Math.round(x + (y - x) * t).toString(16).padStart(2, "0");
  return `#${c(r1, r2)}${c(g1, g2)}${c(b1, b2)}`;
}

const ramp = (a, b, n) => Array.from({ length: n }, (_, i) => mix(a, b, n === 1 ? 0 : i / (n - 1)));

const COLD = "#3b6fb6";
const HOT = "#b8402c";
const TERM = { rev: "#2f5d8a", act: "#c08a1e", ohm: "#3c8c6e" };

// ---------------------------------------------------------------- maths typesetting
function typeset() {
  if (!window.renderMathInElement) return;
  window.renderMathInElement(document.body, {
    delimiters: [
      { left: "$$", right: "$$", display: true },
      { left: "\\[", right: "\\]", display: true },
      { left: "\\(", right: "\\)", display: false },
    ],
    ignoredTags: ["script", "noscript", "style", "textarea", "pre", "code", "option"],
    throwOnError: false,
  });
}

// ---------------------------------------------------------------- copy buttons
function initCopy() {
  for (const btn of document.querySelectorAll("[data-copy]")) {
    const label = btn.textContent;
    btn.addEventListener("click", async () => {
      const src = document.getElementById(btn.dataset.copy);
      try {
        await navigator.clipboard.writeText(src.textContent.trim());
        btn.textContent = "Copied";
        btn.dataset.done = "";
      } catch {
        btn.textContent = "Select and copy";
      }
      setTimeout(() => {
        btn.textContent = label;
        delete btn.dataset.done;
      }, 1600);
    });
  }
}

// ================================================================= the flow chart
// Representative parameters (Sakas et al. fit, see README) for the 0D sketch.
const SKETCH = { delta_l: 0.5934, alpha: 0.1312, C1: -6646.3, C2: 20.816 };

function drawMini(svg) {
  const W = 300, H = 140, L = 34, B = 112, R = 290, T = 10;
  const T_K = 353.15, P = 16, w = 0.25;
  const jMax = 500, vMax = 2.1;
  const x = (j) => L + (j / jMax) * (R - L);
  const y = (v) => B - (v / vMax) * (B - T);
  const js = Array.from({ length: 60 }, (_, i) => 6 + (jMax - 6) * (i / 59) ** 1.4);
  const parts = js.map((j) => contributions(j, T_K, P, w, SKETCH));

  const area = (lo, hi) => {
    const top = js.map((j, i) => `${x(j).toFixed(1)},${y(hi(parts[i])).toFixed(1)}`);
    const bot = js.map((j, i) => `${x(j).toFixed(1)},${y(lo(parts[i])).toFixed(1)}`).reverse();
    return `M${top.join("L")}L${bot.join("L")}Z`;
  };

  const g = el("g", { class: "reveal" }, svg);
  el("path", { d: area(() => 0, (p) => p.rev), fill: TERM.rev, opacity: 0.9 }, g);
  el("path", { d: area((p) => p.rev, (p) => p.rev + p.act), fill: TERM.act, opacity: 0.9 }, g);
  el("path", { d: area((p) => p.rev + p.act, (p) => p.cell), fill: TERM.ohm, opacity: 0.9 }, g);
  const vtn = thermoneutralVoltage(T_K);
  el("line", { x1: L, x2: R, y1: y(vtn), y2: y(vtn), class: "svg-dash" }, svg);
  sub(svg, R, y(vtn) - 6, "V", "tn", { class: "svg-small", "text-anchor": "end" });

  el("path", { d: `M${L} ${T - 4} V${B} H${R + 4}`, class: "svg-axis" }, svg);
  text(svg, R, B + 18, "j", { class: "svg-small", "text-anchor": "end", "font-style": "italic" });
  text(svg, L + 6, T + 4, "V", { class: "svg-small", "font-style": "italic" });
  for (const v of [0, 1, 2]) {
    text(svg, L - 8, y(v) + 4, String(v), { class: "svg-small", "text-anchor": "end" });
  }
  text(svg, L + 6, B + 18, "80 °C", { class: "svg-small" });
}

function drawChannel(svg) {
  const n = 12, x0 = 84, x1 = 476, yc = 66;
  const xs = Array.from({ length: n }, (_, k) => x0 + (k * (x1 - x0)) / (n - 1));

  // in / out arrows
  el("path", { d: `M6 ${yc} H58`, class: "svg-arrow" }, svg);
  el("path", { d: `M52 ${yc - 5} L62 ${yc} L52 ${yc + 5} Z`, class: "svg-head" }, svg);
  text(svg, 16, yc - 10, "in", { class: "svg-label", "font-style": "italic" });
  el("path", { d: `M498 ${yc} H548`, class: "svg-arrow" }, svg);
  el("path", { d: `M544 ${yc - 5} L554 ${yc} L544 ${yc + 5} Z`, class: "svg-head" }, svg);
  text(svg, 508, yc - 10, "out", { class: "svg-label", "font-style": "italic" });

  el("rect", { x: 68, y: yc - 15, width: 424, height: 30, rx: 3, class: "svg-chan" }, svg);
  el("line", { x1: 68, x2: 492, y1: yc, y2: yc, class: "svg-dash" }, svg);

  // hydrogen bubbles: more of them downstream, as n_H2 grows along x
  let seed = 7;
  const rand = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
  xs.forEach((xk, k) => {
    if (k === n - 1) return;
    const count = Math.round(k * 0.45);
    for (let b = 0; b < count; b++) {
      const bx = xk + 7 + rand() * ((x1 - x0) / (n - 1) - 14);
      const by = yc - 11 + rand() * 5;
      el("circle", { cx: bx.toFixed(1), cy: by.toFixed(1), r: (1.4 + rand() * 1.4).toFixed(1), class: "svg-bubble", style: `--i:${k}` }, svg);
    }
  });

  // nodes, coloured by temperature (cold at the inlet, warm at the outlet)
  const colours = ramp(COLD, HOT, n);
  xs.forEach((xk, k) => {
    el("circle", { cx: xk, cy: yc, r: 6.5, class: "svg-node", style: `--i:${k};--c:${colours[k]};fill:var(--c)` }, svg);
  });
  const labels = { 0: "0", 1: "1", 2: "2", 9: "…", [n - 1]: "n" };
  for (const [k, s] of Object.entries(labels)) {
    text(svg, xs[k], yc - 24, s, { class: "svg-label", "text-anchor": "middle" });
  }

  // temperature rise along x
  const defs = el("defs", {}, svg);
  const grad = el("linearGradient", { id: "trise", x1: 0, x2: 1, y1: 0, y2: 0 }, defs);
  el("stop", { offset: 0, "stop-color": COLD }, grad);
  el("stop", { offset: 1, "stop-color": HOT }, grad);
  el("rect", { x: x0, y: 104, width: x1 - x0, height: 4, fill: "url(#trise)" }, svg);
  sub(svg, x0, 124, "T", "in", { class: "svg-small" });
  sub(svg, x1, 124, "T", "out", { class: "svg-small", "text-anchor": "end" });
  text(svg, (x0 + x1) / 2, 124, "x, along the lye flow", { class: "svg-small", "text-anchor": "middle" });
}

function drawStack(svg) {
  const N = 8, top = 34, bot = 236, xl = 150, xr = 750;
  const pitch = (bot - top) / N;

  const defs = el("defs", {}, svg);
  const grad = el("linearGradient", { id: "lye", x1: 0, x2: 1, y1: 0, y2: 0 }, defs);
  el("stop", { offset: 0, "stop-color": COLD, "stop-opacity": 0.85 }, grad);
  el("stop", { offset: 1, "stop-color": HOT, "stop-opacity": 0.85 }, grad);

  // manifolds
  el("rect", { x: 112, y: top - 4, width: 30, height: bot - top + 8, class: "svg-chan" }, svg);
  el("rect", { x: 758, y: top - 4, width: 30, height: bot - top + 8, class: "svg-chan" }, svg);

  // cells
  for (let k = 0; k < N; k++) {
    const yk = top + k * pitch + 6;
    const h = pitch - 12;
    el("rect", { x: 142, y: yk, width: 616, height: h, fill: "#e8eeee" }, svg);
    el("rect", { x: 142, y: yk, width: 616, height: h, fill: "url(#lye)", class: "cell-fill", style: `--i:${k}` }, svg);
    el("rect", { x: 142, y: yk, width: 616, height: h, class: "svg-thin" }, svg);
    if (k > 0) el("line", { x1: xl, x2: xr, y1: top + k * pitch, y2: top + k * pitch, stroke: "#263238", "stroke-width": 2.5 }, svg);
  }

  // end plates and terminals
  el("rect", { x: xl - 8, y: top - 16, width: xr - xl + 16, height: 12, class: "svg-plate" }, svg);
  el("rect", { x: xl - 8, y: bot + 4, width: xr - xl + 16, height: 12, class: "svg-plate" }, svg);
  el("rect", { x: 440, y: top - 30, width: 20, height: 14, class: "svg-plate" }, svg);
  el("rect", { x: 440, y: bot + 16, width: 20, height: 14, class: "svg-plate" }, svg);
  text(svg, 468, top - 16, "+", { class: "svg-label" });
  text(svg, 468, bot + 30, "−", { class: "svg-label" });

  // lye in / out
  el("path", { d: `M10 ${bot - 14} H104`, class: "svg-arrow" }, svg);
  el("path", { d: `M98 ${bot - 19} L110 ${bot - 14} L98 ${bot - 9} Z`, class: "svg-head" }, svg);
  text(svg, 10, bot - 46, "lye in", { class: "svg-label" });
  sub(svg, 10, bot - 24, "T", "in", { class: "svg-small" });
  el("path", { d: `M790 ${top + 14} H884`, class: "svg-arrow" }, svg);
  el("path", { d: `M878 ${top + 9} L890 ${top + 14} L878 ${top + 19} Z`, class: "svg-head" }, svg);
  text(svg, 800, top - 8, "lye out", { class: "svg-label" });
  sub(svg, 800, top + 44, "T", "out", { class: "svg-small" });

  // N cells brace
  el("path", { d: `M800 ${top + 80} h8 V${bot} h-8`, class: "svg-thin" }, svg);
  sub(svg, 818, (top + 80 + bot) / 2 + 6, "N", "", { class: "svg-label" });
  text(svg, 818, (top + 80 + bot) / 2 + 28, "cells", { class: "svg-small" });
}

function initFlow() {
  const fig = document.getElementById("flow");
  drawMini(document.getElementById("mini"));
  drawChannel(document.getElementById("channel"));
  drawStack(document.getElementById("stack"));

  const replay = document.getElementById("replay");
  if (reduceMotion) {
    replay.hidden = true;
    return;
  }
  const steps = [
    ["s1", 150],
    ["s2", 1350],
    ["s3", 1750],
    ["s4", 3400],
    ["s5", 3800],
  ];
  let timers = [];
  const play = () => {
    timers.forEach(clearTimeout);
    fig.classList.remove(...steps.map(([s]) => s));
    fig.classList.add("is-armed");
    void fig.offsetWidth; // restart transitions
    timers = steps.map(([s, t]) => setTimeout(() => fig.classList.add(s), t));
  };
  replay.addEventListener("click", play);
  play();
}

// ================================================================= the demo
const E_COLOURS = {
  ulleberg: "#3b5ba5",
  sakas: "#a2402b",
  sanchez: "#2e7d5b",
  degroot: "#7a4e9c",
};

const SWEEPS = {
  T: { values: [40, 50, 60, 70, 80, 90], colours: ramp(COLD, HOT, 6), fmt: (v) => `${v} °C`, name: "temperature" },
  w: { values: [20, 25, 30, 35, 40], colours: ramp("#94c0c4", "#163f4a", 5), fmt: (v) => `${v} wt%`, name: "KOH fraction" },
  P: { values: [1, 5, 10, 20, 30], colours: ramp("#a9b2d8", "#26306a", 5), fmt: (v) => `${v} bar`, name: "pressure" },
};

const J_MIN = 10, J_MAX = 800;
const J_GRID = Array.from({ length: 160 }, (_, k) => J_MIN + (J_MAX - J_MIN) * (k / 159) ** 1.6);

const state = {
  mode: "electrolyzers",
  selected: new Set(),
  T: 70,
  w: 30,
  P: 10,
  own: false,
  points: true,
  j: 300,
};

let DATA = null;
const byId = (id) => DATA.electrolyzers.find((e) => e.id === id);
const $ = (id) => document.getElementById(id);
const fmtC = (K) => (K - KELVIN).toFixed(0);

function conditionsFor(e) {
  return {
    P: state.own ? e.P : state.P,
    w: state.own ? e.w : state.w / 100,
  };
}

function buildCurves() {
  const curves = [];
  if (state.mode === "electrolyzers") {
    for (const e of DATA.electrolyzers) {
      if (!state.selected.has(e.id)) continue;
      const { P, w } = conditionsFor(e);
      curves.push({ key: e.id, label: e.label, colour: E_COLOURS[e.id], e, T: state.T + KELVIN, P, w });
    }
  } else {
    const e = byId([...state.selected][0]);
    if (!e) return curves;
    const sweep = SWEEPS[state.mode];
    const base = conditionsFor(e);
    sweep.values.forEach((v, i) => {
      const c = { key: `${state.mode}${v}`, label: sweep.fmt(v), colour: sweep.colours[i], e, T: state.T + KELVIN, ...base };
      if (state.mode === "T") c.T = v + KELVIN;
      if (state.mode === "w") c.w = v / 100;
      if (state.mode === "P") c.P = v;
      curves.push(c);
    });
  }
  for (const c of curves) {
    c.V = J_GRID.map((j) => contributions(j, c.T, c.P, c.w, c.e.params).cell);
  }
  return curves;
}

function visiblePoints(curves) {
  if (!state.points) return [];
  const out = [];
  const seen = new Set();
  for (const c of curves) {
    for (const [j, T, V, P] of c.e.points) {
      if (Math.abs(T - c.T) > 3) continue;
      const id = `${c.e.id}|${j}|${T}|${P}`;
      if (seen.has(id)) continue;
      seen.add(id);
      const colour = state.mode === "w" || state.mode === "P" ? "#4a5a60" : c.colour;
      out.push({ j, V, colour, e: c.e, T, P });
    }
  }
  return out;
}

// ---------------------------------------------------------------- chart
const G = { W: 760, H: 470, l: 64, r: 120, t: 18, b: 56 };
G.x0 = G.l; G.x1 = G.W - G.r; G.y0 = G.H - G.b; G.y1 = G.t;
let scale = null;

function niceRange(lo, hi) {
  const step = hi - lo > 1.0 ? 0.2 : 0.1;
  return { lo: Math.floor(lo / step) * step, hi: Math.ceil(hi / step) * step, step };
}

function drawChart(curves, pts) {
  const svg = $("chart");
  for (const n of [...svg.children]) if (!["title", "desc"].includes(n.tagName)) n.remove();

  if (!curves.length) {
    text(svg, (G.x0 + G.x1) / 2, G.H / 2, "Select an electrolyser to draw its polarisation curve.", { "text-anchor": "middle" });
    scale = null;
    return;
  }

  let lo = Infinity, hi = -Infinity;
  for (const c of curves) for (const v of c.V) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
  for (const p of pts) { lo = Math.min(lo, p.V); hi = Math.max(hi, p.V); }
  const vtn = thermoneutralVoltage(state.T + KELVIN);
  lo = Math.min(lo, vtn - 0.05);
  const r = niceRange(Math.max(lo, 0.8), hi);
  const x = (j) => G.x0 + ((j - 0) / (J_MAX - 0)) * (G.x1 - G.x0);
  const y = (v) => G.y0 - ((v - r.lo) / (r.hi - r.lo)) * (G.y0 - G.y1);
  scale = { x, y, inv: (px) => (px - G.x0) / (G.x1 - G.x0) * J_MAX };

  // grid and axes
  const grid = el("g", {}, svg);
  for (let j = 0; j <= J_MAX; j += 100) {
    el("line", { x1: x(j), x2: x(j), y1: G.y1, y2: G.y0, class: "grid" }, grid);
    text(grid, x(j), G.y0 + 20, String(j), { "text-anchor": "middle", class: "tick" });
  }
  for (let v = r.lo; v <= r.hi + 1e-9; v += r.step) {
    el("line", { x1: G.x0, x2: G.x1, y1: y(v), y2: y(v), class: "grid" }, grid);
    text(grid, G.x0 - 10, y(v) + 4, v.toFixed(1), { "text-anchor": "end", class: "tick" });
  }
  el("path", { d: `M${G.x0} ${G.y1} V${G.y0} H${G.x1}`, class: "axis" }, svg);
  text(svg, (G.x0 + G.x1) / 2, G.H - 12, "Current density j [mA/cm²]", { "text-anchor": "middle" });
  text(svg, 18, (G.y0 + G.y1) / 2, "Cell voltage V [V]", { "text-anchor": "middle", transform: `rotate(-90 18 ${(G.y0 + G.y1) / 2})` });

  // thermoneutral voltage
  if (vtn > r.lo) {
    el("line", { x1: G.x0, x2: G.x1, y1: y(vtn), y2: y(vtn), class: "tn" }, svg);
    sub(svg, G.x1 + 8, y(vtn) + 4, "V", "tn", { class: "tick" });
  }

  // curves: solid inside the measured current range, dashed outside
  const clip = el("clipPath", { id: "plotclip" }, el("defs", {}, svg));
  el("rect", { x: G.x0, y: G.y1, width: G.x1 - G.x0, height: G.y0 - G.y1 }, clip);
  const gc = el("g", { "clip-path": "url(#plotclip)" }, svg);
  for (const c of curves) {
    const seg = (pred) => {
      const p = J_GRID.map((j, i) => [j, c.V[i]]).filter(([j]) => pred(j));
      return p.length > 1 ? "M" + p.map(([j, v]) => `${x(j).toFixed(1)},${y(v).toFixed(1)}`).join("L") : "";
    };
    const { j_min, j_max } = c.e;
    const pad = 12;
    for (const [d, cls] of [
      [seg((j) => j <= j_min + pad), "curve curve--x"],
      [seg((j) => j >= j_max - pad), "curve curve--x"],
      [seg((j) => j >= j_min && j <= j_max), "curve"],
    ]) {
      if (d) el("path", { d, class: cls, stroke: c.colour }, gc);
    }
  }

  // measured points
  for (const p of pts) {
    const circle = el("circle", { cx: x(p.j), cy: y(p.V), r: 3.6, fill: p.colour, class: "pt" }, gc);
    const t = el("title", {}, circle);
    t.textContent = `${p.e.label}: ${p.j.toFixed(0)} mA/cm², ${p.V.toFixed(3)} V at ${fmtC(p.T)} °C, ${p.P} bar`;
  }

  // direct labels at the right end, spread so they do not overlap
  const ends = curves.map((c) => ({ c, y0: y(c.V[c.V.length - 1]) })).sort((a, b) => a.y0 - b.y0);
  const gap = 17;
  ends.forEach((e, i) => { e.y = Math.max(e.y0, i ? ends[i - 1].y + gap : G.y1 + 6); });
  for (let i = ends.length - 1; i >= 0; i--) {
    const limit = i === ends.length - 1 ? G.y0 - 4 : ends[i + 1].y - gap;
    ends[i].y = Math.min(ends[i].y, limit);
  }
  for (const e of ends) {
    el("path", { d: `M${G.x1} ${e.y0} L${G.x1 + 6} ${e.y}`, stroke: e.c.colour, fill: "none" }, svg);
    text(svg, G.x1 + 9, e.y + 4, e.c.label, { class: "end-label", fill: e.c.colour });
  }

  // cursor at the breakdown current density
  el("line", { x1: x(state.j), x2: x(state.j), y1: G.y1, y2: G.y0, class: "cursor", id: "cursor" }, svg);
}

function moveCursor() {
  const c = $("cursor");
  if (c && scale) { c.setAttribute("x1", scale.x(state.j)); c.setAttribute("x2", scale.x(state.j)); }
}

// ---------------------------------------------------------------- tables and text
function drawBreakdown(curves) {
  $("out-j").textContent = `${state.j} mA/cm²`;
  const rows = curves.map((c) => ({ c, v: contributions(state.j, c.T, c.P, c.w, c.e.params) }));
  const max = Math.max(...rows.map((r) => r.v.cell), 1);
  const pct = (v) => `${(Math.max(v, 0) / max) * 100}%`;
  $("bd").tBodies[0].innerHTML = rows
    .map(({ c, v }) => {
      const cond = state.mode === "electrolyzers"
        ? `<small class="muted cond-line">${fmtC(c.T)} °C, ${+c.P.toFixed(1)} bar, ${Math.round(c.w * 100)} wt%</small>`
        : "";
      return `<tr>
        <td><span class="label" style="--c:${c.colour}">${c.label}</span>${cond}</td>
        <td class="num">${v.rev.toFixed(3)}</td>
        <td class="num">${v.act.toFixed(3)}</td>
        <td class="num">${v.ohm.toFixed(3)}</td>
        <td class="num"><b>${v.cell.toFixed(3)}</b></td>
        <td><div class="bar" aria-hidden="true"><span class="seg-rev" style="width:${pct(v.rev)}"></span><span class="seg-act" style="width:${pct(v.act)}"></span><span class="seg-ohm" style="width:${pct(v.ohm)}"></span></div></td>
      </tr>`;
    })
    .join("");
}

function drawParams() {
  const pm = (v, s, d) => `${v.toFixed(d)}<br><small>± ${s.toFixed(d)}</small>`;
  $("params").tBodies[0].innerHTML = DATA.electrolyzers
    .map((e) => {
      const p = e.params, s = e.stderr;
      const on = state.selected.has(e.id) ? "is-on" : "";
      const P = e.P_values.length > 1 ? e.P_values.join("/") : e.P_values[0];
      return `<tr class="${on}" style="--c:${E_COLOURS[e.id]}">
        <td><b>${e.label}</b><br><small><a href="https://doi.org/${e.doi}">${e.description}</a></small></td>
        <td class="cond">${fmtC(e.T_min)}–${fmtC(e.T_max)} °C<br>${P} bar, ${Math.round(e.w * 100)} wt%</td>
        <td class="num">${pm(p.delta_l, s.delta_l, 3)}</td>
        <td class="num">${pm(p.alpha, s.alpha, 3)}</td>
        <td class="num">${pm(p.C1, s.C1, 0)}</td>
        <td class="num">${pm(p.C2, s.C2, 2)}</td>
        <td class="num">${e.Ea_kJ.toFixed(1)}</td>
        <td class="num">${e.r2.toFixed(4)}</td>
        <td class="num">${e.rmse_mV.toFixed(1)}</td>
      </tr>`;
    })
    .join("");
  $("params-note").textContent =
    `Fitted with aec-modelling ${DATA.package_version} when this site was built (${DATA.generated}). ` +
    "± is one standard error. de Groot 2022 combines the pressure and temperature series of the same cell.";
}

function drawWarnings(curves) {
  const msgs = [];
  const seen = new Set();
  for (const c of curves) {
    const e = c.e;
    const T = c.T - KELVIN;
    if ((T < e.T_min - KELVIN - 5 || T > e.T_max - KELVIN + 5) && !seen.has(e.id)) {
      seen.add(e.id);
      msgs.push(`${e.label} was measured at ${fmtC(e.T_min)}–${fmtC(e.T_max)} °C`);
    }
  }
  const warn = $("warn");
  warn.hidden = !msgs.length;
  if (msgs.length) {
    warn.textContent = `${msgs.join("; ")}. Curves outside that range are extrapolated in temperature.`;
  }
}

function syncControls() {
  const sweep = state.mode !== "electrolyzers";
  for (const v of ["T", "w", "P"]) {
    const wrap = document.querySelector(`.slider[data-var="${v}"]`);
    const swept = state.mode === v;
    const own = state.own && v !== "T";
    wrap.classList.toggle("is-swept", swept || own);
    $(`in-${v}`).disabled = swept || own;
  }
  const s = SWEEPS[state.mode];
  const sweptText = s ? `swept ${s.fmt(s.values[0])} to ${s.fmt(s.values.at(-1))}` : "";
  const ownText = "each test's own";

  $("out-T").textContent = state.mode === "T" ? sweptText : `${state.T} °C`;
  if (state.mode === "w") $("out-w").textContent = sweptText;
  else if (state.own) $("out-w").textContent = ownText;
  else $("out-w").innerHTML = `${state.w} wt% <small>${molarity(state.T + KELVIN, state.w / 100).toFixed(1)} mol/L</small>`;
  if (state.mode === "P") $("out-P").textContent = sweptText;
  else if (state.own) $("out-P").textContent = ownText;
  else $("out-P").textContent = `${state.P} bar`;

  $("list-legend").textContent = sweep ? "Electrolyser" : "Electrolysers";
}

function renderList() {
  const multi = state.mode === "electrolyzers";
  if (!multi && state.selected.size !== 1) {
    const first = [...state.selected][0] ?? DATA.electrolyzers[0].id;
    state.selected = new Set([first]);
  }
  $("elist").innerHTML = DATA.electrolyzers
    .map((e) => {
      const checked = state.selected.has(e.id) ? "checked" : "";
      return `<label class="eitem" style="--c:${E_COLOURS[e.id]}">
        <input type="${multi ? "checkbox" : "radio"}" name="elist" value="${e.id}" ${checked}>
        <b>${e.label}</b><small>${e.description}</small>
      </label>`;
    })
    .join("");
}

function update() {
  syncControls();
  const curves = buildCurves();
  drawChart(curves, visiblePoints(curves));
  drawBreakdown(curves);
  drawWarnings(curves);
  drawParams();
  state.curves = curves;
}

function downloadCsv() {
  const curves = state.curves || [];
  if (!curves.length) return;
  const head = ["j_mA_cm2", ...curves.map((c) => `"V ${c.e.label} ${fmtC(c.T)}C ${+c.P.toFixed(2)}bar ${Math.round(c.w * 100)}wt%"`)];
  const lines = [head.join(",")];
  for (let j = J_MIN; j <= J_MAX; j += 10) {
    lines.push([j, ...curves.map((c) => contributions(j, c.T, c.P, c.w, c.e.params).cell.toFixed(5))].join(","));
  }
  const blob = new Blob([lines.join("\n")], { type: "text/csv" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "aec_polarisation_curves.csv";
  a.click();
  URL.revokeObjectURL(a.href);
}

async function initDemo() {
  try {
    const res = await fetch("data/electrolyzers.json");
    if (!res.ok) throw new Error(res.statusText);
    DATA = await res.json();
  } catch {
    $("elist").innerHTML =
      '<p class="warn">The fitted parameters did not load. Build the site with <code>python scripts/build_site.py</code> and serve the <code>_site</code> folder over HTTP.</p>';
    return;
  }
  state.selected = new Set(DATA.electrolyzers.map((e) => e.id));

  const form = $("controls");
  form.addEventListener("change", (ev) => {
    const t = ev.target;
    if (t.name === "mode") {
      state.mode = t.value;
      renderList();
    } else if (t.name === "elist") {
      if (state.mode === "electrolyzers") {
        t.checked ? state.selected.add(t.value) : state.selected.delete(t.value);
      } else {
        state.selected = new Set([t.value]);
      }
    } else if (t.id === "own") {
      state.own = t.checked;
    } else if (t.id === "points") {
      state.points = t.checked;
    }
    update();
  });
  for (const v of ["T", "w", "P"]) {
    $(`in-${v}`).addEventListener("input", (ev) => {
      state[v] = Number(ev.target.value);
      update();
    });
  }
  $("in-j").addEventListener("input", (ev) => {
    state.j = Number(ev.target.value);
    moveCursor();
    drawBreakdown(state.curves);
  });

  const svg = $("chart");
  svg.addEventListener("pointermove", (ev) => {
    if (!scale) return;
    const pt = svg.createSVGPoint();
    pt.x = ev.clientX; pt.y = ev.clientY;
    const p = pt.matrixTransform(svg.getScreenCTM().inverse());
    if (p.x < G.x0 || p.x > G.x1 || p.y < G.y1 || p.y > G.y0) return;
    const j = Math.min(J_MAX, Math.max(J_MIN, Math.round(scale.inv(p.x) / 10) * 10));
    if (j === state.j) return;
    state.j = j;
    $("in-j").value = j;
    moveCursor();
    drawBreakdown(state.curves);
  });
  $("csv").addEventListener("click", downloadCsv);

  renderList();
  update();
}

// ---------------------------------------------------------------- start
function start() {
  typeset();
  initCopy();
  initStack3D(
    document.getElementById("stack3d"),
    document.getElementById("stack3d-replay"),
    document.getElementById("stack3d-caption"),
    {
      zoomIn: document.getElementById("stack3d-zoom-in"),
      zoomOut: document.getElementById("stack3d-zoom-out"),
    },
  );
  initFlow();
  initDemo();
  initUnivpm();
}

if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
else start();
