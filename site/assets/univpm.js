// Interactive UNIVPM rooftop NaOH electrolyser validation section:
// wires the 3D lab controls + 14-component legend + polarisation & time-series SVG plots.

import { initLab3D, LAB_CARRIERS, LAB_COMPONENTS } from "./lab3d.js";
import { renderComponentInspector } from "./lab_inspector.js";

const NS = "http://www.w3.org/2000/svg";
const COLD = "#3b6fb6";
const HOT = "#b8402c";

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

function hexToRgb(h) {
  const n = parseInt(h.slice(1), 16);
  return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
}

function mixColor(a, b, t) {
  const u = Math.max(0, Math.min(1, t));
  const [r1, g1, b1] = hexToRgb(a);
  const [r2, g2, b2] = hexToRgb(b);
  const c = (x, y) => Math.round(x + (y - x) * u).toString(16).padStart(2, "0");
  return `#${c(r1, r2)}${c(g1, g2)}${c(b1, b2)}`;
}

function tempColor(tC) {
  return mixColor(COLD, HOT, (tC - 32) / (56 - 32));
}

function initLabPanel() {
  const canvas = document.getElementById("lab3d");
  if (!canvas) return;

  const infoBox = document.getElementById("lab-info");
  const inspectorEl = document.getElementById("lab-inspector");
  const listEl = document.getElementById("lab-comp-list");
  let selectedId = null;
  let cleanupInspector = () => {};
  let api = null;

  const selectComp = (id) => {
    selectedId = id;
    if (api) api.setHighlight(id);
    if (listEl) {
      for (const btn of listEl.querySelectorAll("[data-comp]")) {
        btn.classList.toggle("is-active", Number(btn.dataset.comp) === id);
      }
    }
    cleanupInspector();
    cleanupInspector = renderComponentInspector(
      inspectorEl,
      id,
      (nextId) => selectComp(nextId),
      () => selectComp(null),
    );
    if (!infoBox) return;
    if (!id) {
      infoBox.innerHTML =
        "Drag to orbit, scroll or use <b>+ / −</b> to zoom (Shift+drag to pan), or click any numbered badge (<b>1–14</b>) for a detailed cutaway &amp; engineering explanation (try <b>5</b>, <b>7</b>, or <b>12</b>).";
      return;
    }
    const comp = LAB_COMPONENTS.find((c) => c.id === id);
    if (comp) {
      infoBox.innerHTML = `Selected <b>${comp.id}. ${comp.name}</b> — see detailed view below.`;
    }
  };

  const zoomOutBtn = document.getElementById("lab-zoom-out");
  const zoomInBtn = document.getElementById("lab-zoom-in");
  const zoomResetBtn = document.getElementById("lab-zoom-reset");

  api = initLab3D(canvas, {
    onSelect: selectComp,
    onZoom: (z) => {
      if (zoomResetBtn) zoomResetBtn.textContent = `${Math.round(z * 100)}%`;
    },
  });
  if (!api) return;

  if (zoomInBtn) zoomInBtn.addEventListener("click", () => api.zoomBy(1.22));
  if (zoomOutBtn) zoomOutBtn.addEventListener("click", () => api.zoomBy(1 / 1.22));
  if (zoomResetBtn) zoomResetBtn.addEventListener("click", () => api.resetZoom());

  // Camera view preset buttons
  for (const btn of document.querySelectorAll("[data-lab-view]")) {
    btn.addEventListener("click", () => {
      for (const b of document.querySelectorAll("[data-lab-view]")) {
        b.classList.toggle("is-active", b === btn);
      }
      api.setView(btn.dataset.labView);
    });
  }

  // Carrier route filter buttons
  const carrierBar = document.getElementById("lab-carriers");
  if (carrierBar) {
    const allBtn = `<button type="button" class="pill is-active" data-carrier="all">All routes</button>`;
    const btns = LAB_CARRIERS.map(
      (c) =>
        `<button type="button" class="pill" data-carrier="${c.id}" title="${c.detail}"><span class="dot" style="background:${c.color}"></span>${c.label}</button>`,
    ).join("");
    carrierBar.innerHTML = allBtn + btns;
    carrierBar.addEventListener("click", (ev) => {
      const btn = ev.target.closest("[data-carrier]");
      if (!btn) return;
      for (const b of carrierBar.querySelectorAll("[data-carrier]")) {
        b.classList.toggle("is-active", b === btn);
      }
      api.setCarrier(btn.dataset.carrier);
    });
  }

  const badgeToggle = document.getElementById("lab-badges");
  if (badgeToggle) {
    badgeToggle.addEventListener("change", () => api.setBadges(badgeToggle.checked));
  }

  // Interactive 14-component legend grid
  if (listEl) {
    listEl.innerHTML = LAB_COMPONENTS.map(
      (c) =>
        `<button type="button" class="comp-item" data-comp="${c.id}"><span class="comp-num">${c.id}</span><span><b>${c.name}</b><small>${c.detail}</small></span></button>`,
    ).join("");
    listEl.addEventListener("click", (ev) => {
      const btn = ev.target.closest("[data-comp]");
      if (!btn) return;
      const id = Number(btn.dataset.comp);
      const next = selectedId === id ? null : id;
      selectComp(next);
    });
  }

  selectComp(null);
}

function drawPolarisationChart(svg, data, mode) {
  for (const n of [...svg.children]) if (!["title", "desc"].includes(n.tagName)) n.remove();

  const W = 540, H = 360, l = 58, r = 24, t = 22, b = 48;
  const x0 = l, x1 = W - r, y0 = H - b, y1 = t;
  const jMax = 135, vMin = 1.3, vMax = 2.8;
  const x = (j) => x0 + (j / jMax) * (x1 - x0);
  const y = (v) => y0 - ((v - vMin) / (vMax - vMin)) * (y0 - y1);

  // Grid & axes
  const g = el("g", {}, svg);
  for (let j = 0; j <= 120; j += 20) {
    el("line", { x1: x(j), x2: x(j), y1: y1, y2: y0, class: "grid" }, g);
    text(g, x(j), y0 + 18, String(j), { "text-anchor": "middle", class: "tick" });
  }
  for (let v = 1.4; v <= 2.81; v += 0.2) {
    el("line", { x1: x0, x2: x1, y1: y(v), y2: y(v), class: "grid" }, g);
    text(g, x0 - 8, y(v) + 4, v.toFixed(1), { "text-anchor": "end", class: "tick" });
  }
  el("path", { d: `M${x0} ${y1} V${y0} H${x1}`, class: "axis" }, svg);
  text(svg, (x0 + x1) / 2, H - 10, "Current density j [mA/cm²] (Faraday)", { "text-anchor": "middle" });
  text(svg, 16, (y0 + y1) / 2, "Per-cell voltage V [V]", {
    "text-anchor": "middle",
    transform: `rotate(-90 16 ${(y0 + y1) / 2})`,
  });

  // Fitted model curves
  const drawCurves = (reg, dashed) => {
    for (const c of reg.curves) {
      const col = tempColor(c.T_C);
      const d =
        "M" +
        c.j.map((jv, i) => `${x(jv).toFixed(1)},${y(c.V[i]).toFixed(1)}`).join("L");
      el(
        "path",
        {
          d,
          fill: "none",
          stroke: col,
          "stroke-width": 2.2,
          "stroke-dasharray": dashed ? "6 4" : "",
        },
        svg,
      );
      const lastJ = c.j[c.j.length - 1];
      const lastV = c.V[c.V.length - 1];
      text(svg, x(lastJ) - 4, y(lastV) - 6, `${c.T_C} °C`, {
        "text-anchor": "end",
        fill: col,
        "font-size": 11,
        "font-weight": 600,
      });
    }
  };

  if (mode === "both" || mode === "warmup") drawCurves(data.regimes.warmup, false);
  if (mode === "both" || mode === "steady") drawCurves(data.regimes.steady, true);

  // Measured points
  for (const pt of data.points) {
    if (mode === "warmup" && pt.regime !== "warmup") continue;
    if (mode === "steady" && pt.regime === "warmup") continue;

    const col = tempColor(pt.T_C);
    const isTransient = pt.regime === "transient";
    const circ = el(
      "circle",
      {
        cx: x(pt.j).toFixed(1),
        cy: y(pt.V).toFixed(1),
        r: isTransient ? 4.2 : 3.2,
        fill: isTransient ? "none" : col,
        stroke: isTransient ? "#4a5a60" : "#fbfcfb",
        "stroke-width": isTransient ? 1.5 : 0.8,
        "fill-opacity": 0.82,
      },
      svg,
    );
    const ti = el("title", {}, circ);
    const predTxt = pt.V_pred != null ? ` | model ${pt.V_pred.toFixed(3)} V` : "";
    ti.textContent = `${pt.time_str} (${pt.regime}): ${pt.j.toFixed(1)} mA/cm², ${pt.V.toFixed(3)} V at ${pt.T_C.toFixed(0)} °C, ${pt.P.toFixed(1)} bar${predTxt}`;
  }
}

function drawTimeSeriesChart(svg, data) {
  for (const n of [...svg.children]) if (!["title", "desc"].includes(n.tagName)) n.remove();

  const W = 540, H = 360, l = 58, r = 52, t = 22, b = 48;
  const x0 = l, x1 = W - r, y0 = H - b, y1 = t;
  const tMax = Math.max(...data.points.map((p) => p.t_min));
  const vMin = 1.3, vMax = 2.8;
  const tMinC = 30, tMaxC = 60;

  const x = (m) => x0 + (m / tMax) * (x1 - x0);
  const yV = (v) => y0 - ((v - vMin) / (vMax - vMin)) * (y0 - y1);
  const yT = (tc) => y0 - ((tc - tMinC) / (tMaxC - tMinC)) * (y0 - y1);

  // Shaded pause window (16:06 -> 16:20, t_min 78 -> 92)
  el(
    "rect",
    {
      x: x(78).toFixed(1),
      y: y1,
      width: (x(92) - x(78)).toFixed(1),
      height: y0 - y1,
      fill: "rgba(38, 50, 56, 0.06)",
    },
    svg,
  );
  text(svg, (x(78) + x(92)) / 2, y1 + 14, "pause", {
    "text-anchor": "middle",
    class: "tick",
    "font-size": 10,
  });

  // Grid & dual Y axes (left: V_cell, right: Stack T)
  const g = el("g", {}, svg);
  for (let m = 0; m <= tMax; m += 60) {
    el("line", { x1: x(m), x2: x(m), y1: y1, y2: y0, class: "grid" }, g);
    const hh = 14 + Math.floor((48 + m) / 60);
    const mm = (48 + m) % 60;
    text(g, x(m), y0 + 18, `${String(hh).padStart(2, "0")}:${String(mm).padStart(2, "0")}`, {
      "text-anchor": "middle",
      class: "tick",
    });
  }
  for (let v = 1.4; v <= 2.81; v += 0.2) {
    el("line", { x1: x0, x2: x1, y1: yV(v), y2: yV(v), class: "grid" }, g);
    text(g, x0 - 8, yV(v) + 4, v.toFixed(1), { "text-anchor": "end", class: "tick" });
  }
  for (let tc = 30; tc <= 60; tc += 10) {
    text(g, x1 + 8, yT(tc) + 4, `${tc}°`, { "text-anchor": "start", class: "tick", fill: "#b8402c" });
  }
  el("path", { d: `M${x0} ${y1} V${y0} H${x1} V${y1}`, class: "axis" }, svg);
  text(svg, (x0 + x1) / 2, H - 10, "Field log time (22 June 2023, 1-min SCADA)", {
    "text-anchor": "middle",
  });
  text(svg, 16, (y0 + y1) / 2, "Per-cell voltage V [V]", {
    "text-anchor": "middle",
    transform: `rotate(-90 16 ${(y0 + y1) / 2})`,
  });
  text(svg, W - 12, (y0 + y1) / 2, "Stack temp. [°C]", {
    "text-anchor": "middle",
    fill: "#b8402c",
    transform: `rotate(90 ${W - 12} ${(y0 + y1) / 2})`,
  });

  // Stack temperature polyline (warm terracotta)
  const tPath =
    "M" +
    data.points.map((p) => `${x(p.t_min).toFixed(1)},${yT(p.T_C).toFixed(1)}`).join("L");
  el("path", { d: tPath, fill: "none", stroke: "#b8402c", "stroke-width": 1.6, opacity: 0.75 }, svg);

  // Model predicted voltage polyline (split across the 14-min pause)
  const segments = [
    data.points.filter((p) => p.regime === "warmup"),
    data.points.filter((p) => p.regime === "steady"),
  ];
  for (const seg of segments) {
    if (!seg.length) continue;
    const d =
      "M" +
      seg.map((p) => `${x(p.t_min).toFixed(1)},${yV(p.V_pred).toFixed(1)}`).join("L");
    el("path", { d, fill: "none", stroke: "#2f5d8a", "stroke-width": 2.1 }, svg);
  }

  // Measured voltage dots
  for (const p of data.points) {
    const c = el(
      "circle",
      {
        cx: x(p.t_min).toFixed(1),
        cy: yV(p.V).toFixed(1),
        r: 2.3,
        fill: p.regime === "transient" ? "#999" : "#263238",
        "fill-opacity": 0.75,
      },
      svg,
    );
    const ti = el("title", {}, c);
    ti.textContent = `${p.time_str}: measured ${p.V.toFixed(3)} V, model ${p.V_pred.toFixed(3)} V (T = ${p.T_C.toFixed(0)} °C, j = ${p.j.toFixed(0)} mA/cm²)`;
  }
}

function renderMetricsTable(data) {
  const tbody = document.querySelector("#univpm-metrics tbody");
  if (!tbody) return;
  const rows = [
    { label: "Warm-up ramp (14:48–16:06)", reg: data.regimes.warmup },
    { label: "Stabilised phase (16:20–18:53)", reg: data.regimes.steady },
  ];
  tbody.innerHTML = rows
    .map(
      ({ label, reg }) => `<tr>
      <td><b>${label}</b></td>
      <td class="num">${reg.n}</td>
      <td>${reg.T_min_C.toFixed(0)}–${reg.T_max_C.toFixed(0)} °C</td>
      <td>${reg.P_min.toFixed(1)}–${reg.P_max.toFixed(1)} bar</td>
      <td class="num">${reg.r2.toFixed(3)}</td>
      <td class="num">${reg.rmse_mV.toFixed(1)}</td>
      <td class="num">${reg.mape_pct.toFixed(2)}%</td>
    </tr>`,
    )
    .join("");
}

export async function initUnivpm() {
  initLabPanel();

  const polSvg = document.getElementById("univpm-pol");
  const tsSvg = document.getElementById("univpm-ts");
  if (!polSvg || !tsSvg) return;

  let data;
  try {
    const res = await fetch("data/univpm.json");
    if (!res.ok) throw new Error(res.statusText);
    data = await res.json();
  } catch {
    return;
  }

  let mode = "both";
  drawPolarisationChart(polSvg, data, mode);
  drawTimeSeriesChart(tsSvg, data);
  renderMetricsTable(data);

  for (const btn of document.querySelectorAll("[data-univpm-mode]")) {
    btn.addEventListener("click", () => {
      mode = btn.dataset.univpmMode;
      for (const b of document.querySelectorAll("[data-univpm-mode]")) {
        b.classList.toggle("is-active", b === btn);
      }
      drawPolarisationChart(polSvg, data, mode);
    });
  }
}
