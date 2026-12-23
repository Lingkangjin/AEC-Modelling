// Detailed interactive inspector for the UNIVPM Hydrogen Lab components.
// Features purely illustrative 3D cutaways for:
//   - Component 5  (Alkaline Electrolyser: illustrative twin cylindrical AEL stacks + auxiliaries)
//   - Component 12 (Metal Hydride tank: illustrative 3D half-cutaway + generic PCT isotherm)
// plus high-level engineering descriptions for all 14 components.

const INK = "#263238";

function rotY(p, a) {
  const c = Math.cos(a), s = Math.sin(a);
  return [p[0] * c + p[2] * s, p[1], -p[0] * s + p[2] * c];
}
function rotX(p, a) {
  const c = Math.cos(a), s = Math.sin(a);
  return [p[0], p[1] * c - p[2] * s, p[1] * s + p[2] * c];
}
function sub3(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
function cross3(a, b) {
  return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
}
function norm3(v) { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / l, v[1] / l, v[2] / l]; }
function dot3(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
function shadeHex(hex, f) {
  const n = parseInt(hex.slice(1), 16);
  const cl = (v) => Math.max(0, Math.min(255, Math.round(v)));
  return `rgb(${cl(((n >> 16) & 255) * f)},${cl(((n >> 8) & 255) * f)},${cl((n & 255) * f)})`;
}

// Detailed engineering descriptions for all 14 lab components
export const COMPONENT_DETAILS = {
  1: {
    title: "1. Main Electrical Cabinet",
    subtitle: "Grid interface & safety switchgear",
    specs: ["AC grid connection", "Main protection & interlocks"],
    body: "Distributes grid AC power to the test shelter and provides electrical protection and safety interlocks for the electrolyser and balance-of-plant equipment.",
    related: [4, 5, 8],
  },
  2: {
    title: "2. Feed Water Tank",
    subtitle: "Demineralised water buffer",
    specs: ["Demineralised water storage", "Level monitoring"],
    body: "Stores demineralised make-up water to replenish water consumed during alkaline electrolysis.",
    related: [3, 5],
  },
  3: {
    title: "3. Water Demineralisation Unit",
    subtitle: "Feed water purification",
    specs: ["Low-conductivity feed water", "Protects electrodes & separators"],
    body: "Purifies feed water before electrolysis to prevent mineral scaling on the electrodes and maintain electrolyte quality.",
    related: [2, 5],
  },
  4: {
    title: "4. Electrolyser Rectifier",
    subtitle: "AC/DC power supply",
    specs: ["AC grid → regulated DC", "Current-controlled operation"],
    body: "Converts AC power into controlled DC current for the alkaline electrolyser stacks, setting the operating current density and hydrogen production rate.",
    related: [1, 5],
  },
  5: {
    title: "5. Alkaline Electrolyser (NaOH) — Illustrative View",
    subtitle: "Commercial 23 kW NaOH alkaline electrolyser (160 cells, 450 cm²)",
    specs: ["2× cylindrical AEL stacks (illustrative)", "160 cells, 450 cm² active area", "NaOH electrolyte, 1–5.5 bar"],
    body: "Commercial NaOH-based alkaline water electrolyser logged during the 22 June 2023 field campaign. The open-cabinet illustration below shows a generic twin-stack cylindrical AEL arrangement with internal auxiliaries.",
    visual: "g6",
    related: [4, 2, 7],
  },
  6: {
    title: "6. Cooling Chiller",
    subtitle: "Active cooling for hydrogen purification",
    specs: ["Active heat rejection", "Supports moisture condensation"],
    body: "Provides active cooling to the hydrogen purification stage. Because drying and purifying moist hydrogen is exothermic and lowering the dew point requires chilling, external cooling is needed to reach high hydrogen quality.",
    related: [7, 5],
  },
  7: {
    title: "7. Hydrogen Purification & Drying Unit",
    subtitle: "Moisture removal and hydrogen polishing",
    specs: ["Multi-vessel drying & condensation", "Exothermic purification → cooled by Chiller (6)", "Prepares H₂ for storage & PEM FC"],
    body: "Hydrogen leaving an alkaline electrolyser is saturated with water vapour and trace oxygen. Purification increases hydrogen quality by drying moisture and removing trace impurities; because the process is exothermic and relies on condensation, it requires active cooling from the chiller (6).",
    related: [5, 6, 11],
  },
  8: {
    title: "8. Storage Control Cabinet",
    subtitle: "Monitoring & control for hydrogen storage",
    specs: ["Storage instrumentation", "Safety interlocks"],
    body: "Monitors and controls the downstream hydrogen compression and storage section.",
    related: [10, 11, 12],
  },
  9: {
    title: "9. Hydrogen Buffer Tank",
    subtitle: "Intermediate low-pressure buffer",
    specs: ["Low-pressure buffer vessel", "Smooths compressor intake"],
    body: "Provides intermediate gas volume between the purification unit and the hydrogen compressor to stabilise pressure.",
    related: [7, 10, 11],
  },
  10: {
    title: "10. Hydrogen Booster / Compressor",
    subtitle: "Pneumatic hydrogen compression",
    specs: ["Raises H₂ pressure for storage", "Required to charge Metal Hydrides (12)"],
    body: "Compresses purified hydrogen from electrolyser outlet pressure up to the higher pressure needed to drive hydrogen absorption into the metal hydride storage tanks (12).",
    related: [9, 12, 11],
  },
  11: {
    title: "11. Hydrogen Distribution Manifold",
    subtitle: "Gas distribution node",
    specs: ["Connects purification, storage & fuel cell"],
    body: "Distributes purified hydrogen between the compression/storage branch and the downstream PEM fuel cell.",
    related: [7, 9, 12, 13],
  },
  12: {
    title: "12. Metal Hydride Hydrogen Storage",
    subtitle: "Solid-state reversible H₂ storage",
    specs: ["Alloy pellet bed (MHₓ)", "Higher pressure needed to absorb (Booster 10)", "Exothermic absorption / endothermic release"],
    body: "Stores hydrogen reversibly in a packed bed of metal-alloy hydride pellets (MHₓ) bathed in H₂ gas. As illustrated in the generic Pressure–Composition–Temperature (PCT) diagram, rapid absorption into the alloy requires exceeding the absorption plateau pressure—explaining why a hydrogen compressor (10) is needed downstream of a low-pressure electrolyser—while thermal management handles the heat of absorption and desorption.",
    visual: "mh",
    related: [10, 11, 13],
  },
  13: {
    title: "13. PEM Fuel Cell (1 kW)",
    subtitle: "Hydrogen-to-power conversion",
    specs: ["Rated power: 1 kW", "Operates on purified dry H₂"],
    body: "Converts purified hydrogen back into DC electricity to demonstrate full power-to-hydrogen-to-power operation.",
    related: [11, 12, 14],
  },
  14: {
    title: "14. Controllable Electronic Load (1 kW)",
    subtitle: "Programmable DC load",
    specs: ["Capacity: 1 kW", "Current-controlled testing"],
    body: "Applies controlled electrical loads to the PEM fuel cell during dynamic discharge tests.",
    related: [13],
  },
};

// =========================================================================
// 1. Live 3D Metal Hydride Half-Cutaway Model (faithful to uploaded schematic)
// =========================================================================
function initMH3D(canvas) {
  const ctx = canvas.getContext("2d");
  if (!ctx) return () => {};
  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  let yaw = 0.28;
  let t = 0;
  let rafId = 0;
  let alive = true;
  let dragging = false;
  let lastX = 0;

  // Pre-build 3D packed bed of MHx alloy spheres filling the right half (x >= 0) of the cylinder
  const spheres = [];
  const layers = 11;
  const rCyl = 0.62;
  const rPel = 0.088;
  for (let ly = 0; ly < layers; ly++) {
    const y = -0.82 + ly * 0.165;
    // Pack concentric rings inside the right cutaway semicircle (angle -pi/2 .. +pi/2)
    const rings = [
      { rad: 0.11, n: 2 },
      { rad: 0.30, n: 5 },
      { rad: 0.49, n: 8 },
    ];
    for (const rg of rings) {
      for (let i = 0; i < rg.n; i++) {
        const a = -Math.PI * 0.44 + (i / Math.max(1, rg.n - 1)) * Math.PI * 0.88 + (ly % 2 ? 0.06 : -0.06);
        const x = rg.rad * Math.cos(a);
        const z = rg.rad * Math.sin(a);
        if (x >= 0.02) spheres.push([x, y, z]);
      }
    }
  }

  function draw() {
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = Math.max(1, Math.round(rect.width * dpr));
    const H = Math.max(1, Math.round(rect.height * dpr));
    if (canvas.width !== W || canvas.height !== H) {
      canvas.width = W;
      canvas.height = H;
    }
    ctx.clearRect(0, 0, W, H);

    const scale = Math.min(W, H) * 0.31;
    const camDist = 6.5;
    const cx = W * 0.46;
    const cy = H * 0.56;
    const pitch = 0.22;
    const light = norm3([-0.45, 0.65, 0.8]);

    const xform = (p) => rotX(rotY(p, yaw), pitch);
    const proj = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * scale * f, cy - p[1] * scale * f, f];
    };

    const drawQuad = (pts3, color, strokeCol = INK, lw = 1.0) => {
      const rp = pts3.map(xform);
      const n = norm3(cross3(sub3(rp[1], rp[0]), sub3(rp[2], rp[0])));
      const m = rp.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], [0, 0, 0]).map((v) => v / rp.length);
      if (dot3(n, [-m[0], -m[1], camDist - m[2]]) <= 0) return;
      const sh = 0.65 + 0.38 * Math.max(0, dot3(n, light));
      const p2 = rp.map(proj);
      ctx.beginPath();
      ctx.moveTo(p2[0][0], p2[0][1]);
      for (let i = 1; i < p2.length; i++) ctx.lineTo(p2[i][0], p2[i][1]);
      ctx.closePath();
      ctx.fillStyle = shadeHex(color, sh);
      ctx.fill();
      if (strokeCol) {
        ctx.strokeStyle = strokeCol;
        ctx.lineWidth = lw * dpr;
        ctx.stroke();
      }
    };

    // Build cylinder back/exterior half (angles pi/2 .. 3*pi/2 + back wall of cutaway)
    const segs = 24;
    const yBot = -0.96, yTop = 0.92;
    const quads = [];

    // Full shell segments except front-right cutaway window (angle in [-0.45*pi, +0.42*pi] with x > 0 and z > -0.15)
    for (let i = 0; i < segs; i++) {
      const a0 = (i / segs) * Math.PI * 2;
      const a1 = ((i + 1) / segs) * Math.PI * 2;
      const midA = (a0 + a1) * 0.5;
      const isCutaway = Math.cos(midA) > 0.05 && Math.sin(midA) > -0.05;
      if (isCutaway) continue;

      const x0 = rCyl * Math.cos(a0), z0 = rCyl * Math.sin(a0);
      const x1 = rCyl * Math.cos(a1), z1 = rCyl * Math.sin(a1);
      const pts = [[x1, yBot, z1], [x0, yBot, z0], [x0, yTop, z0], [x1, yTop, z1]];
      const c = xform([(x0 + x1) * 0.5, 0, (z0 + z1) * 0.5]);
      quads.push({ z: c[2], pts, color: "#cfd4d4", stroke: "rgba(38,50,56,0.35)", lw: 0.7 });
    }

    // Green H2 gas background inside the cutaway cavity (subtle pulsing green glow!)
    const h2Glow = 0.85 + 0.15 * Math.sin(t * 2.4);
    const backWallPts = [[0.0, yBot + 0.04, 0.0], [rCyl * 0.94, yBot + 0.04, 0.0], [rCyl * 0.94, yTop - 0.02, 0.0], [0.0, yTop - 0.02, 0.0]];
    const bwC = xform([rCyl * 0.45, 0, 0]);
    quads.push({ z: bwC[2] - 0.05, pts: backWallPts, color: h2Glow > 0.92 ? "#c7e0a8" : "#bed89e", stroke: "#5c7d3c", lw: 1.0, force: true });

    // Red domed shoulder (top hemisphere rings)
    const domeRings = 4;
    for (let r = 0; r < domeRings; r++) {
      const phi0 = (r / domeRings) * (Math.PI * 0.46);
      const phi1 = ((r + 1) / domeRings) * (Math.PI * 0.46);
      const yr0 = yTop + 0.34 * Math.sin(phi0), rad0 = rCyl * Math.cos(phi0);
      const yr1 = yTop + 0.34 * Math.sin(phi1), rad1 = rCyl * Math.cos(phi1);
      for (let i = 0; i < 18; i++) {
        const a0 = (i / 18) * Math.PI * 2;
        const a1 = ((i + 1) / 18) * Math.PI * 2;
        const pts = [
          [rad0 * Math.cos(a1), yr0, rad0 * Math.sin(a1)],
          [rad0 * Math.cos(a0), yr0, rad0 * Math.sin(a0)],
          [rad1 * Math.cos(a0), yr1, rad1 * Math.sin(a0)],
          [rad1 * Math.cos(a1), yr1, rad1 * Math.sin(a1)],
        ];
        const mid = pts.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], [0, 0, 0]).map((v) => v / 4);
        quads.push({ z: xform(mid)[2], pts, color: "#b81d18", stroke: "rgba(38,50,56,0.28)", lw: 0.6 });
      }
    }

    // Dark charcoal protective valve collar at the top (y = 1.24 .. 1.62)
    for (let i = 0; i < 14; i++) {
      const a0 = (i / 14) * Math.PI * 2;
      const a1 = ((i + 1) / 14) * Math.PI * 2;
      const rB = 0.25, rT = 0.29;
      const pts = [
        [rB * Math.cos(a1), 1.22, rB * Math.sin(a1)],
        [rB * Math.cos(a0), 1.22, rB * Math.sin(a0)],
        [rT * Math.cos(a0), 1.60, rT * Math.sin(a0)],
        [rT * Math.cos(a1), 1.60, rT * Math.sin(a1)],
      ];
      const mid = pts.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], [0, 0, 0]).map((v) => v / 4);
      quads.push({ z: xform(mid)[2], pts, color: "#363b3d", stroke: "rgba(0,0,0,0.35)", lw: 0.6 });
    }

    // Add all MHx spherical alloy pellets into the same depth-sorted draw list
    const items = quads.map((q) => ({ kind: "quad", ...q }));
    for (const sp of spheres) {
      const rp = xform(sp);
      items.push({ kind: "sphere", z: rp[2], rp });
    }
    // Brass hex inlet/outlet port on the front of the valve collar
    const portPos = xform([0, 1.42, 0.28]);
    items.push({ kind: "port", z: portPos[2] + 0.05, rp: portPos });

    items.sort((a, b) => a.z - b.z);

    for (const it of items) {
      if (it.kind === "quad") {
        if (it.force) {
          const p2 = it.pts.map((p) => proj(xform(p)));
          ctx.beginPath();
          ctx.moveTo(p2[0][0], p2[0][1]);
          for (let i = 1; i < p2.length; i++) ctx.lineTo(p2[i][0], p2[i][1]);
          ctx.closePath();
          ctx.fillStyle = it.color;
          ctx.fill();
          ctx.strokeStyle = it.stroke;
          ctx.lineWidth = it.lw * dpr;
          ctx.stroke();
        } else {
          drawQuad(it.pts, it.color, it.stroke, it.lw);
        }
      } else if (it.kind === "sphere") {
        const [sx, sy, f] = proj(it.rp);
        const rad = rPel * scale * f;
        const g = ctx.createRadialGradient(sx - rad * 0.3, sy - rad * 0.3, rad * 0.1, sx, sy, rad);
        g.addColorStop(0, "#d7dddd");
        g.addColorStop(0.7, "#9ea8aa");
        g.addColorStop(1, "#6f7a7d");
        ctx.beginPath();
        ctx.arc(sx, sy, rad, 0, Math.PI * 2);
        ctx.fillStyle = g;
        ctx.fill();
        ctx.strokeStyle = "rgba(38,50,56,0.55)";
        ctx.lineWidth = 0.8 * dpr;
        ctx.stroke();
      } else if (it.kind === "port") {
        const [sx, sy, f] = proj(it.rp);
        const r = 0.075 * scale * f;
        ctx.beginPath();
        for (let k = 0; k < 6; k++) {
          const a = (k * Math.PI) / 3;
          const x = sx + r * Math.cos(a), y = sy + r * Math.sin(a);
          k === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y);
        }
        ctx.closePath();
        ctx.fillStyle = "#c89614";
        ctx.fill();
        ctx.strokeStyle = INK;
        ctx.lineWidth = 1.2 * dpr;
        ctx.stroke();
      }
    }

    // Exterior white safety label with red stripe & red flammable diamond on left exterior face
    const lblC = xform([-0.34, 0.0, 0.56]);
    if (lblC[2] > 0) {
      const p = proj(lblC);
      const rw = 0.34 * scale * p[2], rh = 0.58 * scale * p[2];
      ctx.fillStyle = "#ffffff";
      ctx.strokeStyle = INK;
      ctx.lineWidth = 0.9 * dpr;
      ctx.fillRect(p[0] - rw * 0.5, p[1] - rh * 0.5, rw, rh);
      ctx.strokeRect(p[0] - rw * 0.5, p[1] - rh * 0.5, rw, rh);
      ctx.fillStyle = "#d9221a";
      ctx.fillRect(p[0] - rw * 0.42, p[1] - rh * 0.38, rw * 0.84, rh * 0.24);
      // Red flammable gas diamond
      const dx = p[0], dy = p[1] + rh * 0.16, dr = rw * 0.22;
      ctx.beginPath();
      ctx.moveTo(dx, dy - dr); ctx.lineTo(dx + dr, dy); ctx.lineTo(dx, dy + dr); ctx.lineTo(dx - dr, dy);
      ctx.closePath();
      ctx.fill();
      ctx.stroke();
    }

    // Crisp 3D callout labels matching the uploaded reference diagram!
    const callouts = [
      { pt: [0, 1.42, 0.28], tx: -0.78, ty: 1.62, label: "Inlet / outlet", col: "#5b8a3c" },
      { pt: [0.32, 0.82, 0.12], tx: 0.95, ty: 1.05, label: "Hydrogen (gas)", col: "#5b8a3c" },
      { pt: [0.46, 0.20, 0.22], tx: 0.95, ty: 0.28, label: "Metal hydrides (MHₓ)", col: INK },
    ];
    ctx.font = `600 ${11 * dpr}px system-ui, -apple-system, "Segoe UI", sans-serif`;
    ctx.textBaseline = "middle";
    for (const c of callouts) {
      const a = proj(xform(c.pt));
      const lx = cx + c.tx * scale;
      const ly = cy - c.ty * scale;
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]);
      ctx.lineTo(lx, ly);
      ctx.strokeStyle = c.col;
      ctx.lineWidth = 1.2 * dpr;
      ctx.stroke();
      ctx.beginPath();
      ctx.arc(a[0], a[1], 2.5 * dpr, 0, Math.PI * 2);
      ctx.fillStyle = c.col;
      ctx.fill();
      ctx.textAlign = c.tx < 0 ? "right" : "left";
      ctx.fillStyle = c.col;
      ctx.fillText(c.label, lx + (c.tx < 0 ? -4 * dpr : 4 * dpr), ly);
    }
  }

  function tick(now) {
    if (!alive) return;
    t = now / 1000;
    if (!dragging && !reduceMotion) yaw = 0.24 + Math.sin(t * 0.7) * 0.32;
    draw();
    rafId = requestAnimationFrame(tick);
  }

  canvas.addEventListener("pointerdown", (ev) => {
    dragging = true;
    lastX = ev.clientX;
    canvas.setPointerCapture(ev.pointerId);
  });
  canvas.addEventListener("pointermove", (ev) => {
    if (!dragging) return;
    yaw += (ev.clientX - lastX) * 0.012;
    lastX = ev.clientX;
    draw();
  });
  canvas.addEventListener("pointerup", () => { dragging = false; });
  canvas.addEventListener("pointercancel", () => { dragging = false; });

  draw();
  if (!reduceMotion) rafId = requestAnimationFrame(tick);

  return () => {
    alive = false;
    cancelAnimationFrame(rafId);
  };
}

// =========================================================================
// 2. Live 3D Open G6 Cabinet Cutaway (2 cylindrical AEL stacks + BoP auxiliaries)
// =========================================================================
function initG6Open3D(canvas) {
  const ctx = canvas.getContext("2d");
  if (!ctx) return () => {};
  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  let yaw = -0.32;
  let t = 0;
  let rafId = 0;
  let alive = true;
  let dragging = false;
  let lastX = 0;

  function draw() {
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = Math.max(1, Math.round(rect.width * dpr));
    const H = Math.max(1, Math.round(rect.height * dpr));
    if (canvas.width !== W || canvas.height !== H) { canvas.width = W; canvas.height = H; }
    ctx.clearRect(0, 0, W, H);

    const scale = Math.min(W, H) * 0.34;
    const camDist = 6.8;
    const cx = W * 0.52;
    const cy = H * 0.54;
    const pitch = 0.24;
    const light = norm3([-0.45, 0.7, 0.8]);

    const xform = (p) => rotX(rotY(p, yaw), pitch);
    const proj = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * scale * f, cy - p[1] * scale * f];
    };

    const drawBox = (x0, y0, z0, x1, y1, z1, color) => {
      const p = [
        [x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
        [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1],
      ];
      const faces = [
        [p[4], p[5], p[6], p[7]], [p[1], p[0], p[3], p[2]],
        [p[5], p[1], p[2], p[6]], [p[0], p[4], p[7], p[3]],
        [p[7], p[6], p[2], p[3]], [p[0], p[1], p[5], p[4]],
      ];
      for (const f of faces) {
        const rp = f.map(xform);
        const n = norm3(cross3(sub3(rp[1], rp[0]), sub3(rp[2], rp[0])));
        const m = rp.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], [0, 0, 0]).map((v) => v / 4);
        if (dot3(n, [-m[0], -m[1], camDist - m[2]]) <= 0) continue;
        const sh = 0.65 + 0.36 * Math.max(0, dot3(n, light));
        const p2 = rp.map(proj);
        ctx.beginPath();
        ctx.moveTo(p2[0][0], p2[0][1]);
        for (let i = 1; i < 4; i++) ctx.lineTo(p2[i][0], p2[i][1]);
        ctx.closePath();
        ctx.fillStyle = shadeHex(color, sh);
        ctx.fill();
        ctx.strokeStyle = INK;
        ctx.lineWidth = 1.0 * dpr;
        ctx.stroke();
      }
    };

    // Draw horizontal cylindrical AEL stack along X at (yc, zc)
    const drawMiniStack = (x0, x1, yc, zc) => {
      const nDiscs = 8;
      const dx = (x1 - x0) / nDiscs;
      const rPlate = 0.25, rCell = 0.18;
      // Back & front octagonal plates + 8 circular cells
      const drawDiskX = (xa, xb, rad, sides, col) => {
        const left = [], right = [];
        for (let i = 0; i < sides; i++) {
          const a = (i * Math.PI * 2) / sides + (sides === 8 ? Math.PI / 8 : 0);
          const y = yc + rad * Math.cos(a), z = zc + rad * Math.sin(a);
          left.push([xa, y, z]); right.push([xb, y, z]);
        }
        const faces = [
          { pts: right, cap: true },
          { pts: [...left].reverse(), cap: true },
        ];
        for (let i = 0; i < sides; i++) {
          const j = (i + 1) % sides;
          faces.push({ pts: [left[i], left[j], right[j], right[i]], cap: false });
        }
        for (const fc of faces) {
          const rp = fc.pts.map(xform);
          const n = norm3(cross3(sub3(rp[1], rp[0]), sub3(rp[2], rp[0])));
          const m = rp.reduce((a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], [0, 0, 0]).map((v) => v / rp.length);
          if (dot3(n, [-m[0], -m[1], camDist - m[2]]) <= 0) continue;
          const sh = 0.65 + 0.36 * Math.max(0, dot3(n, light));
          const p2 = rp.map(proj);
          ctx.beginPath();
          ctx.moveTo(p2[0][0], p2[0][1]);
          for (let i = 1; i < p2.length; i++) ctx.lineTo(p2[i][0], p2[i][1]);
          ctx.closePath();
          ctx.fillStyle = shadeHex(col, sh);
          ctx.fill();
          if (fc.cap || sides === 8) {
            ctx.strokeStyle = INK;
            ctx.lineWidth = 0.85 * dpr;
            ctx.stroke();
          }
        }
      };
      drawDiskX(x0 - 0.08, x0, rPlate, 8, "#d8e3cd");
      for (let k = 0; k < nDiscs; k++) {
        drawDiskX(x0 + k * dx + 0.01, x0 + (k + 1) * dx - 0.01, rCell, 14, "#f4f7f6");
      }
      drawDiskX(x1, x1 + 0.08, rPlate, 8, "#d8e3cd");
    };

    // Blue G6 cabinet shell (back, bottom, top, right wall — open front!)
    drawBox(-0.88, -1.05, -0.58, 0.88, 1.05, -0.50, "#1c62a6"); // back
    drawBox(-0.88, -1.05, -0.50, 0.88, -0.96, 0.52, "#195794"); // floor
    drawBox(0.80, -0.96, -0.50, 0.88, 1.05, 0.52, "#1e67ae");   // right side
    drawBox(-0.88, 0.96, -0.50, 0.88, 1.05, 0.52, "#2874be");   // roof

    // Swung-open white front door hinged at left edge (-0.88, 0.52)
    const openAngle = 1.95; // wide open to the left
    const doorW = 1.65;
    const dx = Math.cos(openAngle) * doorW, dz = Math.sin(openAngle) * doorW;
    const dPts = [
      [-0.88, -0.98, 0.52], [-0.88 + dx, -0.98, 0.52 + dz],
      [-0.88 + dx, 0.98, 0.52 + dz], [-0.88, 0.98, 0.52],
    ].map((p) => proj(xform(p)));
    ctx.beginPath();
    ctx.moveTo(dPts[0][0], dPts[0][1]);
    for (let i = 1; i < 4; i++) ctx.lineTo(dPts[i][0], dPts[i][1]);
    ctx.closePath();
    ctx.fillStyle = "#eef2f3";
    ctx.fill();
    ctx.strokeStyle = "#1e67ae";
    ctx.lineWidth = 2 * dpr;
    ctx.stroke();

    // Upper zone: Pressure Equilibrator + two Radiators + two horizontal Condensation Recover Tanks
    drawBox(-0.46, 0.72, -0.36, 0.46, 0.92, -0.06, "#c5ccce"); // Pressure equilibrator
    drawBox(-0.74, 0.46, -0.34, -0.22, 0.64, -0.10, "#e7ecec"); // O2 condensation recover tank
    drawBox(0.22, 0.46, -0.34, 0.74, 0.64, -0.10, "#e7ecec");   // H2 condensation recover tank

    // Mid-bay: O2 vertical separator drum (left, magenta cap), H2 vertical separator drum (right, green cap), & electrolyte cooling radiator
    drawBox(-0.74, -0.18, -0.40, -0.44, 0.42, -0.08, "#e9d4e5"); // O2 separator tank
    drawBox(0.44, -0.18, -0.40, 0.74, 0.42, -0.08, "#d5e6cf");   // H2 separator tank
    drawBox(-0.26, -0.12, -0.44, 0.26, 0.34, -0.22, "#c8d5dc");  // Electrolyte cooling radiator

    // Lower bay: two cylindrical AEL stacks side-by-side (illustrative)
    drawMiniStack(-0.68, -0.12, -0.64, 0.08);
    drawMiniStack(0.12, 0.68, -0.64, 0.08);

    // Callout annotations (illustrative layout)
    ctx.font = `600 ${10 * dpr}px system-ui, -apple-system, "Segoe UI", sans-serif`;
    ctx.textBaseline = "middle";
    const tags = [
      { pt: [0.0, 0.84, -0.06], tx: 1.05, ty: 0.88, text: "Pressure equilibrator", col: INK },
      { pt: [-0.58, 0.12, -0.08], tx: -1.04, ty: 0.22, text: "O₂ sep. & cond. rec.", col: "#9e3c8f" },
      { pt: [0.58, 0.12, -0.08], tx: 1.05, ty: 0.22, text: "H₂ sep. & cond. rec.", col: "#3c8c6e" },
      { pt: [-0.40, -0.64, 0.08], tx: -1.04, ty: -0.68, text: "AEL Stack 1", col: INK },
      { pt: [0.40, -0.64, 0.08], tx: 1.05, ty: -0.68, text: "AEL Stack 2", col: INK },
    ];
    for (const tg of tags) {
      const a = proj(xform(tg.pt));
      const lx = cx + tg.tx * scale;
      const ly = cy - tg.ty * scale;
      ctx.beginPath();
      ctx.moveTo(a[0], a[1]); ctx.lineTo(lx, ly);
      ctx.strokeStyle = tg.col; ctx.lineWidth = 1.15 * dpr; ctx.stroke();
      ctx.fillStyle = tg.col;
      ctx.textAlign = tg.tx < 0 ? "right" : "left";
      ctx.fillText(tg.text, lx + (tg.tx < 0 ? -4 * dpr : 4 * dpr), ly);
    }
  }

  function tick(now) {
    if (!alive) return;
    t = now / 1000;
    if (!dragging && !reduceMotion) yaw = -0.28 + Math.sin(t * 0.6) * 0.25;
    draw();
    rafId = requestAnimationFrame(tick);
  }
  canvas.addEventListener("pointerdown", (ev) => { dragging = true; lastX = ev.clientX; canvas.setPointerCapture(ev.pointerId); });
  canvas.addEventListener("pointermove", (ev) => { if (!dragging) return; yaw += (ev.clientX - lastX) * 0.012; lastX = ev.clientX; draw(); });
  canvas.addEventListener("pointerup", () => { dragging = false; });
  canvas.addEventListener("pointercancel", () => { dragging = false; });

  draw();
  if (!reduceMotion) rafId = requestAnimationFrame(tick);
  return () => { alive = false; cancelAnimationFrame(rafId); };
}

// =========================================================================
// 3. Generic Metal Hydride PCT Isotherm SVG (textbook principle only)
// =========================================================================
function mhPctSvg() {
  return `
    <svg class="insp-svg" viewBox="0 0 420 260" role="img" aria-label="Generic metal hydride Pressure-Composition-Temperature isotherm explaining why hydrogen compression is needed">
      <rect x="0" y="0" width="420" height="260" fill="#fbfcfb"/>
      <path d="M54 24 V216 H396" fill="none" stroke="#263238" stroke-width="1.3"/>
      <rect x="54" y="168" width="342" height="18" fill="rgba(59,111,182,0.13)"/>
      <line x1="54" y1="176" x2="396" y2="176" stroke="#2f5d8a" stroke-width="1.3" stroke-dasharray="5 4"/>
      <text x="392" y="164" text-anchor="end" font-size="10.5" font-weight="600" fill="#2f5d8a">Low-pressure electrolyser outlet: below absorption plateau</text>

      <rect x="54" y="42" width="342" height="18" fill="rgba(78,148,66,0.13)"/>
      <line x1="54" y1="52" x2="396" y2="52" stroke="#3c8c6e" stroke-width="1.4" stroke-dasharray="5 4"/>
      <text x="392" y="38" text-anchor="end" font-size="10.5" font-weight="600" fill="#3c8c6e">Compressed H₂ supply: drives absorption into alloy</text>

      <path d="M62 212 C74 172, 82 108, 108 98 L286 90 C322 88, 344 74, 360 28" fill="none" stroke="#b8402c" stroke-width="2.3"/>
      <text x="196" y="83" text-anchor="middle" font-size="10.5" font-weight="600" fill="#b8402c">Absorption plateau (exothermic, cooled)</text>

      <path d="M62 212 C78 186, 92 146, 118 140 L282 134 C318 132, 344 108, 364 40" fill="none" stroke="#c08a1e" stroke-width="2.1" stroke-dasharray="4 3"/>
      <text x="200" y="153" text-anchor="middle" font-size="10.5" font-weight="600" fill="#9a6b0d">Desorption plateau (endothermic release)</text>

      <line x1="88" y1="172" x2="88" y2="60" stroke="#263238" stroke-width="1.8"/>
      <path d="M83 66 L88 54 L93 66 Z" fill="#263238"/>
      <text x="96" y="122" font-size="10" font-weight="700" fill="#263238">H₂ Compressor</text>
      <text x="96" y="134" font-size="10" font-weight="700" fill="#263238">(Booster)</text>

      <text x="225" y="246" text-anchor="middle" font-size="11.5" fill="#263238">Hydrogen concentration in alloy (H / M)</text>
      <text x="18" y="120" text-anchor="middle" font-size="11.5" fill="#263238" transform="rotate(-90 18 120)">H₂ Pressure (illustrative log scale)</text>
    </svg>`;
}

// Render the detailed component inspector card inside containerEl; returns cleanup fn for any 3D loop.
export function renderComponentInspector(containerEl, id, onJump, onClose) {
  if (!containerEl) return () => {};
  const info = COMPONENT_DETAILS[id];
  if (!info) {
    containerEl.hidden = true;
    containerEl.innerHTML = "";
    return () => {};
  }

  let visualHtml = "";
  if (info.visual === "mh") {
    visualHtml = `
      <div class="insp-visuals insp-visuals--split">
        <div class="insp-box">
          <p class="insp-label">3D Metal Hydride Cutaway — Illustrative (drag to rotate)</p>
          <canvas id="mh3d-canvas" class="insp-canvas" width="380" height="280"></canvas>
        </div>
        <div class="insp-box">
          <p class="insp-label">Generic PCT Isotherm — Why H₂ compression is needed</p>
          ${mhPctSvg()}
        </div>
      </div>`;
  } else if (info.visual === "g6") {
    visualHtml = `
      <div class="insp-visuals">
        <div class="insp-box">
          <p class="insp-label">3D Open Cabinet: 2× Cylindrical AEL Stacks &amp; Auxiliaries (drag to rotate)</p>
          <canvas id="g6-open-canvas" class="insp-canvas insp-canvas--wide" width="520" height="270"></canvas>
          <p class="insp-disclaimer"><b>Disclaimer:</b> Purely illustrative 3D layout—actual internal piping, instrumentation, and electrical connections are omitted.</p>
        </div>
      </div>`;
  }

  const specPills = info.specs.map((s) => `<span class="insp-spec">${s}</span>`).join("");
  const relBtns = (info.related || [])
    .map((rid) => {
      const r = COMPONENT_DETAILS[rid];
      return r
        ? `<button type="button" class="pill" data-jump="${rid}">Inspect ${r.title.split(" — ")[0]}</button>`
        : "";
    })
    .join("");

  containerEl.innerHTML = `
    <div class="insp-head">
      <div>
        <h4>${info.title}</h4>
        <p class="insp-sub">${info.subtitle}</p>
      </div>
      <button type="button" class="insp-close" aria-label="Close component inspector">✕ Close</button>
    </div>
    <div class="insp-specs">${specPills}</div>
    <p class="insp-body">${info.body}</p>
    ${visualHtml}
    ${relBtns ? `<div class="insp-rel"><span class="muted small">Connected units:</span> ${relBtns}</div>` : ""}
  `;
  containerEl.hidden = false;

  containerEl.querySelector(".insp-close")?.addEventListener("click", () => onClose && onClose());
  for (const btn of containerEl.querySelectorAll("[data-jump]")) {
    btn.addEventListener("click", () => onJump && onJump(Number(btn.dataset.jump)));
  }

  let cleanup = () => {};
  if (info.visual === "mh") {
    const c = containerEl.querySelector("#mh3d-canvas");
    if (c) cleanup = initMH3D(c);
  } else if (info.visual === "g6") {
    const c = containerEl.querySelector("#g6-open-canvas");
    if (c) cleanup = initG6Open3D(c);
  }
  return cleanup;
}
