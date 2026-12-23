// Interactive 3D illustrative model of the UNIVPM rooftop Hydrogen Lab (NaOH Electrolyser)
// High-level visual layout of the shelter, equipment blocks, and conceptual carrier paths.

const INK = "#263238";

export const LAB_COMPONENTS = [
  { id: 1, name: "Electrical Cabinet", detail: "Main AC supply cabinet", pos: [-3.72, 1.72, -0.55] },
  { id: 2, name: "Water Tank", detail: "Demineralised feed water buffer", pos: [-3.48, 0.42, 0.22] },
  { id: 3, name: "Demi System", detail: "Water demineralisation unit", pos: [-3.92, 0.62, 0.48] },
  { id: 4, name: "Electrolyser Rectifier", detail: "AC/DC power converter", pos: [-3.42, 0.56, -0.58] },
  { id: 5, name: "Alkaline Electrolyser", detail: "23 kW NaOH electrolyser (160 cells)", pos: [-2.18, 1.05, 0.15] },
  { id: 6, name: "Chiller", detail: "Hydrogen purification cooling", pos: [-1.18, 0.52, -0.15] },
  { id: 7, name: "H₂ Purification", detail: "Multi-vessel moisture drying & polishing", pos: [0.35, 1.45, -0.78] },
  { id: 8, name: "Storage Control Cabinet", detail: "Hydrogen storage instrumentation", pos: [2.38, 1.55, -0.15] },
  { id: 9, name: "Hydrogen Buffer Tank", detail: "Intermediate low-pressure buffer", pos: [3.08, 0.62, -0.35] },
  { id: 10, name: "H₂ Booster / Compressor", detail: "Pneumatic hydrogen compression", pos: [3.48, 0.42, 0.25] },
  { id: 11, name: "H₂ Distribution Manifold", detail: "Distribution to storage & PEM FC", pos: [2.98, 1.72, -0.35] },
  { id: 12, name: "Metal Hydride Storage", detail: "Solid-state reversible H₂ storage", pos: [3.12, 1.24, -0.35] },
  { id: 13, name: "PEM Fuel Cell", detail: "1 kW PEM fuel cell", pos: [1.02, 0.72, 0.55] },
  { id: 14, name: "Electronic Load", detail: "1 kW programmable DC load", pos: [1.02, 1.42, 0.55] },
];

export const LAB_CARRIERS = [
  { id: "h2", label: "Hydrogen (H₂)", color: "#4e9442", detail: "Illustrative hydrogen pathway" },
  { id: "elec", label: "Electricity", color: "#dfa01c", detail: "Illustrative electrical supply" },
  { id: "demi", label: "Feed Water", color: "#8d72b5", detail: "Illustrative feed water supply" },
  { id: "chiller", label: "Cooling Loop", color: "#1994d6", detail: "Illustrative purification cooling" },
  { id: "air", label: "Compressed Air", color: "#344248", detail: "Illustrative pneumatic drive" },
];

// Right-handed 3D helpers: +X right, +Y up, +Z toward viewer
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
  return [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
}
function norm3(v) {
  const l = Math.hypot(v[0], v[1], v[2]) || 1;
  return [v[0] / l, v[1] / l, v[2] / l];
}
function dot3(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

function shadeHex(hex, factor) {
  const n = parseInt(hex.slice(1), 16);
  const clamp = (v) => Math.max(0, Math.min(255, Math.round(v)));
  return `rgb(${clamp(((n >> 16) & 255) * factor)},${clamp(((n >> 8) & 255) * factor)},${clamp((n & 255) * factor)})`;
}

// Convex axis-aligned box from (x0,y0,z0) to (x1,y1,z1) with outward CCW faces
function makeBox(x0, y0, z0, x1, y1, z1, color, opts = {}) {
  const { compId = null, faceColors = {}, lw = 1.0, alpha = 1, stroke = true, decals = [] } = opts;
  const p = [
    [x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], // back (-Z): 0..3
    [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1], // front (+Z): 4..7
  ];
  const faces = [
    { name: "front", pts: [p[4], p[5], p[6], p[7]], color: faceColors.front || color },
    { name: "back", pts: [p[1], p[0], p[3], p[2]], color: faceColors.back || color },
    { name: "right", pts: [p[5], p[1], p[2], p[6]], color: faceColors.right || color },
    { name: "left", pts: [p[0], p[4], p[7], p[3]], color: faceColors.left || color },
    { name: "top", pts: [p[7], p[6], p[2], p[3]], color: faceColors.top || color },
    { name: "bottom", pts: [p[0], p[1], p[5], p[4]], color: faceColors.bottom || color },
  ];
  return {
    kind: "solid",
    compId,
    alpha,
    lw,
    stroke,
    decals,
    center: [(x0 + x1) * 0.5, (y0 + y1) * 0.5, (z0 + z1) * 0.5],
    faces,
  };
}

// Vertical convex cylinder centered at (cx, cz) from y0 to y1
function makeCylY(cx, cz, y0, y1, r, sides, color, opts = {}) {
  const { compId = null, lw = 0.9, alpha = 1, caps = true } = opts;
  const bot = [];
  const top = [];
  for (let i = 0; i < sides; i++) {
    const a = (i * Math.PI * 2) / sides;
    const x = cx + r * Math.cos(a);
    const z = cz + r * Math.sin(a);
    bot.push([x, y0, z]);
    top.push([x, y1, z]);
  }
  const faces = [];
  if (caps) {
    // Top cap (+Y outward -> CW in XZ = reversed angle order)
    faces.push({ pts: [...top].reverse(), color, rimOnly: false });
    faces.push({ pts: bot, color, rimOnly: false });
  }
  for (let i = 0; i < sides; i++) {
    const j = (i + 1) % sides;
    // Outward normal radially away from Y axis: [bot[j], bot[i], top[i], top[j]]
    faces.push({ pts: [bot[j], bot[i], top[i], top[j]], color, rimOnly: true });
  }
  return {
    kind: "solid",
    compId,
    alpha,
    lw,
    stroke: true,
    decals: [],
    center: [cx, (y0 + y1) * 0.5, cz],
    faces,
  };
}

// Oblique strut/beam connecting pA to pB with square cross-section (for striped safety brace)
function makeStrutSegment(pA, pB, halfW, color) {
  const d = norm3(sub3(pB, pA));
  const up = Math.abs(d[1]) > 0.9 ? [1, 0, 0] : [0, 1, 0];
  const u = norm3(cross3(d, up));
  const v = norm3(cross3(d, u));
  const ring = (c) => [
    [c[0] - u[0] * halfW - v[0] * halfW, c[1] - u[1] * halfW - v[1] * halfW, c[2] - u[2] * halfW - v[2] * halfW],
    [c[0] + u[0] * halfW - v[0] * halfW, c[1] + u[1] * halfW - v[1] * halfW, c[2] + u[2] * halfW - v[2] * halfW],
    [c[0] + u[0] * halfW + v[0] * halfW, c[1] + u[1] * halfW + v[1] * halfW, c[2] + u[2] * halfW + v[2] * halfW],
    [c[0] - u[0] * halfW + v[0] * halfW, c[1] - u[1] * halfW + v[1] * halfW, c[2] - u[2] * halfW + v[2] * halfW],
  ];
  const a = ring(pA), b = ring(pB);
  const faces = [
    { pts: [a[0], a[1], b[1], b[0]], color },
    { pts: [a[1], a[2], b[2], b[1]], color },
    { pts: [a[2], a[3], b[3], b[2]], color },
    { pts: [a[3], a[0], b[0], b[3]], color },
    { pts: [...a].reverse(), color },
    { pts: b, color },
  ];
  return {
    kind: "solid",
    compId: null,
    alpha: 1,
    lw: 0.7,
    stroke: true,
    decals: [],
    center: [(pA[0] + pB[0]) * 0.5, (pA[1] + pB[1]) * 0.5, (pA[2] + pB[2]) * 0.5],
    faces,
  };
}

// Build a 3D wireframe mesh gate/panel (steel frame + wire grid)
function makeMeshPanel(x0, y0, z0, x1, y1, z1, cols, rows) {
  const lines = [];
  for (let i = 0; i <= cols; i++) {
    const t = i / cols;
    const x = x0 + (x1 - x0) * t;
    const z = z0 + (z1 - z0) * t;
    lines.push([[x, y0, z], [x, y1, z]]);
  }
  for (let j = 0; j <= rows; j++) {
    const t = j / rows;
    const y = y0 + (y1 - y0) * t;
    lines.push([[x0, y, z0], [x1, y, z1]]);
  }
  return {
    kind: "mesh",
    center: [(x0 + x1) * 0.5, (y0 + y1) * 0.5, (z0 + z1) * 0.5],
    lines,
  };
}

function buildLabScene() {
  const solids = [];
  const meshes = [];

  // ---- 1. Rooftop shelter structure (galvanized steel posts, rear mesh, open front gates, right blast wall)
  const postColor = "#8d989b";
  const postPositions = [
    [-4.15, -1.42], [-0.72, -1.42], [2.52, -1.42],
    [-4.15, 1.22], [-0.72, 1.22], [2.52, 1.22],
  ];
  for (const [px, pz] of postPositions) {
    solids.push(makeBox(px - 0.055, 0, pz - 0.055, px + 0.055, 2.55, pz + 0.055, postColor, { lw: 0.8 }));
  }

  // Rear wire-mesh panels (left bay & right bay)
  meshes.push(makeMeshPanel(-4.1, 0.08, -1.42, -0.78, 2.48, -1.42, 12, 8));
  meshes.push(makeMeshPanel(-0.66, 0.08, -1.42, 2.46, 2.48, -1.42, 12, 8));
  // Left side mesh wall & right bay divider mesh
  meshes.push(makeMeshPanel(-4.15, 0.08, -1.38, -4.15, 2.48, 1.18, 9, 8));
  // Open front swing mesh gates angled outward (just like the real rooftop photo!)
  meshes.push(makeMeshPanel(-4.15, 0.08, 1.22, -4.72, 2.38, 2.55, 6, 8));
  meshes.push(makeMeshPanel(2.52, 0.08, 1.22, 3.02, 2.38, 2.52, 6, 8));

  // Right concrete blast/safety wall (as in photo & schematic)
  solids.push(makeBox(3.88, 0, -1.35, 4.24, 2.62, 1.25, "#9da3a4", {
    faceColors: { left: "#8f9698", top: "#b8bebf" },
    lw: 1.0,
  }));

  // Iconic black-and-yellow striped diagonal safety strut (10 alternating segments)
  const strutA = [3.15, 0.02, 0.98];
  const strutB = [3.88, 2.38, 0.98];
  const nStripes = 12;
  for (let i = 0; i < nStripes; i++) {
    const t0 = i / nStripes;
    const t1 = (i + 1) / nStripes;
    const pA = [
      strutA[0] + (strutB[0] - strutA[0]) * t0,
      strutA[1] + (strutB[1] - strutA[1]) * t0,
      strutA[2],
    ];
    const pB = [
      strutA[0] + (strutB[0] - strutA[0]) * t1,
      strutA[1] + (strutB[1] - strutA[1]) * t1,
      strutA[2],
    ];
    solids.push(makeStrutSegment(pA, pB, 0.068, i % 2 === 0 ? "#242a2d" : "#e5b822"));
  }

  // ---- 2. Left Bay: Utilities + NaOH Alkaline Electrolyzer G6 (Components 1–6)
  // (1) Main Electrical Cabinet (wall-mounted upper left)
  solids.push(makeBox(-3.98, 1.26, -0.82, -3.52, 2.26, -0.32, "#dfe4e5", {
    compId: 1,
    faceColors: { front: "#eef2f2" },
    decals: [
      // Red beacon on top of main electrical cabinet
      { face: "top", pts: [[-3.82, 2.27, -0.64], [-3.68, 2.27, -0.64], [-3.68, 2.27, -0.50], [-3.82, 2.27, -0.50]], color: "#c93b2b" },
    ],
  }));

  // (4) Electrolyzer Rectifier (blue AC/DC converter box lower left-back)
  solids.push(makeBox(-3.92, 0.04, -0.92, -3.12, 0.98, -0.22, "#1c62a6", {
    compId: 4,
    faceColors: { front: "#2472bd" },
  }));

  // (2) Water Tank (white cylindrical tank in front of rectifier)
  solids.push(makeCylY(-3.46, 0.25, 0.04, 0.72, 0.23, 14, "#f1f4f4", { compId: 2 }));

  // (3) Demi Water System (vertical blue filtration cylinder + small white pre-filter, far left)
  solids.push(makeCylY(-3.92, 0.48, 0.16, 1.05, 0.095, 12, "#2288b5", { compId: 3 }));
  solids.push(makeCylY(-3.72, 0.56, 0.22, 0.72, 0.055, 10, "#eff2f2", { compId: 3 }));

  // (5) NaOH Alkaline Electrolyzer G6 — iconic blue chassis + white front panel!
  // Inside: 2 miniature cylindrical AEL stacks + internal separators revealed when component 5 is selected!
  const g6X0 = -2.84, g6X1 = -1.52, g6Y0 = 0.02, g6Y1 = 1.98, g6Z0 = -0.38, g6Z1 = 0.68;
  solids.push(makeBox(g6X0, g6Y0, g6Z0, g6X1, g6Y1, g6Z1, "#1e67ae", {
    compId: 5,
    faceColors: { front: "#f4f7f8", top: "#2874be" },
    lw: 1.25,
    decals: [
      // Blue outer trim frame around white G6 door (top/left/right stripes)
      { face: "front", pts: [[g6X0, g6Y1 - 0.08, g6Z1 + 0.004], [g6X1, g6Y1 - 0.08, g6Z1 + 0.004], [g6X1, g6Y1, g6Z1 + 0.004], [g6X0, g6Y1, g6Z1 + 0.004]], color: "#1e67ae" },
      { face: "front", pts: [[g6X0, g6Y0, g6Z1 + 0.004], [g6X0 + 0.08, g6Y0, g6Z1 + 0.004], [g6X0 + 0.08, g6Y1, g6Z1 + 0.004], [g6X0, g6Y1, g6Z1 + 0.004]], color: "#1e67ae" },
      { face: "front", pts: [[g6X1 - 0.08, g6Y0, g6Z1 + 0.004], [g6X1, g6Y0, g6Z1 + 0.004], [g6X1, g6Y1, g6Z1 + 0.004], [g6X1 - 0.08, g6Y1, g6Z1 + 0.004]], color: "#1e67ae" },
      // Dark HMI touchscreen (top center)
      { face: "front", pts: [[-2.36, 1.56, g6Z1 + 0.006], [-1.98, 1.56, g6Z1 + 0.006], [-1.98, 1.78, g6Z1 + 0.006], [-2.36, 1.78, g6Z1 + 0.006]], color: "#2d3940" },
      // Red E-stop button (upper right)
      { face: "front", pts: [[-1.82, 1.56, g6Z1 + 0.006], [-1.72, 1.56, g6Z1 + 0.006], [-1.72, 1.66, g6Z1 + 0.006], [-1.82, 1.66, g6Z1 + 0.006]], color: "#c93728" },
      // Rotary isolator switch (mid-left)
      { face: "front", pts: [[-2.52, 1.02, g6Z1 + 0.006], [-2.34, 1.02, g6Z1 + 0.006], [-2.34, 1.12, g6Z1 + 0.006], [-2.52, 1.12, g6Z1 + 0.006]], color: "#343f45" },
      // Lower ventilation louver panel
      { face: "front", pts: [[-2.64, 0.16, g6Z1 + 0.005], [-1.72, 0.16, g6Z1 + 0.005], [-1.72, 0.64, g6Z1 + 0.005], [-2.64, 0.64, g6Z1 + 0.005]], color: "#dce2e4" },
      // Orange G6 label block (upper left)
      { face: "front", pts: [[-2.70, 1.72, g6Z1 + 0.006], [-2.48, 1.72, g6Z1 + 0.006], [-2.48, 1.84, g6Z1 + 0.006], [-2.70, 1.84, g6Z1 + 0.006]], color: "#d9822b" },
    ],
  }));

  // Also render an X-ray/open-door interior view of G6 when component 5 is selected (2 stacked AEL units)
  const g6OpenDecals = [
    { pts: [[-2.74, 0.12, g6Z1 + 0.012], [-1.62, 0.12, g6Z1 + 0.012], [-1.62, 1.88, g6Z1 + 0.012], [-2.74, 1.88, g6Z1 + 0.012]], color: "#2b3840" },
    // Upper auxiliaries (H2/O2 separators + HEX)
    { pts: [[-2.66, 1.36, g6Z1 + 0.016], [-2.36, 1.36, g6Z1 + 0.016], [-2.36, 1.80, g6Z1 + 0.016], [-2.66, 1.80, g6Z1 + 0.016]], color: "#b8402c" },
    { pts: [[-2.30, 1.36, g6Z1 + 0.016], [-2.02, 1.36, g6Z1 + 0.016], [-2.02, 1.80, g6Z1 + 0.016], [-2.30, 1.80, g6Z1 + 0.016]], color: "#c08a1e" },
    { pts: [[-1.96, 1.36, g6Z1 + 0.016], [-1.68, 1.36, g6Z1 + 0.016], [-1.68, 1.74, g6Z1 + 0.016], [-1.96, 1.74, g6Z1 + 0.016]], color: "#3b6fb6" },
    // Two horizontal cylindrical AEL stacks (end plates + cell packs)
    { pts: [[-2.64, 0.78, g6Z1 + 0.016], [-1.72, 0.78, g6Z1 + 0.016], [-1.72, 1.18, g6Z1 + 0.016], [-2.64, 1.18, g6Z1 + 0.016]], color: "#f4f7f6" },
    { pts: [[-2.68, 0.74, g6Z1 + 0.018], [-2.58, 0.74, g6Z1 + 0.018], [-2.58, 1.22, g6Z1 + 0.018], [-2.68, 1.22, g6Z1 + 0.018]], color: "#d8e3cd" },
    { pts: [[-1.78, 0.74, g6Z1 + 0.018], [-1.68, 0.74, g6Z1 + 0.018], [-1.68, 1.22, g6Z1 + 0.018], [-1.78, 1.22, g6Z1 + 0.018]], color: "#d8e3cd" },
    { pts: [[-2.64, 0.24, g6Z1 + 0.016], [-1.72, 0.24, g6Z1 + 0.016], [-1.72, 0.64, g6Z1 + 0.016], [-2.64, 0.64, g6Z1 + 0.016]], color: "#f4f7f6" },
    { pts: [[-2.68, 0.20, g6Z1 + 0.018], [-2.58, 0.20, g6Z1 + 0.018], [-2.58, 0.68, g6Z1 + 0.018], [-2.68, 0.68, g6Z1 + 0.018]], color: "#d8e3cd" },
    { pts: [[-1.78, 0.20, g6Z1 + 0.018], [-1.68, 0.20, g6Z1 + 0.018], [-1.68, 0.68, g6Z1 + 0.018], [-1.78, 0.68, g6Z1 + 0.018]], color: "#d8e3cd" },
  ];

  // (6) Chiller unit tucked right beside G6
  solids.push(makeBox(-1.44, 0.04, -0.45, -0.96, 0.96, 0.15, "#d8dfe0", {
    compId: 6,
    faceColors: { front: "#e6ecec" },
  }));

  // ---- 3. Right Bay: 3-vessel Purification Skid (7) in back + PEM FC/Load Rack (13/14) in front
  solids.push(makeBox(-0.56, 0.02, -1.16, 1.88, 0.24, -0.42, "#175492", { compId: 7 }));
  solids.push(makeBox(-0.52, 0.24, -1.14, 1.84, 1.88, -0.96, "#1a5c9e", { compId: 7 }));

  // Three vertical blue flanged hydrogen purification pressure vessels
  const vesselXs = [-0.20, 0.66, 1.46];
  for (let i = 0; i < vesselXs.length; i++) {
    const vx = vesselXs[i];
    solids.push(makeCylY(vx, -0.74, 0.28, 2.02, 0.21, 16, "#165c9e", { compId: 7, lw: 1.0 }));
    solids.push(makeCylY(vx, -0.74, 2.02, 2.13, 0.27, 16, "#216db5", { compId: 7, lw: 1.0 }));
  }
  // Auxiliary cooling & condensation modules on the purification skid
  solids.push(makeBox(0.14, 0.85, -0.58, 0.34, 1.48, -0.40, "#e5eaea", { compId: 7 }));
  solids.push(makeBox(0.46, 1.18, -0.56, 0.72, 1.86, -0.36, "#eef2f2", { compId: 7 }));
  solids.push(makeBox(0.56, 0.78, -0.52, 0.86, 1.14, -0.32, "#134172", { compId: 7 }));
  solids.push(makeCylY(0.96, -0.44, 0.62, 1.02, 0.075, 10, "#cbd3d4", { compId: 7 }));

  // (13 & 14) White Instrument Rack Cabinet in front of the purification skid
  const rX0 = 0.52, rX1 = 1.54, rY0 = 0.04, rY1 = 1.78, rZ0 = 0.14, rZ1 = 0.94;
  solids.push(makeBox(rX0, rY0, rZ0, rX1, rY1, rZ1, "#ecefef", {
    compId: 13,
    faceColors: { front: "#f8fafa", top: "#f2f5f5" },
    lw: 1.2,
    decals: [
      // Dark interior equipment bay window
      { face: "front", pts: [[0.64, 0.22, rZ1 + 0.004], [1.42, 0.22, rZ1 + 0.004], [1.42, 1.64, rZ1 + 0.004], [0.64, 1.64, rZ1 + 0.004]], color: "#3d484d" },
      // (14) Upper Controllable Electronic Load faceplate (light instrument panel)
      { face: "front", pts: [[0.68, 1.24, rZ1 + 0.007], [1.38, 1.24, rZ1 + 0.007], [1.38, 1.58, rZ1 + 0.007], [0.68, 1.58, rZ1 + 0.007]], color: "#d5dcde" },
      // (13) Mid 1 kW PEM FC unit with green LCD display
      { face: "front", pts: [[0.68, 0.78, rZ1 + 0.007], [1.38, 0.78, rZ1 + 0.007], [1.38, 1.12, rZ1 + 0.007], [0.68, 1.12, rZ1 + 0.007]], color: "#606c70" },
      { face: "front", pts: [[1.06, 0.90, rZ1 + 0.009], [1.32, 0.90, rZ1 + 0.009], [1.32, 1.03, rZ1 + 0.009], [1.06, 1.03, rZ1 + 0.009]], color: "#76a853" },
      // Lower grille vent
      { face: "front", pts: [[0.68, 0.28, rZ1 + 0.007], [1.38, 0.28, rZ1 + 0.007], [1.38, 0.68, rZ1 + 0.007], [0.68, 0.68, rZ1 + 0.007]], color: "#2a3236" },
    ],
  }));

  // (8) Storage Electrical Cabinet (right inner wall)
  solids.push(makeBox(2.22, 1.15, -0.45, 2.50, 2.02, 0.15, "#d8dfdf", {
    compId: 8,
    faceColors: { front: "#e8eded" },
  }));

  // ---- 4. Far-Right Bay: H2 Buffer Tank (9), Pneumatic Booster (10), Collector (11), 2x Metal Hydrides (12)
  // (9) 10 L Hydrogen Buffer Tank (grey body + red valve crown)
  solids.push(makeCylY(3.04, -0.38, 0.04, 0.98, 0.16, 14, "#ced5d6", { compId: 9 }));
  solids.push(makeCylY(3.04, -0.38, 0.98, 1.12, 0.11, 12, "#c24438", { compId: 9 }));

  // (12) 2x Metal Hydride Storage Tanks (mounted in rack above/behind buffer)
  solids.push(makeCylY(2.94, -0.82, 0.72, 1.48, 0.11, 12, "#5c7a85", { compId: 12 }));
  solids.push(makeCylY(3.24, -0.82, 0.72, 1.48, 0.11, 12, "#5c7a85", { compId: 12 }));

  // (11) Hydrogen Line Collector manifold block
  solids.push(makeBox(2.86, 1.62, -0.48, 3.14, 1.84, -0.22, "#dfe5e6", { compId: 11 }));

  // (10) Pneumatic Hydrogen Booster / Compressor (30 bar)
  solids.push(makeBox(3.28, 0.08, 0.04, 3.72, 0.72, 0.52, "#c2c9ca", {
    compId: 10,
    faceColors: { front: "#d6dcdc" },
  }));

  // ---- 5. Illustrative 3D Carrier Flow Paths (conceptual overview only)
  const routes = [
    // Hydrogen (green): Electrolyser (5) -> Purification (7) -> Manifold (11) -> Storage / PEM FC
    {
      carrier: "h2",
      pts: [
        [-2.18, 1.98, 0.12],
        [-2.18, 2.34, 0.12],
        [-0.20, 2.34, -0.74],
        [-0.20, 2.14, -0.74],
      ],
    },
    {
      carrier: "h2",
      pts: [
        [-0.20, 0.34, -0.52],
        [0.24, 0.34, -0.46],
        [0.24, 1.48, -0.46],
        [0.58, 1.48, -0.44],
        [0.58, 2.26, -0.44],
        [0.66, 2.26, -0.74],
        [0.66, 2.14, -0.74],
      ],
    },
    {
      carrier: "h2",
      pts: [
        [0.66, 1.12, -0.40],
        [0.72, 0.92, -0.32],
        [0.96, 0.82, -0.36],
        [0.96, 2.28, -0.36],
        [1.46, 2.28, -0.74],
        [1.46, 2.14, -0.74],
      ],
    },
    // Purified H2 overhead header: Vessel 3 -> Line Collector (11) -> Buffer (9) / Booster (10) / Metal Hydrides (12)
    {
      carrier: "h2",
      pts: [
        [1.46, 2.14, -0.74],
        [1.46, 2.40, -0.74],
        [3.00, 2.40, -0.36],
        [3.00, 1.84, -0.36],
      ],
    },
    {
      carrier: "h2",
      pts: [
        [3.00, 1.62, -0.36],
        [3.04, 1.12, -0.38],
        [3.48, 1.12, 0.25],
        [3.48, 0.72, 0.25],
      ],
    },
    {
      carrier: "h2",
      pts: [
        [3.48, 0.72, 0.25],
        [3.56, 1.68, 0.15],
        [3.12, 1.68, -0.82],
        [3.12, 1.48, -0.82],
      ],
    },
    // H2 return branch: Line Collector (11) -> PEM Fuel Cell (13) & Electronic Load (14)
    {
      carrier: "h2",
      pts: [
        [2.86, 1.74, -0.35],
        [2.05, 1.74, -0.35],
        [2.05, 1.18, 0.52],
        [1.54, 1.18, 0.52],
      ],
    },
    // Electricity (amber): Main Electrical Cabinet (1) -> Rectifier (4) -> Electrolyzer G6 (5)
    {
      carrier: "elec",
      pts: [
        [-3.72, 1.26, -0.56],
        [-3.72, 0.98, -0.56],
      ],
    },
    {
      carrier: "elec",
      pts: [
        [-3.12, 0.82, -0.45],
        [-2.84, 0.82, -0.10],
      ],
    },
    // Network & Demi water (purple): Network inlet -> Demi system (3) -> Water tank (2) -> overhead into G6 (5)
    {
      carrier: "demi",
      pts: [
        [-4.22, 0.20, 0.48],
        [-3.92, 0.20, 0.48],
      ],
    },
    {
      carrier: "demi",
      pts: [
        [-3.92, 1.05, 0.48],
        [-3.46, 1.05, 0.25],
        [-3.46, 0.72, 0.25],
      ],
    },
    {
      carrier: "demi",
      pts: [
        [-3.46, 0.72, 0.25],
        [-3.46, 2.22, 0.25],
        [-2.42, 2.22, 0.25],
        [-2.42, 1.98, 0.25],
      ],
    },
    // Cooling loop (cyan): Chiller (6) <-> Purification skid (7)
    {
      carrier: "chiller",
      pts: [
        [-0.96, 0.42, -0.15],
        [0.45, 0.42, -0.15],
        [0.68, 0.86, -0.32],
      ],
    },
    {
      carrier: "chiller",
      pts: [
        [0.78, 0.86, -0.32],
        [0.52, 0.30, -0.10],
        [-0.96, 0.30, -0.10],
      ],
    },
    // Compressed air (charcoal): pneumatic drive to Booster (10)
    {
      carrier: "air",
      pts: [
        [3.88, 0.24, 0.68],
        [3.52, 0.24, 0.52],
      ],
    },
  ];

  // Precompute cumulative segment lengths for smooth animated flow pulses
  for (const r of routes) {
    let total = 0;
    const cum = [0];
    for (let i = 1; i < r.pts.length; i++) {
      const a = r.pts[i - 1], b = r.pts[i];
      total += Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
      cum.push(total);
    }
    r.totalLen = total || 1;
    r.cum = cum;
  }

  return { solids, meshes, routes, g6OpenDecals };
}

function sampleRoute(route, u) {
  const target = u * route.totalLen;
  for (let i = 1; i < route.pts.length; i++) {
    if (route.cum[i] >= target || i === route.pts.length - 1) {
      const segLen = route.cum[i] - route.cum[i - 1] || 1;
      const t = (target - route.cum[i - 1]) / segLen;
      const a = route.pts[i - 1], b = route.pts[i];
      return [
        a[0] + (b[0] - a[0]) * t,
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
      ];
    }
  }
  return route.pts[0];
}

const VIEWS = {
  overview: { yaw: -0.34, pitch: 0.26, zoom: 1.0, tx: 0.0, ty: 1.15 },
  g6: { yaw: -0.22, pitch: 0.20, zoom: 1.55, tx: -2.25, ty: 1.05 },
  dpsh6: { yaw: 0.28, pitch: 0.24, zoom: 1.48, tx: 0.65, ty: 1.15 },
  storage: { yaw: -0.52, pitch: 0.22, zoom: 1.55, tx: 2.85, ty: 1.05 },
};

export function initLab3D(canvas, opts = {}) {
  if (!canvas) return null;
  const ctx = canvas.getContext("2d");
  if (!ctx) return null;

  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const scene = buildLabScene();
  const carrierColors = Object.fromEntries(LAB_CARRIERS.map((c) => [c.id, c.color]));
  const lightDir = norm3([-0.45, 0.78, 0.68]);

  const cam = { ...VIEWS.overview };
  let targetCam = { ...VIEWS.overview };
  let activeCarrier = "all";
  let showBadges = true;
  let highlightComp = null;
  let dragging = false;
  let lastX = 0;
  let lastY = 0;
  let flowTime = 0;
  let inView = true;
  let rafId = 0;
  let lastFrame = 0;
  let badgeHits = [];

  function resize() {
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = Math.max(1, Math.round(rect.width * dpr));
    const h = Math.max(1, Math.round(rect.height * dpr));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
  }

  function draw() {
    resize();
    const W = canvas.width;
    const H = canvas.height;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    ctx.clearRect(0, 0, W, H);

    // Subtle rooftop sky-to-pavement backdrop
    const bg = ctx.createLinearGradient(0, 0, 0, H);
    bg.addColorStop(0, "#edf2f4");
    bg.addColorStop(0.58, "#f3f5f4");
    bg.addColorStop(1, "#e5e8e6");
    ctx.fillStyle = bg;
    ctx.fillRect(0, 0, W, H);

    const baseScale = Math.min(W / 10.6, H / 5.4) * cam.zoom;
    const camDist = 14.5;
    const cx = W * 0.5;
    const cy = H * 0.56;

    const xform = (p) => rotX(rotY([p[0] - cam.tx, p[1] - cam.ty, p[2]], cam.yaw), cam.pitch);
    const project = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * baseScale * f, cy - p[1] * baseScale * f];
    };

    // 1. Rooftop concrete tile floor slab (y = 0)
    const floorPts = [
      [-4.9, 0, -2.0], [4.7, 0, -2.0], [4.7, 0, 2.75], [-4.9, 0, 2.75],
    ].map((pt) => project(xform(pt)));
    ctx.beginPath();
    ctx.moveTo(floorPts[0][0], floorPts[0][1]);
    for (let i = 1; i < floorPts.length; i++) ctx.lineTo(floorPts[i][0], floorPts[i][1]);
    ctx.closePath();
    ctx.fillStyle = "#dfe3e0";
    ctx.fill();
    ctx.strokeStyle = "#bcc4c1";
    ctx.lineWidth = 1 * dpr;
    ctx.stroke();

    // Subtle rooftop paver tile lines
    ctx.strokeStyle = "rgba(38, 50, 56, 0.08)";
    ctx.lineWidth = 0.8 * dpr;
    ctx.beginPath();
    for (let gx = -4.5; gx <= 4.5; gx += 0.75) {
      const a = project(xform([gx, 0, -1.95]));
      const b = project(xform([gx, 0, 2.7]));
      ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
    }
    for (let gz = -1.5; gz <= 2.5; gz += 0.75) {
      const a = project(xform([-4.85, 0, gz]));
      const b = project(xform([4.65, 0, gz]));
      ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
    }
    ctx.stroke();

    // 2. Collect drawables: meshes + solids, sorted back-to-front by view-space Z
    const items = [];
    for (const m of scene.meshes) {
      items.push({ z: xform(m.center)[2], item: m });
    }
    for (const s of scene.solids) {
      items.push({ z: xform(s.center)[2], item: s });
    }
    items.sort((a, b) => a.z - b.z);

    ctx.lineJoin = "round";
    ctx.lineCap = "round";

    for (const { item } of items) {
      if (item.kind === "mesh") {
        ctx.beginPath();
        for (const [p0, p1] of item.lines) {
          const a = project(xform(p0));
          const b = project(xform(p1));
          ctx.moveTo(a[0], a[1]);
          ctx.lineTo(b[0], b[1]);
        }
        ctx.strokeStyle = "rgba(74, 90, 96, 0.28)";
        ctx.lineWidth = 0.8 * dpr;
        ctx.stroke();
        continue;
      }

      const isDimmed = highlightComp !== null && item.compId !== null && item.compId !== highlightComp;
      const isHighlighted = highlightComp !== null && item.compId === highlightComp;
      const alpha = isDimmed ? 0.35 : item.alpha;

      ctx.save();
      if (alpha < 1) ctx.globalAlpha = alpha;

      for (const face of item.faces) {
        const rpts = face.pts.map(xform);
        const e1 = sub3(rpts[1], rpts[0]);
        const e2 = sub3(rpts[2], rpts[0]);
        const n = norm3(cross3(e1, e2));

        let mx = 0, my = 0, mz = 0;
        for (const p of rpts) { mx += p[0]; my += p[1]; mz += p[2]; }
        const inv = 1 / rpts.length;
        mx *= inv; my *= inv; mz *= inv;

        if (dot3(n, [-mx, -my, camDist - mz]) <= 0) continue;

        const diff = Math.max(0, dot3(n, lightDir));
        const shade = (isHighlighted ? 0.76 : 0.64) + 0.38 * diff;
        const pts = rpts.map(project);

        ctx.beginPath();
        ctx.moveTo(pts[0][0], pts[0][1]);
        for (let i = 1; i < pts.length; i++) ctx.lineTo(pts[i][0], pts[i][1]);
        ctx.closePath();
        ctx.fillStyle = shadeHex(face.color, shade);
        ctx.fill();

        if (item.stroke) {
          if (face.rimOnly && pts.length === 4) {
            ctx.beginPath();
            ctx.moveTo(pts[0][0], pts[0][1]); ctx.lineTo(pts[1][0], pts[1][1]);
            ctx.moveTo(pts[2][0], pts[2][1]); ctx.lineTo(pts[3][0], pts[3][1]);
            ctx.strokeStyle = isHighlighted ? "#b8402c" : "rgba(38, 50, 56, 0.72)";
            ctx.lineWidth = (isHighlighted ? 1.7 : item.lw) * dpr;
            ctx.stroke();
          } else {
            ctx.strokeStyle = isHighlighted ? "#b8402c" : INK;
            ctx.lineWidth = (isHighlighted ? 1.8 : item.lw) * dpr;
            ctx.stroke();
          }
        }

        // Draw decals attached to this visible face (or open-cabinet twin stacks when G6 is selected!)
        if (face.name === "front" && item.compId === 5 && highlightComp === 5) {
          for (const dec of scene.g6OpenDecals) {
            const dpts = dec.pts.map((pt) => project(xform(pt)));
            ctx.beginPath();
            ctx.moveTo(dpts[0][0], dpts[0][1]);
            for (let i = 1; i < dpts.length; i++) ctx.lineTo(dpts[i][0], dpts[i][1]);
            ctx.closePath();
            ctx.fillStyle = dec.color;
            ctx.fill();
            ctx.strokeStyle = INK;
            ctx.lineWidth = 0.7 * dpr;
            ctx.stroke();
          }
        } else if (item.decals.length && face.name) {
          for (const dec of item.decals) {
            if (dec.face !== face.name) continue;
            const dpts = dec.pts.map((pt) => project(xform(pt)));
            ctx.beginPath();
            ctx.moveTo(dpts[0][0], dpts[0][1]);
            for (let i = 1; i < dpts.length; i++) ctx.lineTo(dpts[i][0], dpts[i][1]);
            ctx.closePath();
            ctx.fillStyle = dec.color;
            ctx.fill();
          }
        }
      }
      ctx.restore();
    }

    // 3. Translucent cantilevered shelter roof outline (keeps interior clearly visible from above)
    const roofPts = [
      [-4.45, 2.58, -1.62], [3.55, 2.58, -1.62], [3.55, 2.58, 1.52], [-4.45, 2.58, 1.52],
    ].map((pt) => project(xform(pt)));
    ctx.save();
    ctx.beginPath();
    ctx.moveTo(roofPts[0][0], roofPts[0][1]);
    for (let i = 1; i < roofPts.length; i++) ctx.lineTo(roofPts[i][0], roofPts[i][1]);
    ctx.closePath();
    ctx.fillStyle = "rgba(248, 250, 249, 0.22)";
    ctx.fill();
    ctx.strokeStyle = "rgba(38, 50, 56, 0.42)";
    ctx.lineWidth = 1.4 * dpr;
    ctx.stroke();
    ctx.restore();

    // 4. 3D Routed Carrier Pipes + Animated Directional Flow Pulses
    for (const r of scene.routes) {
      const active = activeCarrier === "all" || activeCarrier === r.carrier;
      const col = carrierColors[r.carrier] || INK;
      const pts2 = r.pts.map((pt) => project(xform(pt)));

      ctx.save();
      ctx.globalAlpha = active ? 0.94 : 0.14;
      ctx.beginPath();
      ctx.moveTo(pts2[0][0], pts2[0][1]);
      for (let i = 1; i < pts2.length; i++) ctx.lineTo(pts2[i][0], pts2[i][1]);
      // Subtle white casing behind active pipes for instant readability
      if (active) {
        ctx.strokeStyle = "rgba(251, 252, 251, 0.85)";
        ctx.lineWidth = 4.4 * dpr;
        ctx.stroke();
      }
      ctx.strokeStyle = col;
      ctx.lineWidth = (active ? 2.5 : 1.3) * dpr;
      ctx.stroke();

      // Animated directional flow beads moving along active carrier routes
      if (active && !reduceMotion) {
        const count = Math.max(1, Math.round(r.totalLen / 1.15));
        const speed = r.carrier === "h2" ? 0.48 : 0.36;
        for (let k = 0; k < count; k++) {
          const u = ((flowTime * speed) / r.totalLen + k / count) % 1;
          const pos = project(xform(sampleRoute(r, u)));
          ctx.beginPath();
          ctx.arc(pos[0], pos[1], 3.1 * dpr, 0, Math.PI * 2);
          ctx.fillStyle = "#ffffff";
          ctx.fill();
          ctx.strokeStyle = col;
          ctx.lineWidth = 1.6 * dpr;
          ctx.stroke();
        }
      }
      ctx.restore();
    }

    // 5. Interactive numbered component badges (1–14)
    badgeHits = [];
    if (showBadges) {
      const rBadge = 9.5 * dpr;
      ctx.save();
      ctx.font = `700 ${10 * dpr}px system-ui, -apple-system, "Segoe UI", sans-serif`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      for (const comp of LAB_COMPONENTS) {
        const p = project(xform(comp.pos));
        const isHi = highlightComp === comp.id;
        badgeHits.push({ comp, x: p[0], y: p[1], r: rBadge * 1.4 });

        ctx.beginPath();
        ctx.arc(p[0], p[1], isHi ? rBadge * 1.18 : rBadge, 0, Math.PI * 2);
        ctx.fillStyle = isHi ? "#b8402c" : "rgba(251, 252, 251, 0.94)";
        ctx.fill();
        ctx.strokeStyle = isHi ? "#ffffff" : INK;
        ctx.lineWidth = 1.4 * dpr;
        ctx.stroke();

        ctx.fillStyle = isHi ? "#ffffff" : INK;
        ctx.fillText(String(comp.id), p[0], p[1] + 0.5 * dpr);
      }
      ctx.restore();
    }
  }

  const MIN_ZOOM = 0.6;
  const MAX_ZOOM = 2.8;
  const clampZoom = (z) => Math.max(MIN_ZOOM, Math.min(MAX_ZOOM, z));
  const notifyZoom = () => {
    if (opts.onZoom) opts.onZoom(targetCam.zoom);
  };

  function tick(now) {
    if (!inView) {
      rafId = 0;
      return;
    }
    if (!lastFrame) lastFrame = now;
    const dt = Math.min(0.05, (now - lastFrame) / 1000);
    lastFrame = now;

    if (!reduceMotion) flowTime += dt;

    // Smoothly interpolate camera toward preset target when not dragging
    if (!dragging) {
      const k = Math.min(1, dt * 6.5);
      cam.yaw += (targetCam.yaw - cam.yaw) * k;
      cam.pitch += (targetCam.pitch - cam.pitch) * k;
      cam.zoom += (targetCam.zoom - cam.zoom) * k;
      cam.tx += (targetCam.tx - cam.tx) * k;
      cam.ty += (targetCam.ty - cam.ty) * k;
    }

    draw();
    rafId = requestAnimationFrame(tick);
  }

  function startLoop() {
    if (!rafId) {
      lastFrame = 0;
      rafId = requestAnimationFrame(tick);
    }
  }

  // Mouse-wheel / trackpad zoom + pinch-to-zoom
  canvas.addEventListener(
    "wheel",
    (ev) => {
      ev.preventDefault();
      const factor = ev.deltaY < 0 ? 1.12 : 1 / 1.12;
      targetCam.zoom = clampZoom(targetCam.zoom * factor);
      notifyZoom();
      startLoop();
    },
    { passive: false },
  );

  // Two-finger pinch zoom on touch screens
  const pointers = new Map();
  let pinchStartDist = 0;
  let pinchStartZoom = 1;

  // Pointer orbit + click-on-badge selection (Shift+drag or right-drag to pan)
  let moved = false;
  let panning = false;
  canvas.addEventListener("contextmenu", (ev) => ev.preventDefault());
  canvas.addEventListener("pointerdown", (ev) => {
    pointers.set(ev.pointerId, { x: ev.clientX, y: ev.clientY });
    canvas.setPointerCapture(ev.pointerId);
    if (pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      pinchStartDist = Math.hypot(b.x - a.x, b.y - a.y) || 1;
      pinchStartZoom = targetCam.zoom;
      dragging = false;
      startLoop();
      return;
    }
    dragging = true;
    panning = ev.shiftKey || ev.button === 2;
    moved = false;
    lastX = ev.clientX;
    lastY = ev.clientY;
    canvas.classList.add("is-dragging");
    startLoop();
  });

  canvas.addEventListener("pointermove", (ev) => {
    if (pointers.has(ev.pointerId)) {
      pointers.set(ev.pointerId, { x: ev.clientX, y: ev.clientY });
    }
    if (pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      const dist = Math.hypot(b.x - a.x, b.y - a.y);
      targetCam.zoom = clampZoom(pinchStartZoom * (dist / pinchStartDist));
      cam.zoom = targetCam.zoom;
      notifyZoom();
      draw();
      return;
    }
    if (!dragging) return;
    const dx = ev.clientX - lastX;
    const dy = ev.clientY - lastY;
    if (Math.abs(dx) + Math.abs(dy) > 3) moved = true;
    lastX = ev.clientX;
    lastY = ev.clientY;
    if (panning) {
      const panScale = 0.012 / cam.zoom;
      cam.tx = Math.max(-4.2, Math.min(4.2, cam.tx - dx * panScale));
      cam.ty = Math.max(0.2, Math.min(2.4, cam.ty + dy * panScale));
    } else {
      cam.yaw += dx * 0.008;
      cam.pitch = Math.max(0.05, Math.min(1.05, cam.pitch + dy * 0.007));
    }
    targetCam = { ...cam };
    draw();
  });

  const endDrag = (ev) => {
    pointers.delete(ev.pointerId);
    if (dragging && !moved && !panning && showBadges) {
      const rect = canvas.getBoundingClientRect();
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const px = (ev.clientX - rect.left) * dpr;
      const py = (ev.clientY - rect.top) * dpr;
      let hit = null;
      for (const b of badgeHits) {
        if (Math.hypot(px - b.x, py - b.y) <= b.r) {
          hit = b.comp;
          break;
        }
      }
      highlightComp = hit ? (highlightComp === hit.id ? null : hit.id) : null;
      if (opts.onSelect) opts.onSelect(highlightComp);
      draw();
    }
    dragging = false;
    panning = false;
    canvas.classList.remove("is-dragging");
  };
  canvas.addEventListener("pointerup", endDrag);
  canvas.addEventListener("pointercancel", (ev) => {
    pointers.delete(ev.pointerId);
    dragging = false;
    panning = false;
    canvas.classList.remove("is-dragging");
  });

  if ("IntersectionObserver" in window) {
    const io = new IntersectionObserver(
      (entries) => {
        inView = entries[0]?.isIntersecting ?? true;
        if (inView) startLoop();
      },
      { threshold: 0.05 },
    );
    io.observe(canvas);
  }

  window.addEventListener("resize", draw);
  notifyZoom();
  draw();
  startLoop();

  return {
    setView(name) {
      if (VIEWS[name]) {
        targetCam = { ...VIEWS[name] };
        notifyZoom();
        startLoop();
      }
    },
    zoomBy(factor) {
      targetCam.zoom = clampZoom(targetCam.zoom * factor);
      notifyZoom();
      startLoop();
    },
    resetZoom() {
      targetCam.zoom = 1.0;
      notifyZoom();
      startLoop();
    },
    setCarrier(id) {
      activeCarrier = id;
      draw();
    },
    setBadges(on) {
      showBadges = on;
      draw();
    },
    setHighlight(id) {
      highlightComp = id;
      draw();
    },
  };
}
