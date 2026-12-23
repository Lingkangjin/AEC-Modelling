// Lightweight 3D product-assembly & turntable animation of a circular pressurised
// alkaline water electrolyser (AWE/AEC) stack:
//   1) Single circular bipolar cell
//   2) Stacking 16 bipolar cells + Zirfon separator rings + insulating end liners
//   3) Mounting heavy octagonal end plates with flanged KOH inlet & H2 / O2 outlet nozzles
//   4) Inserting the 4 tie rods (with attached hex bolt heads) & spinning front nuts tight
//   5) Continuous 360° turntable showcase (with interactive click-and-drag orbit)
// Uses exact hierarchical back-to-front layer ordering along the stack axis so convex
// parts never clip, bleed through, or disappear at any angle.

const INK = "#263238";

function rotY(p, a) {
  const c = Math.cos(a), s = Math.sin(a);
  return [p[0] * c + p[2] * s, p[1], -p[0] * s + p[2] * c];
}

function rotX(p, a) {
  const c = Math.cos(a), s = Math.sin(a);
  return [p[0], p[1] * c - p[2] * s, p[1] * s + p[2] * c];
}

function sub3(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}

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

function dot3(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

function clamp01(x) {
  return x < 0 ? 0 : x > 1 ? 1 : x;
}

function easeOutCubic(t) {
  return 1 - (1 - t) ** 3;
}

function easeInOutCubic(t) {
  return t < 0.5 ? 4 * t * t * t : 1 - ((-2 * t + 2) ** 3) / 2;
}

function shadeHex(hex, factor) {
  const n = parseInt(hex.slice(1), 16);
  const clamp = (v) => Math.max(0, Math.min(255, Math.round(v)));
  const r = clamp(((n >> 16) & 255) * factor);
  const g = clamp(((n >> 8) & 255) * factor);
  const b = clamp((n & 255) * factor);
  return `rgb(${r},${g},${b})`;
}

// Create a convex prism/cylinder along Z from z0 to z1.
function makePrism(cx, cy, z0, z1, r, sides, angleOffset, color, opts = {}) {
  const { caps = true, strokeCap = true, edgeMode = "all", lw = 1.3 } = opts;
  const front = [];
  const back = [];
  const faces = [];
  for (let i = 0; i < sides; i++) {
    const a = angleOffset + (i * Math.PI * 2) / sides;
    const x = cx + r * Math.cos(a);
    const y = cy + r * Math.sin(a);
    back.push([x, y, z0]);
    front.push([x, y, z1]);
  }
  if (caps) {
    faces.push({ pts: front, color, edgeMode: strokeCap ? "all" : "none", lw });
    faces.push({ pts: [...back].reverse(), color, edgeMode: strokeCap ? "all" : "none", lw });
  }
  for (let i = 0; i < sides; i++) {
    const j = (i + 1) % sides;
    faces.push({
      pts: [back[i], back[j], front[j], front[i]],
      color,
      edgeMode,
      lw,
    });
  }
  return { center: [cx, cy, (z0 + z1) * 0.5], faces };
}

// Build a flanged pipe nozzle protruding along dir * Z (+1 = front plate, -1 = back plate).
function makeNozzle(cx, cy, zBase, dir, pipeR, pipeLen, flangeR, flangeT, color, boreColor) {
  const zSpan = (a, b) => (dir > 0 ? [zBase + a, zBase + b] : [zBase - b, zBase - a]);
  const [b0, b1] = zSpan(0, pipeLen - flangeT);
  const [f0, f1] = zSpan(pipeLen - flangeT, pipeLen);
  const [o0, o1] = zSpan(pipeLen, pipeLen + 0.008);

  const barrel = makePrism(cx, cy, b0, b1, pipeR, 16, 0, color, {
    caps: false,
    edgeMode: "rim",
    lw: 1.0,
  });
  const flange = makePrism(cx, cy, f0, f1, flangeR, 18, 0, color, {
    caps: true,
    strokeCap: true,
    edgeMode: "rim",
    lw: 1.1,
  });
  const bore = makePrism(cx, cy, o0, o1, pipeR * 0.62, 14, 0, boreColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "none",
    lw: 0.9,
  });
  return {
    dir,
    center: [cx, cy, zBase + dir * pipeLen * 0.5],
    tip: [cx, cy, zBase + dir * pipeLen],
    barrel,
    flange,
    bore,
  };
}

function buildStackScene() {
  const plateR = 1.08;
  const plateT = 0.19;
  const insT = 0.045; // PTFE/PPS electrical insulation liner inside each end plate
  const cellSpan = 2.25;
  const zBackIns = -cellSpan / 2 - insT;
  const zBack = zBackIns - plateT;
  const zFrontIns = cellSpan / 2;
  const zFront = zFrontIns + insT;
  const zFrontFace = zFront + plateT;
  const octOffset = Math.PI / 8;

  const plateColor = "#d8e3cd";  // octagonal structural steel end plate
  const insColor = "#e5eceb";    // electrical insulating liner
  const cellColor = "#f4f7f6";   // circular nickel-plated bipolar plate
  const gasketColor = "#7a8b8c"; // Zirfon diaphragm / gasket frame
  const rodColor = "#bcc6c5";    // stainless tie rod
  const washerColor = "#90a1a5"; // Belleville spring washer
  const boltColor = "#4a5a60";   // hex bolt head / nut
  const lyeInColor = "#3b6fb6";  // cold KOH lye inlet
  const h2OutColor = "#b8402c";  // warm H2 + lye outlet
  const o2OutColor = "#c08a1e";  // warm O2 + lye outlet

  // Structural octagonal end plates + inner insulating liners
  const backPlate = makePrism(0, 0, zBack, zBack + plateT, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });
  const backInsulator = makePrism(0, 0, zBackIns, zBackIns + insT, 0.78, 28, 0, insColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "rim",
    lw: 0.9,
  });
  const frontInsulator = makePrism(0, 0, zFrontIns, zFrontIns + insT, 0.78, 28, 0, insColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "rim",
    lw: 0.9,
  });
  const frontPlate = makePrism(0, 0, zFront, zFrontFace, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });

  // Z-flow flanged process nozzles on opposite end plates:
  // Front end plate (+Z, bottom) = cold KOH lye inlet
  // Back end plate (-Z, top)     = warm H2 + lye outlet & O2 + lye outlet
  const frontNozzles = [
    {
      ...makeNozzle(0, 0.48, zFrontFace, 1, 0.088, 0.25, 0.145, 0.055, lyeInColor, "#23436e"),
      label: "KOH lye in",
      labelColor: "#2f5d8a",
      dx: 0.36,
      dy: 0.42,
    },
  ];
  const backNozzles = [
    {
      ...makeNozzle(-0.27, -0.44, zBack, -1, 0.078, 0.25, 0.132, 0.052, h2OutColor, "#6d2519"),
      label: "H₂ + lye out",
      labelColor: "#b8402c",
      dx: -0.52,
      dy: -0.46,
    },
    {
      ...makeNozzle(0.27, -0.44, zBack, -1, 0.078, 0.25, 0.132, 0.052, o2OutColor, "#735111"),
      label: "O₂ + lye out",
      labelColor: "#9a6b0d",
      dx: 0.52,
      dy: -0.46,
    },
  ];

  // Four corner tie-rod positions (outside circular cells: dist 0.82 > cellR 0.68 + rodR 0.052)
  const boltOffset = 0.58;
  const corners = [
    [-boltOffset, -boltOffset],
    [boltOffset, -boltOffset],
    [boltOffset, boltOffset],
    [-boltOffset, boltOffset],
  ];
  const rodR = 0.052;
  const boltR = 0.11;
  const boltH = 0.085;
  const washerR = 0.135;
  const washerT = 0.028;

  // Back bolt heads + washers (rigidly attached to the back end of the 4 tie rods)
  const backTieHeads = corners.map(([bx, by]) => ({
    bx,
    by,
    washer: makePrism(bx, by, zBack - washerT, zBack, washerR, 14, 0, washerColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "rim",
      lw: 0.9,
    }),
    head: makePrism(bx, by, zBack - washerT - boltH, zBack - washerT, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    }),
  }));

  // Front threaded rod tips + Belleville washers + hex nuts
  const frontNuts = corners.map(([bx, by]) => ({
    bx,
    by,
    tip: makePrism(bx, by, zFrontFace, zFrontFace + washerT + boltH + 0.05, rodR, 10, 0, rodColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "rim",
      lw: 0.85,
    }),
    washer: makePrism(bx, by, zFrontFace, zFrontFace + washerT, washerR, 14, 0, washerColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "rim",
      lw: 0.9,
    }),
    nut: makePrism(bx, by, zFrontFace + washerT, zFrontFace + washerT + boltH, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    }),
  }));

  // Middle cell pack: 16 circular bipolar cells + Zirfon separator rings + segmented tie rods
  const nCells = 16;
  const centerIdx = Math.floor(nCells / 2);
  const pitch = cellSpan / nCells;
  const cellR = 0.68;
  const discT = pitch * 0.68;
  const gapT = pitch - discT;
  const slices = [];

  for (let k = 0; k < nCells; k++) {
    const sliceZ0 = -cellSpan / 2 + k * pitch;
    const sliceZ1 = sliceZ0 + pitch;
    const discZ0 = sliceZ0 + gapT * 0.5;
    const discZ1 = discZ0 + discT;

    const cell = makePrism(0, 0, discZ0, discZ1, cellR, 28, 0, cellColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "rim",
      lw: 1.15,
    });
    const gasket =
      k < nCells - 1
        ? makePrism(0, 0, discZ1, discZ1 + gapT, cellR * 0.93, 20, 0, gasketColor, {
            caps: false,
            edgeMode: "none",
          })
        : null;
    const rods = corners.map(([bx, by]) =>
      makePrism(bx, by, sliceZ0, sliceZ1, rodR, 8, 0, rodColor, {
        caps: false,
        edgeMode: "axial",
        lw: 0.85,
      }),
    );

    slices.push({
      k,
      distFromCenter: Math.abs(k - centerIdx),
      dirFromCenter: k < centerIdx ? -1 : k > centerIdx ? 1 : 0,
      cell,
      gasket,
      rods,
    });
  }

  return {
    nCells,
    centerIdx,
    zBack,
    corners,
    rodR,
    rodColor,
    backTieHeads,
    backNozzles,
    backPlate,
    backInsulator,
    slices,
    frontInsulator,
    frontPlate,
    frontNozzles,
    frontNuts,
  };
}

function applyPartTransform(p, tz, spinAngle, spinCx, spinCy) {
  let x = p[0], y = p[1], z = p[2] + tz;
  if (spinAngle) {
    const dx = x - spinCx;
    const dy = y - spinCy;
    const c = Math.cos(spinAngle), s = Math.sin(spinAngle);
    x = spinCx + dx * c - dy * s;
    y = spinCy + dx * s + dy * c;
  }
  return [x, y, z];
}

export function initStack3D(canvas, replayBtn, captionEl, zoomControls = {}) {
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  if (!ctx) return;

  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const scene = buildStackScene();
  const lightDir = norm3([-0.5, -0.7, 0.75]);

  // Assembly timeline (seconds)
  const T_STACK_START = 0.9;
  const T_STACK_END = 3.3;
  const T_PLATES_START = 3.2;
  const T_PLATES_END = 4.6;
  const T_RODS_START = 4.5;   // tie rods + attached back bolt heads slide through together
  const T_RODS_END = 5.9;
  const T_NUTS_START = 5.5;   // front Belleville washers & hex nuts spin tight onto rod tips
  const T_NUTS_END = 6.9;
  const T_CAPTION_FADE = 8.8; // caption fades out smoothly after assembly completes

  const STAGES = [
    [0, "1 / 5 · Single circular bipolar cell"],
    [T_STACK_START, "2 / 5 · Stacking 16 cells & Zirfon separators"],
    [T_PLATES_START, "3 / 5 · Clamping end plates, KOH inlet & H₂/O₂ outlets"],
    [T_RODS_START, "4 / 5 · Inserting tie-rod bolts & tightening nuts"],
    [T_NUTS_END, "5 / 5 · Pressurised alkaline stack assembled"],
  ];

  let animTime = reduceMotion ? T_CAPTION_FADE + 2 : 0;
  let yaw = -0.58;
  let pitch = -0.40;
  let zoom = 1.0;
  let targetZoom = 1.0;
  const clampZoom = (z) => Math.max(0.65, Math.min(1.85, z));
  let dragging = false;
  let lastX = 0;
  let lastY = 0;
  let inView = true;
  let rafId = 0;
  let lastTime = 0;
  let lastCaption = "";

  if (replayBtn) {
    if (reduceMotion) {
      replayBtn.hidden = true;
    } else {
      replayBtn.addEventListener("click", () => {
        animTime = 0;
        lastCaption = "";
        startLoop();
      });
    }
  }

  function updateCaption() {
    if (!captionEl) return;
    if (reduceMotion || animTime >= T_CAPTION_FADE) {
      captionEl.classList.add("is-faded");
      return;
    }
    captionEl.classList.remove("is-faded");
    let text = STAGES[0][1];
    for (const [t, label] of STAGES) {
      if (animTime >= t) text = label;
    }
    if (text !== lastCaption) {
      captionEl.textContent = text;
      lastCaption = text;
    }
  }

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
    updateCaption();

    const W = canvas.width;
    const H = canvas.height;
    ctx.clearRect(0, 0, W, H);

    const scale = Math.min(W, H) * 0.285 * zoom;
    const camDist = 7.4;
    const cx = W * 0.5;
    const cy = H * 0.5;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);

    const xform = (p) => rotX(rotY(p, yaw), pitch);
    const project = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * scale * f, cy + p[1] * scale * f];
    };

    const stackProg = clamp01((animTime - T_STACK_START) / (T_STACK_END - T_STACK_START));
    const plateProg = easeOutCubic(clamp01((animTime - T_PLATES_START) / (T_PLATES_END - T_PLATES_START)));
    const rodProg = easeInOutCubic(clamp01((animTime - T_RODS_START) / (T_RODS_END - T_RODS_START)));
    const nutProg = easeOutCubic(clamp01((animTime - T_NUTS_START) / (T_NUTS_END - T_NUTS_START)));

    // Grounded shadow grows smoothly as the stack assembles
    const shadowRx = scale * (0.62 + 0.88 * easeOutCubic(stackProg));
    const shadowY = cy + scale * 1.18;
    const grad = ctx.createRadialGradient(cx, shadowY, scale * 0.08, cx, shadowY, shadowRx);
    grad.addColorStop(0, "rgba(38, 50, 56, 0.14)");
    grad.addColorStop(1, "rgba(38, 50, 56, 0)");
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.ellipse(cx, shadowY, shadowRx, scale * 0.25, 0, 0, Math.PI * 2);
    ctx.fill();

    ctx.lineJoin = "round";
    ctx.lineCap = "round";

    const drawPrism = (prism, opts = {}) => {
      if (!prism) return;
      const { alpha = 1, tz = 0, spin = 0, spinCx = 0, spinCy = 0 } = opts;
      if (alpha <= 0.01) return;

      const prevAlpha = ctx.globalAlpha;
      if (alpha < 1) ctx.globalAlpha = alpha;

      for (const face of prism.faces) {
        const rpts = face.pts.map((pt) => xform(applyPartTransform(pt, tz, spin, spinCx, spinCy)));
        const e1 = sub3(rpts[1], rpts[0]);
        const e2 = sub3(rpts[2], rpts[0]);
        const n = norm3(cross3(e1, e2));

        let mx = 0, my = 0, mz = 0;
        for (const p of rpts) {
          mx += p[0];
          my += p[1];
          mz += p[2];
        }
        const inv = 1 / rpts.length;
        mx *= inv; my *= inv; mz *= inv;

        if (dot3(n, [-mx, -my, camDist - mz]) <= 0) continue;

        const diff = Math.max(0, dot3(n, lightDir));
        const shade = 0.62 + 0.42 * diff;
        const pts = rpts.map(project);

        ctx.beginPath();
        ctx.moveTo(pts[0][0], pts[0][1]);
        for (let i = 1; i < pts.length; i++) ctx.lineTo(pts[i][0], pts[i][1]);
        ctx.closePath();
        ctx.fillStyle = shadeHex(face.color, shade);
        ctx.fill();

        if (face.edgeMode === "all") {
          ctx.strokeStyle = INK;
          ctx.lineWidth = (face.lw || 1.2) * dpr;
          ctx.stroke();
        } else if (face.edgeMode === "rim" && pts.length === 4) {
          ctx.beginPath();
          ctx.moveTo(pts[0][0], pts[0][1]);
          ctx.lineTo(pts[1][0], pts[1][1]);
          ctx.moveTo(pts[2][0], pts[2][1]);
          ctx.lineTo(pts[3][0], pts[3][1]);
          ctx.strokeStyle = INK;
          ctx.lineWidth = (face.lw || 1.1) * dpr;
          ctx.stroke();
        } else if (face.edgeMode === "axial" && pts.length === 4) {
          ctx.beginPath();
          ctx.moveTo(pts[1][0], pts[1][1]);
          ctx.lineTo(pts[2][0], pts[2][1]);
          ctx.moveTo(pts[3][0], pts[3][1]);
          ctx.lineTo(pts[0][0], pts[0][1]);
          ctx.strokeStyle = "rgba(38, 50, 56, 0.55)";
          ctx.lineWidth = (face.lw || 0.85) * dpr;
          ctx.stroke();
        }
      }

      if (alpha < 1) ctx.globalAlpha = prevAlpha;
    };

    const axisZ = xform([0, 0, 1]);
    const frontFacing = axisZ[2] >= 0;
    const orderedSlices = frontFacing ? scene.slices : [...scene.slices].reverse();

    // Back end accessories (2 top H2/O2 outlet nozzles on back plate + 4 sliding tie-rod bolt heads)
    const drawBackTieAssemblies = () => {
      const items = [];

      if (plateProg > 0) {
        const plateTz = -(1 - plateProg) * 0.82;
        const plateAlpha = clamp01(plateProg * 2.8);
        for (const noz of scene.backNozzles) {
          items.push({
            z: xform([noz.center[0], noz.center[1], noz.center[2] + plateTz])[2],
            draw: () => {
              // On back plate (-Z), outer tip is further in -Z (drawn first when frontFacing)
              if (frontFacing) {
                drawPrism(noz.bore, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.flange, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.barrel, { alpha: plateAlpha, tz: plateTz });
              } else {
                drawPrism(noz.barrel, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.flange, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.bore, { alpha: plateAlpha, tz: plateTz });
              }
            },
          });
        }
      }

      if (rodProg > 0) {
        const slideBack = -(1 - rodProg) * 1.15;
        const alpha = clamp01(rodProg * 4);
        for (const item of scene.backTieHeads) {
          items.push({
            z: xform([item.bx, item.by, scene.zBack + slideBack * 0.5])[2],
            draw: () => {
              const tailLen = -slideBack;
              const tail =
                tailLen > 0.02
                  ? makePrism(
                      item.bx,
                      item.by,
                      scene.zBack - tailLen,
                      scene.zBack,
                      scene.rodR,
                      8,
                      0,
                      scene.rodColor,
                      { caps: false, edgeMode: "axial", lw: 0.85 },
                    )
                  : null;
              if (frontFacing) {
                drawPrism(item.head, { alpha, tz: slideBack });
                drawPrism(item.washer, { alpha, tz: slideBack });
                drawPrism(tail, { alpha });
              } else {
                drawPrism(tail, { alpha });
                drawPrism(item.washer, { alpha, tz: slideBack });
                drawPrism(item.head, { alpha, tz: slideBack });
              }
            },
          });
        }
      }

      items.sort((a, b) => a.z - b.z);
      for (const it of items) it.draw();
    };

    // Front accessories (3 flanged inlet/outlet nozzles + 4 threaded rod tips, washers & spinning nuts)
    const drawFrontAccessories = () => {
      const items = [];

      // Flanged nozzles mounted directly on the front end plate (move with the plate!)
      if (plateProg > 0) {
        const plateTz = (1 - plateProg) * 0.82;
        const plateAlpha = clamp01(plateProg * 2.8);
        for (const noz of scene.frontNozzles) {
          items.push({
            z: xform([noz.center[0], noz.center[1], noz.center[2] + plateTz])[2],
            draw: () => {
              if (frontFacing) {
                drawPrism(noz.barrel, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.flange, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.bore, { alpha: plateAlpha, tz: plateTz });
              } else {
                drawPrism(noz.bore, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.flange, { alpha: plateAlpha, tz: plateTz });
                drawPrism(noz.barrel, { alpha: plateAlpha, tz: plateTz });
              }
            },
          });
        }
      }

      // Threaded rod tips appear as the rods finish sliding through; nuts spin onto them
      const tipAlpha = clamp01((rodProg - 0.78) / 0.22);
      const nutAlpha = clamp01(nutProg * 3.5);
      const nutTz = (1 - nutProg) * 0.45;
      const nutSpin = (1 - nutProg) * Math.PI * 4.0; // 2 full tightening turns

      if (tipAlpha > 0 || nutAlpha > 0) {
        for (const fn of scene.frontNuts) {
          items.push({
            z: xform([fn.bx, fn.by, fn.nut.center[2] + nutTz * 0.5])[2],
            draw: () => {
              if (frontFacing) {
                if (tipAlpha > 0) drawPrism(fn.tip, { alpha: tipAlpha });
                if (nutAlpha > 0) {
                  drawPrism(fn.washer, { alpha: nutAlpha, tz: nutTz * 0.45 });
                  drawPrism(fn.nut, {
                    alpha: nutAlpha,
                    tz: nutTz,
                    spin: nutSpin,
                    spinCx: fn.bx,
                    spinCy: fn.by,
                  });
                }
              } else {
                if (nutAlpha > 0) {
                  drawPrism(fn.nut, {
                    alpha: nutAlpha,
                    tz: nutTz,
                    spin: nutSpin,
                    spinCx: fn.bx,
                    spinCy: fn.by,
                  });
                  drawPrism(fn.washer, { alpha: nutAlpha, tz: nutTz * 0.45 });
                }
                if (tipAlpha > 0) drawPrism(fn.tip, { alpha: tipAlpha });
              }
            },
          });
        }
      }

      items.sort((a, b) => a.z - b.z);
      for (const it of items) it.draw();
    };

    // Per-slice cell arrival timing: center cell starts alone, remaining 15 cascade outward
    const maxDist = Math.max(scene.centerIdx, scene.nCells - 1 - scene.centerIdx);
    const sliceState = (slice) => {
      if (slice.distFromCenter === 0) {
        const intro = easeOutCubic(clamp01(animTime / 0.35));
        return { alpha: intro, tz: 0 };
      }
      const delay = ((slice.distFromCenter - 1) / maxDist) * 0.72;
      const u = clamp01((stackProg - delay) / 0.28);
      if (u <= 0) return { alpha: 0, tz: 0 };
      const e = easeOutCubic(u);
      return {
        alpha: clamp01(u * 2.4),
        tz: slice.dirFromCenter * (1 - e) * 0.45,
      };
    };

    // Tie rods advance continuously from back (k=0) to front (k=nCells-1)
    const rodReach = rodProg * scene.nCells;

    const drawMiddle = () => {
      for (const slice of orderedSlices) {
        const st = sliceState(slice);
        const rodVisible = rodReach > slice.k;
        const rodAlpha = rodVisible ? clamp01(rodReach - slice.k) : 0;

        const cellCenter = [slice.cell.center[0], slice.cell.center[1], slice.cell.center[2] + st.tz];
        const cellZ = xform(cellCenter)[2];

        const rodsWithZ = rodVisible
          ? slice.rods
              .map((r) => ({ r, z: xform(r.center)[2] }))
              .sort((a, b) => a.z - b.z)
          : [];

        for (const item of rodsWithZ) {
          if (item.z < cellZ) drawPrism(item.r, { alpha: rodAlpha });
        }

        if (st.alpha > 0) {
          const gasketAlpha = st.alpha * clamp01(stackProg * 3);
          if (frontFacing) {
            drawPrism(slice.cell, st);
            drawPrism(slice.gasket, { alpha: gasketAlpha, tz: st.tz });
          } else {
            drawPrism(slice.gasket, { alpha: gasketAlpha, tz: st.tz });
            drawPrism(slice.cell, st);
          }
        }

        for (const item of rodsWithZ) {
          if (item.z >= cellZ) drawPrism(item.r, { alpha: rodAlpha });
        }
      }
    };

    const drawEndPlateAssembly = (plate, ins, sign) => {
      if (plateProg <= 0) return;
      const tz = sign * (1 - plateProg) * 0.82;
      const alpha = clamp01(plateProg * 2.8);
      // Insulating liner is on the cell-facing side of each end plate
      const insFirst = (sign === -1 && !frontFacing) || (sign === 1 && frontFacing);
      if (insFirst) {
        drawPrism(ins, { alpha, tz });
        drawPrism(plate, { alpha, tz });
      } else {
        drawPrism(plate, { alpha, tz });
        drawPrism(ins, { alpha, tz });
      }
    };

    // Exact hierarchical back-to-front layer order at every frame
    if (frontFacing) {
      drawBackTieAssemblies();
      drawEndPlateAssembly(scene.backPlate, scene.backInsulator, -1);
      drawMiddle();
      drawEndPlateAssembly(scene.frontPlate, scene.frontInsulator, 1);
      drawFrontAccessories();
    } else {
      drawFrontAccessories();
      drawEndPlateAssembly(scene.frontPlate, scene.frontInsulator, 1);
      drawMiddle();
      drawEndPlateAssembly(scene.backPlate, scene.backInsulator, -1);
      drawBackTieAssemblies();
    }

    // 3D leader-line callouts for Z-flow: bottom KOH inlet (+Z) & top H2/O2 outlets (-Z)
    const baseCalloutAlpha = clamp01((plateProg - 0.35) / 0.45);
    if (baseCalloutAlpha > 0.02) {
      const fontSize = Math.max(10.5, Math.min(12.5, W / (dpr * 33))) * dpr;
      const drawNozzleCallouts = (nozzles, dirSign) => {
        // Show callout whenever its end plate is facing forward or in 3/4 side view
        const vis = clamp01((dirSign * axisZ[2] + 0.38) / 0.55);
        const alpha = baseCalloutAlpha * vis;
        if (alpha <= 0.02) return;

        const plateTz = dirSign * (1 - plateProg) * 0.82;
        ctx.save();
        ctx.globalAlpha = alpha;
        ctx.font = `600 ${fontSize}px system-ui, -apple-system, "Segoe UI", sans-serif`;
        ctx.textBaseline = "middle";

        for (const noz of nozzles) {
          const pTip = project(xform([noz.tip[0], noz.tip[1], noz.tip[2] + plateTz]));
          const pOut = project(
            xform([noz.tip[0] + noz.dx, noz.tip[1] + noz.dy, noz.tip[2] + plateTz]),
          );
          const goLeft = pOut[0] < pTip[0];
          const padX = 6 * dpr;
          const textW = ctx.measureText(noz.label).width;
          const elbowLen = 10 * dpr;

          let lx = pOut[0] + (goLeft ? -elbowLen : elbowLen);
          const ly = Math.max(fontSize, Math.min(H - fontSize, pOut[1]));
          if (goLeft) {
            lx = Math.max(textW + padX * 2, lx);
          } else {
            lx = Math.min(W - textW - padX * 2, lx);
          }

          ctx.beginPath();
          ctx.moveTo(pTip[0], pTip[1]);
          ctx.lineTo(pOut[0], ly);
          ctx.lineTo(lx, ly);
          ctx.strokeStyle = noz.labelColor;
          ctx.lineWidth = 1.25 * dpr;
          ctx.stroke();

          ctx.beginPath();
          ctx.arc(pTip[0], pTip[1], 2.4 * dpr, 0, Math.PI * 2);
          ctx.fillStyle = noz.labelColor;
          ctx.fill();

          const pillH = fontSize * 1.45;
          const pillW = textW + padX * 1.6;
          const pillX = goLeft ? lx - pillW - 2 * dpr : lx + 2 * dpr;
          const pillY = ly - pillH * 0.5;
          ctx.fillStyle = "rgba(242, 244, 243, 0.88)";
          ctx.fillRect(pillX, pillY, pillW, pillH);

          ctx.fillStyle = noz.labelColor;
          ctx.textAlign = goLeft ? "right" : "left";
          ctx.fillText(
            noz.label,
            goLeft ? lx - padX * 0.8 - 2 * dpr : lx + padX * 0.8 + 2 * dpr,
            ly,
          );
        }
        ctx.restore();
      };

      drawNozzleCallouts(scene.frontNozzles, 1);
      drawNozzleCallouts(scene.backNozzles, -1);
    }
  }

  function tick(now) {
    if (!inView) {
      rafId = 0;
      return;
    }
    if (!lastTime) lastTime = now;
    const dt = Math.min(0.05, (now - lastTime) / 1000);
    lastTime = now;

    if (!reduceMotion) {
      animTime += dt;
      if (!dragging) {
        yaw += dt * 0.42;
      }
    }
    zoom += (targetZoom - zoom) * Math.min(1, dt * 8);
    draw();
    if (!reduceMotion || dragging || Math.abs(targetZoom - zoom) > 0.002) {
      rafId = requestAnimationFrame(tick);
    } else {
      zoom = targetZoom;
      rafId = 0;
    }
  }

  function startLoop() {
    if (!rafId) {
      lastTime = 0;
      rafId = requestAnimationFrame(tick);
    }
  }

  const applyZoom = (factor) => {
    targetZoom = clampZoom(targetZoom * factor);
    startLoop();
  };
  if (zoomControls.zoomIn) zoomControls.zoomIn.addEventListener("click", () => applyZoom(1.18));
  if (zoomControls.zoomOut) zoomControls.zoomOut.addEventListener("click", () => applyZoom(1 / 1.18));
  canvas.addEventListener(
    "wheel",
    (ev) => {
      ev.preventDefault();
      applyZoom(ev.deltaY < 0 ? 1.1 : 1 / 1.1);
    },
    { passive: false },
  );

  canvas.addEventListener("pointerdown", (ev) => {
    dragging = true;
    lastX = ev.clientX;
    lastY = ev.clientY;
    canvas.setPointerCapture(ev.pointerId);
    canvas.classList.add("is-dragging");
    startLoop();
  });

  canvas.addEventListener("pointermove", (ev) => {
    if (!dragging) return;
    const dx = ev.clientX - lastX;
    const dy = ev.clientY - lastY;
    lastX = ev.clientX;
    lastY = ev.clientY;
    yaw += dx * 0.01;
    pitch = Math.max(-1.1, Math.min(1.1, pitch - dy * 0.01));
    draw();
  });

  const endDrag = () => {
    dragging = false;
    canvas.classList.remove("is-dragging");
  };
  canvas.addEventListener("pointerup", endDrag);
  canvas.addEventListener("pointercancel", endDrag);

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
  draw();
  if (!reduceMotion) startLoop();
}
