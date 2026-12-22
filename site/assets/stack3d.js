// Lightweight 3D product-assembly & turntable animation of an alkaline electrolyser stack:
// 1) starts from a single circular bipolar cell,
// 2) stacks all 16 circular cells + separators,
// 3) mounts the two octagonal end plates and threads the four tie rods,
// 4) screws the eight hex bolts/nuts onto the end plates,
// 5) continues smooth 360° turntable rotation (with click-and-drag orbit).
// Uses exact back-to-front layer ordering along the stack axis so convex parts never
// clip, bleed through, or disappear at any angle.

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

function buildStackScene() {
  const plateR = 1.06;
  const plateT = 0.19;
  const cellSpan = 2.25;
  const zBack = -cellSpan / 2 - plateT;
  const zFront = cellSpan / 2;
  const octOffset = Math.PI / 8;

  const plateColor = "#d8e3cd";
  const cellColor = "#f4f7f6";
  const gasketColor = "#7a8b8c";
  const rodColor = "#bcc6c5";
  const boltColor = "#4e5e64";

  const backPlate = makePrism(0, 0, zBack, zBack + plateT, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });
  const frontPlate = makePrism(0, 0, zFront, zFront + plateT, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });

  const boltOffset = 0.57;
  const corners = [
    [-boltOffset, -boltOffset],
    [boltOffset, -boltOffset],
    [boltOffset, boltOffset],
    [-boltOffset, boltOffset],
  ];
  const boltR = 0.11;
  const boltH = 0.085;
  const backBolts = corners.map(([bx, by]) => ({
    bx,
    by,
    prism: makePrism(bx, by, zBack - boltH, zBack, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    }),
  }));
  const frontBolts = corners.map(([bx, by]) => ({
    bx,
    by,
    prism: makePrism(bx, by, zFront + plateT, zFront + plateT + boltH, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    }),
  }));

  const nCells = 16;
  const centerIdx = Math.floor(nCells / 2); // seed cell shown first
  const pitch = cellSpan / nCells;
  const cellR = 0.68;
  const discT = pitch * 0.68;
  const gapT = pitch - discT;
  const rodR = 0.052;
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

  return { nCells, centerIdx, backBolts, backPlate, slices, frontPlate, frontBolts };
}

// Transform a point with optional local Z translation and axial spin around (cx, cy)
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

export function initStack3D(canvas, replayBtn) {
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  if (!ctx) return;

  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const scene = buildStackScene();
  const lightDir = norm3([-0.5, -0.7, 0.75]);

  // Assembly timeline (seconds)
  const T_CELL_HOLD = 0.7;      // single circular cell alone
  const T_STACK_START = 0.7;    // remaining cells slide in outward from center
  const T_STACK_END = 3.1;
  const T_PLATES_START = 3.0;   // octagonal end plates clamp inward
  const T_PLATES_END = 4.2;
  const T_RODS_START = 3.9;     // four tie rods thread through the stack
  const T_RODS_END = 5.0;
  const T_BOLTS_START = 4.8;    // eight hex bolts spin & screw in
  const T_BOLTS_END = 6.2;

  let animTime = reduceMotion ? T_BOLTS_END + 1 : 0;
  let yaw = -0.62;
  let pitch = -0.42;
  let dragging = false;
  let lastX = 0;
  let lastY = 0;
  let inView = true;
  let rafId = 0;
  let lastTime = 0;

  if (replayBtn) {
    if (reduceMotion) {
      replayBtn.hidden = true;
    } else {
      replayBtn.addEventListener("click", () => {
        animTime = 0;
        startLoop();
      });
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
    const W = canvas.width;
    const H = canvas.height;
    ctx.clearRect(0, 0, W, H);

    const scale = Math.min(W, H) * 0.295;
    const camDist = 7.2;
    const cx = W * 0.5;
    const cy = H * 0.5;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);

    const xform = (p) => rotX(rotY(p, yaw), pitch);
    const project = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * scale * f, cy + p[1] * scale * f];
    };

    // Assembly progress values in [0, 1]
    const stackProg = clamp01((animTime - T_STACK_START) / (T_STACK_END - T_STACK_START));
    const plateProg = easeOutCubic(clamp01((animTime - T_PLATES_START) / (T_PLATES_END - T_PLATES_START)));
    const rodProg = easeInOutCubic(clamp01((animTime - T_RODS_START) / (T_RODS_END - T_RODS_START)));
    const boltProg = easeOutCubic(clamp01((animTime - T_BOLTS_START) / (T_BOLTS_END - T_BOLTS_START)));

    // Grounded shadow grows smoothly as the stack assembles
    const shadowRx = scale * (0.65 + 0.8 * easeOutCubic(stackProg));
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

    const drawBolts = (bolts, sign) => {
      if (boltProg <= 0) return;
      const tz = sign * (1 - boltProg) * 0.52;
      const spin = sign * (1 - boltProg) * Math.PI * 3.0; // 1.5 full screwing turns
      const alpha = clamp01(boltProg * 3.5);
      const ordered = bolts
        .map((b) => ({
          b,
          z: xform([b.prism.center[0], b.prism.center[1], b.prism.center[2] + tz])[2],
        }))
        .sort((a, b) => a.z - b.z);
      for (const { b } of ordered) {
        drawPrism(b.prism, { alpha, tz, spin, spinCx: b.bx, spinCy: b.by });
      }
    };

    const axisZ = xform([0, 0, 1]);
    const frontFacing = axisZ[2] >= 0;
    const orderedSlices = frontFacing ? scene.slices : [...scene.slices].reverse();

    // Per-slice cell arrival timing: center cell is present from t=0, others cascade outward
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

    // How many axial rod segments have threaded through from back (k=0) to front (k=nCells-1)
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

        // 1. Tie rods behind this cell disc
        for (const item of rodsWithZ) {
          if (item.z < cellZ) drawPrism(item.r, { alpha: rodAlpha });
        }

        // 2. Cell disc and separator gasket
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

        // 3. Tie rods in front of this cell disc
        for (const item of rodsWithZ) {
          if (item.z >= cellZ) drawPrism(item.r, { alpha: rodAlpha });
        }
      }
    };

    const drawEndPlate = (plate, sign) => {
      if (plateProg <= 0) return;
      drawPrism(plate, {
        alpha: clamp01(plateProg * 2.8),
        tz: sign * (1 - plateProg) * 0.85,
      });
    };

    // Exact hierarchical back-to-front layer order at every frame of the assembly
    if (frontFacing) {
      drawBolts(scene.backBolts, -1);
      drawEndPlate(scene.backPlate, -1);
      drawMiddle();
      drawEndPlate(scene.frontPlate, 1);
      drawBolts(scene.frontBolts, 1);
    } else {
      drawBolts(scene.frontBolts, 1);
      drawEndPlate(scene.frontPlate, 1);
      drawMiddle();
      drawEndPlate(scene.backPlate, -1);
      drawBolts(scene.backBolts, -1);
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
        yaw += dt * 0.45;
      }
    }
    draw();
    if (!reduceMotion || dragging) {
      rafId = requestAnimationFrame(tick);
    } else {
      rafId = 0;
    }
  }

  function startLoop() {
    if (!rafId) {
      lastTime = 0;
      rafId = requestAnimationFrame(tick);
    }
  }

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
