// Lightweight 3D turntable animation of an alkaline electrolyser stack:
// two octagonal end plates, stacked circular bipolar cells, four tie rods and corner bolts.
// Pure Canvas 2D with painter's-algorithm depth sorting and crisp technical ink outlines.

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

function shadeHex(hex, factor) {
  const n = parseInt(hex.slice(1), 16);
  const clamp = (v) => Math.max(0, Math.min(255, Math.round(v)));
  const r = clamp(((n >> 16) & 255) * factor);
  const g = clamp(((n >> 8) & 255) * factor);
  const b = clamp((n & 255) * factor);
  return `rgb(${r},${g},${b})`;
}

// Build a prism/cylinder along Z from z0 to z1 with `sides` vertices at radius `r`.
// edgeMode for side quads: "all" (faceted prism), "rim" (smooth circular cylinder),
// "axial" (segmented rod without internal ring cuts), or "none".
function addPrism(faces, cx, cy, z0, z1, r, sides, angleOffset, color, opts = {}) {
  const { caps = true, strokeCap = true, edgeMode = "all", lw = 1.3 } = opts;
  const front = [];
  const back = [];
  for (let i = 0; i < sides; i++) {
    const a = angleOffset + (i * Math.PI * 2) / sides;
    const x = cx + r * Math.cos(a);
    const y = cy + r * Math.sin(a);
    back.push([x, y, z0]);
    front.push([x, y, z1]);
  }
  if (caps) {
    // Outward normal +Z for front, -Z for back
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
}

function buildStackMesh() {
  const faces = [];

  // Overall stack proportions (centered at origin along Z)
  const plateR = 1.06;
  const plateT = 0.19;
  const cellSpan = 1.38;
  const zBack = -cellSpan / 2 - plateT;
  const zFront = cellSpan / 2;
  const octOffset = Math.PI / 8; // flat top/bottom/left/right octagon

  const plateColor = "#d8e3cd"; // soft sage/nickel end plate
  const cellColor = "#f4f7f6";  // bright metallic cell disc
  const gasketColor = "#7a8b8c";
  const rodColor = "#bcc6c5";
  const boltColor = "#4e5e64";

  // 1. Front and back octagonal end plates
  addPrism(faces, 0, 0, zBack, zBack + plateT, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });
  addPrism(faces, 0, 0, zFront, zFront + plateT, plateR, 8, octOffset, plateColor, {
    caps: true,
    strokeCap: true,
    edgeMode: "all",
    lw: 1.4,
  });

  // 2. Stacked circular bipolar cell discs between the end plates
  const nCells = 9;
  const pitch = cellSpan / nCells;
  const cellR = 0.78;
  const discT = pitch * 0.68;
  const gapT = pitch - discT;
  for (let k = 0; k < nCells; k++) {
    const z0 = -cellSpan / 2 + k * pitch + gapT * 0.5;
    const z1 = z0 + discT;
    addPrism(faces, 0, 0, z0, z1, cellR, 28, 0, cellColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "rim",
      lw: 1.15,
    });
    // Subtle dark separator/gasket ring between adjacent cells
    if (k < nCells - 1) {
      addPrism(faces, 0, 0, z1, z1 + gapT, cellR * 0.94, 20, 0, gasketColor, {
        caps: false,
        edgeMode: "none",
      });
    }
  }

  // 3. Four corner tie rods (segmented along Z for accurate depth sorting)
  const boltOffset = 0.54;
  const corners = [
    [-boltOffset, -boltOffset],
    [boltOffset, -boltOffset],
    [boltOffset, boltOffset],
    [-boltOffset, boltOffset],
  ];
  const rodR = 0.062;
  const rodSegs = nCells;
  const segLen = cellSpan / rodSegs;
  for (const [bx, by] of corners) {
    for (let s = 0; s < rodSegs; s++) {
      const zs0 = -cellSpan / 2 + s * segLen;
      const zs1 = zs0 + segLen;
      addPrism(faces, bx, by, zs0, zs1, rodR, 8, 0, rodColor, {
        caps: false,
        edgeMode: "axial",
        lw: 0.75,
      });
    }
    // 4. Protruding hex bolts/nuts on both outer end-plate faces
    const boltR = 0.115;
    const boltH = 0.08;
    addPrism(faces, bx, by, zFront + plateT, zFront + plateT + boltH, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    });
    addPrism(faces, bx, by, zBack - boltH, zBack, boltR, 6, 0, boltColor, {
      caps: true,
      strokeCap: true,
      edgeMode: "all",
      lw: 1.1,
    });
  }

  return faces;
}

export function initStack3D(canvas) {
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  if (!ctx) return;

  const reduceMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const faces = buildStackMesh();
  const lightDir = norm3([-0.45, -0.65, 0.85]);

  // Initial 3/4 isometric-like angle matching the reference stack orientation
  let yaw = -0.68;
  let pitch = 0.38;
  let dragging = false;
  let lastX = 0;
  let lastY = 0;
  let inView = true;
  let rafId = 0;
  let lastTime = 0;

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

    const scale = Math.min(W, H) * 0.34;
    const camDist = 6.2;
    const cx = W * 0.5;
    const cy = H * 0.52;

    const project = (p) => {
      const f = camDist / (camDist - p[2]);
      return [cx + p[0] * scale * f, cy + p[1] * scale * f, p[2]];
    };

    // Transform faces, cull backfaces, compute lighting and depth
    const drawList = [];
    for (const face of faces) {
      const rpts = face.pts.map((pt) => rotX(rotY(pt, yaw), pitch));
      const e1 = sub3(rpts[1], rpts[0]);
      const e2 = sub3(rpts[2], rpts[0]);
      const n = norm3(cross3(e1, e2));

      // Perspective view vector from face centroid toward camera at (0, 0, camDist)
      let mx = 0, my = 0, mz = 0;
      for (const p of rpts) {
        mx += p[0];
        my += p[1];
        mz += p[2];
      }
      const inv = 1 / rpts.length;
      mx *= inv; my *= inv; mz *= inv;

      const view = [0 - mx, 0 - my, camDist - mz];
      if (dot3(n, view) <= 0) continue;

      const diff = Math.max(0, dot3(n, lightDir));
      const shade = 0.62 + 0.42 * diff;
      drawList.push({
        pts2d: rpts.map(project),
        depth: mz,
        fill: shadeHex(face.color, shade),
        edgeMode: face.edgeMode,
        lw: face.lw,
      });
    }

    drawList.sort((a, b) => a.depth - b.depth);

    // Soft grounded shadow ellipse beneath the stack
    const shadowY = cy + scale * 1.16;
    const grad = ctx.createRadialGradient(cx, shadowY, scale * 0.1, cx, shadowY, scale * 1.15);
    grad.addColorStop(0, "rgba(38, 50, 56, 0.15)");
    grad.addColorStop(1, "rgba(38, 50, 56, 0)");
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.ellipse(cx, shadowY, scale * 1.15, scale * 0.24, 0, 0, Math.PI * 2);
    ctx.fill();

    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    ctx.lineJoin = "round";
    ctx.lineCap = "round";

    for (const item of drawList) {
      const pts = item.pts2d;
      ctx.beginPath();
      ctx.moveTo(pts[0][0], pts[0][1]);
      for (let i = 1; i < pts.length; i++) ctx.lineTo(pts[i][0], pts[i][1]);
      ctx.closePath();

      ctx.fillStyle = item.fill;
      ctx.fill();

      if (item.edgeMode === "all") {
        ctx.strokeStyle = INK;
        ctx.lineWidth = (item.lw || 1.2) * dpr;
        ctx.stroke();
      } else if (item.edgeMode === "rim" && pts.length === 4) {
        // Only circular front/back rims (0-1 and 2-3), keeping curved body smooth
        ctx.beginPath();
        ctx.moveTo(pts[0][0], pts[0][1]);
        ctx.lineTo(pts[1][0], pts[1][1]);
        ctx.moveTo(pts[2][0], pts[2][1]);
        ctx.lineTo(pts[3][0], pts[3][1]);
        ctx.strokeStyle = INK;
        ctx.lineWidth = (item.lw || 1.1) * dpr;
        ctx.stroke();
      } else if (item.edgeMode === "axial" && pts.length === 4) {
        // Only axial rod edges (1-2 and 3-0), hiding internal Z-segmentation cuts
        ctx.beginPath();
        ctx.moveTo(pts[1][0], pts[1][1]);
        ctx.lineTo(pts[2][0], pts[2][1]);
        ctx.moveTo(pts[3][0], pts[3][1]);
        ctx.lineTo(pts[0][0], pts[0][1]);
        ctx.strokeStyle = "rgba(38, 50, 56, 0.55)";
        ctx.lineWidth = (item.lw || 0.75) * dpr;
        ctx.stroke();
      }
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

    if (!dragging && !reduceMotion) {
      yaw += dt * 0.48; // smooth circular 3D turntable rotation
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

  // Interactive pointer drag to orbit freely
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
    pitch = Math.max(-1.1, Math.min(1.1, pitch + dy * 0.01));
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
