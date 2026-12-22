/* CPU-only software scene renderer for the browser edition.
 * The renderer consumes structured Rust scene data and writes RGBA pixels
 * directly into ImageData. It does not receive or decode PNG frame streams,
 * use WebGL/WebGPU, or modify physical simulation state. */
(() => {
  const CELL_M = 1099511627776; // 2^40 m, matches cosmogenesis-viz::position
  const COLORS = {
    CosmicWeb: [126, 168, 255], GalaxyCluster: [87, 208, 196],
    Galaxy: [255, 209, 102], StellarSystem: [255, 159, 90],
    Star: [255, 244, 194], PlanetarySystem: [154, 230, 160],
    Planet: [211, 140, 255], Universe: [232, 232, 240]
  };

  function create(canvas, gpuCanvas) {
    const ctx = canvas.getContext("2d", { alpha: false });
    const gpu = window.CosmosWebGLSceneRenderer && gpuCanvas
      ? window.CosmosWebGLSceneRenderer.create(gpuCanvas) : null;
    if (gpuCanvas && !gpu) gpuCanvas.style.display = "none";
    let width = 0, height = 0, image = null, pixels = null;
    let depth = null, picks = null, background = null, pickObjects = [];
    let renderMs = 0, projected = 0, fragments = 0;

    function ensureSize(w, h) {
      w = Math.max(64, Math.min(2048, Math.floor(w)));
      h = Math.max(64, Math.min(2048, Math.floor(h)));
      if (w === width && h === height && image) return;
      width = w; height = h;
      canvas.width = w; canvas.height = h;
      image = ctx.createImageData(w, h);
      pixels = image.data;
      depth = new Float64Array(w * h);
      picks = new Uint32Array(w * h);
      background = new Uint8ClampedArray(w * h * 4);
      for (let i = 0; i < background.length; i += 4) {
        background[i] = 6; background[i + 1] = 8; background[i + 2] = 16; background[i + 3] = 255;
      }
    }

    function relative(pos, cam) {
      const c = pos.cell, o = pos.offset_m;
      const cc = cam.position_cell || [0, 0, 0];
      const co = cam.position_offset_m || [0, 0, 0];
      return [0, 1, 2].map(i => Number(BigInt(c[i]) - BigInt(cc[i])) * CELL_M + (o[i] - co[i]));
    }

    function cameraPoint(worldDelta, basis) {
      const dot = v => worldDelta[0] * v[0] + worldDelta[1] * v[1] + worldDelta[2] * v[2];
      return [dot(basis.right), dot(basis.up), dot(basis.forward)];
    }

    function project(v, fpx) {
      if (!(v[2] > 0) || !Number.isFinite(v[2])) return null;
      return [width * 0.5 + fpx * v[0] / v[2], height * 0.5 - fpx * v[1] / v[2]];
    }

    function putPixel(x, y, z, id, color, shade = 1) {
      if (x < 0 || y < 0 || x >= width || y >= height || !(z > 0)) return;
      const i = y * width + x;
      if (z >= depth[i]) return;
      depth[i] = z; picks[i] = id;
      const p = i * 4;
      pixels[p] = color[0] * shade; pixels[p + 1] = color[1] * shade;
      pixels[p + 2] = color[2] * shade; pixels[p + 3] = 255;
      fragments++;
    }

    function drawMarker(cx, cy, z, rpx, id, color) {
      const r = Math.max(0.55, Math.min(4, rpx));
      const x0 = Math.max(0, Math.floor(cx - r)), x1 = Math.min(width - 1, Math.ceil(cx + r));
      const y0 = Math.max(0, Math.floor(cy - r)), y1 = Math.min(height - 1, Math.ceil(cy + r));
      for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) {
        const dx = (x + 0.5 - cx) / r, dy = (y + 0.5 - cy) / r;
        if (dx * dx + dy * dy <= 1) putPixel(x, y, z, id, color);
      }
    }

    function drawSphere(center, radius, cx, cy, fpx, id, color) {
      const z = center[2];
      if (!(radius > 0) || z <= radius) {
        drawMarker(cx, cy, z, 1.25, id, color); return;
      }
      const angular = fpx * radius / Math.sqrt(z * z - radius * radius);
      if (!Number.isFinite(angular)) return;
      // Bound per-object raster work. Cosmological radii can project to a
      // viewport-sized disk; rasterizing that disk for hundreds of objects
      // stalls the main thread. At this scale, preserve the object as a
      // legible, depth-tested marker rather than filling a screen-sized disc.
      const rpx = Math.max(0.75, Math.min(8, angular));
      const x0 = Math.max(0, Math.floor(cx - rpx)), x1 = Math.min(width - 1, Math.ceil(cx + rpx));
      const y0 = Math.max(0, Math.floor(cy - rpx)), y1 = Math.min(height - 1, Math.ceil(cy + rpx));
      const c2 = center[0] ** 2 + center[1] ** 2 + z ** 2;
      const r2 = radius * radius;
      const light = [-0.35, 0.45, 0.82];
      for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) {
        const rx = (x + 0.5 - width * 0.5) / fpx;
        const ry = -(y + 0.5 - height * 0.5) / fpx;
        const a = rx * rx + ry * ry + 1;
        const b = rx * center[0] + ry * center[1] + z;
        const disc = b * b - a * (c2 - r2);
        if (disc < 0) continue;
        const t = (b - Math.sqrt(disc)) / a;
        if (!(t > 0)) continue;
        const nx = (rx * t - center[0]) / radius;
        const ny = (ry * t - center[1]) / radius;
        const nz = (-t + z) / radius;
        const diffuse = Math.max(0, nx * light[0] + ny * light[1] + nz * light[2]);
        const shade = 0.22 + 0.78 * diffuse;
        putPixel(x, y, t, id, color, shade);
      }
    }

    function drawLine(a, b, color) {
      // Clip in camera space before perspective divide. A corner close to or
      // behind the eye can otherwise project to enormous coordinates and
      // create an unbounded per-pixel loop.
      const near = 1e-6;
      let z0 = a[2], z1 = b[2];
      if (z0 <= near && z1 <= near) return;
      let ax = a[0], ay = a[1], bx = b[0], by = b[1];
      if (z0 <= near) {
        const t = (near - z0) / (z1 - z0);
        ax += (bx - ax) * t; ay += (by - ay) * t; z0 = near;
      }
      if (z1 <= near) {
        const t = (near - z1) / (z0 - z1);
        bx += (ax - bx) * t; by += (ay - by) * t; z1 = near;
      }
      const pa = project([ax, ay, z0], currentFpx), pb = project([bx, by, z1], currentFpx);
      if (!pa || !pb || !pa.every(Number.isFinite) || !pb.every(Number.isFinite)) return;
      const dx = pb[0] - pa[0], dy = pb[1] - pa[1];
      let t0 = 0, t1 = 1;
      const p = [-dx, dx, -dy, dy], q = [pa[0], width - 1 - pa[0], pa[1], height - 1 - pa[1]];
      for (let i = 0; i < 4; i++) {
        if (p[i] === 0) { if (q[i] < 0) return; continue; }
        const t = q[i] / p[i];
        if (p[i] < 0) t0 = Math.max(t0, t); else t1 = Math.min(t1, t);
        if (t0 > t1) return;
      }
      const x0 = pa[0] + dx * t0, y0 = pa[1] + dy * t0;
      const x1 = pa[0] + dx * t1, y1 = pa[1] + dy * t1;
      const zStart = z0 + (z1 - z0) * t0, zEnd = z0 + (z1 - z0) * t1;
      const cx = x1 - x0, cy = y1 - y0;
      const n = Math.max(1, Math.ceil(Math.max(Math.abs(cx), Math.abs(cy))));
      for (let i = 0; i <= n; i++) {
        const t = i / n;
        putPixel(Math.round(x0 + cx * t), Math.round(y0 + cy * t), zStart + (zEnd - zStart) * t, 0, color);
      }
    }
    let currentFpx = 1;

    function render(scene, camera, viewport, selection) {
      const t0 = performance.now();
      ensureSize(viewport.width, viewport.height);
      pixels.set(background);
      depth.fill(Infinity); picks.fill(0);
      const yaw = camera.yaw || 0, pitch = camera.pitch || 0;
      const sy = Math.sin(yaw), cy = Math.cos(yaw), sp = Math.sin(pitch), cp = Math.cos(pitch);
      const basis = {
        right: [cy, 0, -sy],
        up: [sy * sp, cp, cy * sp],
        forward: [-sy * cp, sp, -cy * cp]
      };
      currentFpx = height / (2 * Math.tan((camera.fov_y_rad || 1) * 0.5));
      projected = 0; fragments = 0;
      pickObjects = scene.placed || [];
      for (let i = 0; i < pickObjects.length; i++) {
        const object = pickObjects[i];
        if (object.visible === false) continue;
        const rel = relative(object.position, camera);
        const v = cameraPoint(rel, basis);
        if (!(v[2] > 0)) continue;
        const p = project(v, currentFpx);
        if (!p || p[0] < -width || p[0] > 2 * width || p[1] < -height || p[1] > 2 * height) continue;
        projected++;
        const color = COLORS[object.level] || COLORS.CosmicWeb;
        const rad = Number(object.radius_m) || 0;
        if (rad > 0) drawSphere(v, rad, p[0], p[1], currentFpx, i + 1, color);
        else drawMarker(p[0], p[1], v[2], 1.25, i + 1, color);
      }
      const domain = scene.domain;
      if (domain && viewport.domain_visible !== false && domain.half_extent_m > 0) {
        const c = cameraPoint(relative(domain.position, camera), basis), half = domain.half_extent_m;
        const corners = [];
        for (let i = 0; i < 8; i++) {
          const wx = (i & 1) ? half : -half, wy = (i & 2) ? half : -half, wz = (i & 4) ? half : -half;
          corners.push([c[0] + wx * basis.right[0] + wy * basis.right[1] + wz * basis.right[2],
            c[1] + wx * basis.up[0] + wy * basis.up[1] + wz * basis.up[2],
            c[2] + wx * basis.forward[0] + wy * basis.forward[1] + wz * basis.forward[2]]);
        }
        for (let i = 0; i < 8; i++) for (const bit of [1, 2, 4]) if ((i & bit) === 0) drawLine(corners[i], corners[i | bit], [54, 71, 102]);
      }
      ctx.putImageData(image, 0, 0);
      if (selection) {
        const selected = pickObjects.find(o => o.id.category === selection.category && o.id.id === selection.id);
        if (selected) {
          const v = cameraPoint(relative(selected.position, camera), basis), p = project(v, currentFpx);
          if (p) {
            ctx.beginPath(); ctx.arc(p[0], p[1], 7, 0, Math.PI * 2);
            ctx.strokeStyle = "#fff2a8"; ctx.lineWidth = 1.5; ctx.stroke();
          }
        }
      }
      renderMs = performance.now() - t0;
      return { renderMs, projected, fragments, width, height };
    }

    function pick(x, y) {
      const px = Math.floor(x), py = Math.floor(y);
      if (px < 0 || py < 0 || px >= width || py >= height) return null;
      const id = picks[py * width + px];
      return id > 0 ? pickObjects[id - 1] || null : null;
    }

    function metrics() { return { renderMs, projected, fragments, width, height, backend: "CPU software rasterizer" }; }
    if (gpu) {
      return {
        backend: "WebGL2",
        render(scene, camera, viewport, selection) { return gpu.render(scene, camera, viewport, selection); },
        pick(x, y) { return gpu.pick(x, y); },
        metrics() { return gpu.metrics(); }
      };
    }
    return { backend: "CPU software rasterizer", render, pick, metrics };
  }

  window.CosmosSceneRenderer = { create };
})();
