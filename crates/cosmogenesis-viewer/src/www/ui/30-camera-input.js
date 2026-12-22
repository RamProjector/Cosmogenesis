// ---------- input dispatch (single path; Stage D §5) -------------------
function post(path, obj) {
  return fetch(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(obj || {}),
  }).then((r) => {
    if (!r.ok && path !== "/api/input") {
      r.json().then((j) => showError("request failed", j.error || (path + " → HTTP " + r.status)))
        .catch(() => showError("request failed", path + " → HTTP " + r.status));
    }
    return r;
  }).catch((e) => { showError("request failed", e.message); throw e; });
}
// Keep the backend as the single camera authority. The previous optimistic
// browser camera and server camera both moved the same view, which produced
// snapping/competing motion. Coalesce raw pointer events once per display
// frame, then render only the authoritative camera from /api/state.
let pendingCameraInputs = [];
let cameraInputFrame = 0;
function queueCameraInput(input) {
  const last = pendingCameraInputs[pendingCameraInputs.length - 1];
  if (last && last.type === input.type) {
    if (input.type === "look") { last.dyaw += input.dyaw; last.dpitch += input.dpitch; }
    else if (input.type === "pan") { last.dx += input.dx; last.dy += input.dy; }
    else if (input.type === "dolly") last.amount += input.amount;
  } else pendingCameraInputs.push({ ...input });
  if (!cameraInputFrame) cameraInputFrame = requestAnimationFrame(() => {
    cameraInputFrame = 0;
    const batch = pendingCameraInputs;
    pendingCameraInputs = [];
    for (const event of batch) post("/api/input", event).catch(() => {});
  });
}
const postInput = (obj) => {
  if (["look", "pan", "dolly"].includes(obj.type)) {
    queueCameraInput(obj);
    return Promise.resolve(null);
  }
  if (["focus_selected", "return_previous"].includes(obj.type)) {
    return post("/api/input", obj).then(() => refreshAppState());
  }
  return post("/api/input", obj);
};

// Serialize simulation-control requests (Stage D §4: no conflicting state).
let simControlChain = Promise.resolve();
function simControl(path) {
  simControlChain = simControlChain.then(() => post(path).then(() => refreshSelection()))
    .catch(() => {});
  return simControlChain;
}

// ---------- camera speed slider (absolute; Stage D §6) ----------------
$("speed").addEventListener("pointerdown", () => { draggingSlider = true; });
$("speed").addEventListener("pointerup", () => { draggingSlider = false; });
function sendSliderSpeed() {
  const lo = window._speedLo || 1e3, hi = window._speedHi || 1e26;
  const frac = parseFloat($("speed").value);
  const v = lo * Math.pow(hi / lo, frac);
  postInput({ type: "set_speed", speed_m: v });
}
$("speed").addEventListener("input", sendSliderSpeed);
$("speed").addEventListener("change", () => { draggingSlider = false; sendSliderSpeed(); });

// Keep the slider synchronized with backend bounds (§6).
async function syncSpeedBounds() {
  try {
    const s = await (await fetch("/api/state", { cache: "no-store" })).json();
    window._speedLo = s.camera.speed_min_m;
    window._speedHi = s.camera.speed_max_m;
    const frac = Math.log(Math.max(s.camera.speed_m, window._speedLo) / window._speedLo) /
      Math.log(window._speedHi / window._speedLo);
    if (!draggingSlider) $("speed").value = String(Math.min(1, Math.max(0, frac)));
    $("speedVal").textContent = fmtSpeed(s.camera.speed_m);
  } catch (e) {}
  setTimeout(syncSpeedBounds, 1000);
}

// ---------- viewport interaction (mouse + touch) ----------------------
let pointers = new Map();
let looking = false, panning = false, moved = 0, lastX = 0, lastY = 0;
let pinchDist = 0;
function sendPan(dx, dy) {
  // Pointer deltas are CSS pixels; the backend pan controller is parameterized
  // by framebuffer pixels, so scale the deltas consistently on HiDPI displays.
  const dpr = window.devicePixelRatio || 1;
  postInput({ type: "pan", dx: dx * dpr, dy: dy * dpr });
}
function mouseHint(text) { $("mouseHint").textContent = text; }
document.addEventListener("pointerlockchange", () => {
  const locked = document.pointerLockElement === canvas;
  document.body.classList.toggle("pointer-locked", locked);
  mouseHint(locked ? "Looking around · Esc releases pointer" : "Click the view to look around · Esc releases pointer · drag fallback");
});
document.addEventListener("pointerlockerror", () => {
mouseHint("Pointer lock unavailable · drag to look");
});

canvas.addEventListener("pointerdown", (e) => {
  // Pointer capture is incompatible with Pointer Lock in some browsers.
  if (!document.pointerLockElement) canvas.setPointerCapture(e.pointerId);
  if (e.pointerType === "mouse" && e.button === 0 && !document.pointerLockElement && canvas.requestPointerLock) {
    try {
      const lockRequest = canvas.requestPointerLock();
      if (lockRequest && typeof lockRequest.catch === "function") {
        lockRequest.catch(() => mouseHint("Pointer lock unavailable · drag to look"));
      }
    } catch (_) { mouseHint("Pointer lock unavailable · drag to look"); }
  }
  pointers.set(e.pointerId, { x: e.clientX, y: e.clientY, type: e.pointerType });
  if (pointers.size === 1) {
    looking = true;
    panning = (e.button === 2 || e.shiftKey);
    moved = 0; lastX = e.clientX; lastY = e.clientY;
  } else if (pointers.size === 2) {
    looking = false;
    const [a, b] = [...pointers.values()];
    pinchDist = Math.hypot(a.x - b.x, a.y - b.y);
    lastX = (a.x + b.x) / 2; lastY = (a.y + b.y) / 2;
    panning = true;
  }
});
canvas.addEventListener("pointermove", (e) => {
  if (document.pointerLockElement === canvas) {
    const dx = e.movementX || 0, dy = e.movementY || 0;
    moved += Math.abs(dx) + Math.abs(dy);
    if (dx || dy) {
      if (panning || (e.buttons & 2) !== 0) sendPan(dx, dy);
      else postInput({ type: "look", dyaw: -dx * 0.0032, dpitch: -dy * 0.0032 });
    }
    return;
  }
  const p = pointers.get(e.pointerId);
  if (!p) return;
  p.x = e.clientX; p.y = e.clientY;
  if (pointers.size === 2) {
    const [a, b] = [...pointers.values()];
    const d = Math.hypot(a.x - b.x, a.y - b.y);
    if (pinchDist > 0) postInput({ type: "dolly", amount: (d - pinchDist) * 0.01 });
    pinchDist = d;
    const mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
    sendPan(mx - lastX, my - lastY);
    lastX = mx; lastY = my;
    return;
  }
  if (!looking) return;
  const dx = e.clientX - lastX, dy = e.clientY - lastY;
  lastX = e.clientX; lastY = e.clientY;
  moved += Math.abs(dx) + Math.abs(dy);
  if (panning) sendPan(dx, dy);
  else postInput({ type: "look", dyaw: -dx * 0.0032, dpitch: -dy * 0.0032 });
});
function endPointer(e) {
  if (pointers.size === 1 && looking && moved < 5 && e.type !== "pointercancel" &&
      (e.pointerType !== "mouse" || e.button === 0)) {
    const rect = canvas.getBoundingClientRect();
    // floor: canvas pixel convention (a click at pixel center maps back to
    // that exact pixel — round() shifts every pick by +1 px).
    // The visible WebGL overlay and the event-receiving canvas share CSS
    // bounds but can have different intrinsic sizes (DPR/quality caps). Pick
    // coordinates belong to the active renderer's framebuffer, not #view's
    // stale 640x360 fallback backing store.
    const metrics = sceneRenderer.metrics();
    const pickWidth = Math.max(1, Number(metrics.width) || canvas.width);
    const pickHeight = Math.max(1, Number(metrics.height) || canvas.height);
    const x = document.pointerLockElement === canvas ? Math.floor(pickWidth * 0.5)
      : Math.floor((e.clientX - rect.left) * pickWidth / rect.width);
    const y = document.pointerLockElement === canvas ? Math.floor(pickHeight * 0.5)
      : Math.floor((e.clientY - rect.top) * pickHeight / rect.height);
    const hit = sceneRenderer.pick(x, y);
    const request = hit
      ? postInput({ type: "select_record", category: hit.id.category, id: hit.id.id })
      : postInput({ type: "clear_selection" });
    request.then(refreshSelection);
  }
  pointers.delete(e.pointerId);
  if (pointers.size === 0) { looking = false; panning = false; pinchDist = 0; }
}
canvas.addEventListener("pointerup", endPointer);
canvas.addEventListener("pointercancel", endPointer);
canvas.addEventListener("contextmenu", (e) => e.preventDefault());
canvas.addEventListener("wheel", (e) => {
  e.preventDefault();
  const unit = e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? canvas.clientHeight : 1;
  const amount = Math.max(-0.4, Math.min(0.4, -e.deltaY * unit * 0.0015));
  if (amount) postInput({ type: "dolly", amount });
}, { passive: false });

// ---------- keyboard (Stage D §5: all shortcuts work) -----------------
const held = new Set();
function typingInField(e) {
  const t = e.target;
  return t && (t.tagName === "INPUT" || t.tagName === "TEXTAREA" || t.isContentEditable);
}
window.addEventListener("keydown", (e) => {
  if (typingInField(e)) return;
  const code = e.code;
  if (code === "Escape" && document.pointerLockElement === canvas) {
    e.preventDefault();
    document.exitPointerLock();
    return;
  }
  if (code === "Space") {
    e.preventDefault();
    if (e.repeat) return;
    if (e.shiftKey) simControl("/api/sim/step?n=1");
    else simControl("/api/sim/toggle");
    return;
  }
  const k = { KeyW: "w", KeyS: "s", KeyA: "a", KeyD: "d", KeyQ: "q", KeyE: "e",
    ShiftLeft: "shift", ShiftRight: "shift",
    ControlLeft: "control", ControlRight: "control", KeyG: "g" }[code];
  if (k) {
    e.preventDefault();
    if (!held.has(k)) { held.add(k); postInput({ type: "key", key: k, down: true }); }
    return;
  }
  if (e.repeat) return;
  if (code === "KeyR") postInput({ type: "reset_camera" });
  if (code === "KeyF") postInput({ type: "focus_selected" });
  if (code === "KeyB") postInput({ type: "return_previous" });
  if (code === "KeyT") postInput({ type: "toggle_domain" });
  if (["KeyW", "KeyS", "KeyA", "KeyD", "KeyQ", "KeyE", "ShiftLeft", "ShiftRight", "ControlLeft", "ControlRight", "KeyG"].includes(code)) renderBrowserScene();
});
window.addEventListener("keyup", (e) => {
  const k = { KeyW: "w", KeyS: "s", KeyA: "a", KeyD: "d", KeyQ: "q", KeyE: "e",
    ShiftLeft: "shift", ShiftRight: "shift",
    ControlLeft: "control", ControlRight: "control", KeyG: "g" }[e.code];
  if (k && held.has(k)) { held.delete(k); postInput({ type: "key", key: k, down: false }); }
});
window.addEventListener("blur", () => {
  for (const k of held) postInput({ type: "key", key: k, down: false });
  held.clear();
});

// ---------- approach hold (Stage D §9: same path for button and G) ----
const btnApproach = $("btnApproach");
function approachHeld(heldFlag) {
  if (btnApproach.disabled) return;
  postInput({ type: "approach_held", held: heldFlag });
}
btnApproach.addEventListener("pointerdown", (e) => {
  e.preventDefault();
  btnApproach.setPointerCapture(e.pointerId);
  approachHeld(true);
});
for (const ev of ["pointerup", "pointercancel", "lostpointercapture"]) {
  btnApproach.addEventListener(ev, () => approachHeld(false));
}
btnApproach.addEventListener("pointerleave", () => approachHeld(false));
