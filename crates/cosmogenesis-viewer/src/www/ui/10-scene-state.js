// ---------- connection / error state ------------------------------------
let pollFailures = 0;
let connected = false, sceneConnected = false;
function setConnected(ok) {
  connected = ok && sceneConnected;
  $("viewStatus").textContent = connected ? "" : "disconnected — scene may be stale; retrying…";
  $("viewStatus").style.color = connected ? "" : "var(--bad)";
}
function showError(kind, msg) {
  $("errBar").classList.add("visible");
  $("errKind").textContent = kind;
  $("errMsg").textContent = msg;
}
function hideErrorBar() { $("errBar").classList.remove("visible"); }

// ---------- structured scene synchronization + browser renderer --------
const sceneRenderer = window.CosmosSceneRenderer.create(canvas, $("viewGpu"));
let sceneSnapshot = null, latestAppState = null;
let sceneRevision = 0, sceneGeneration = "";
let browserRenderMetrics = { renderMs: 0, projected: 0, fragments: 0, width: 0, height: 0, renders: 0 };
let browserRenderScheduled = false;
function renderBrowserScene() {
  if (!sceneSnapshot || !latestAppState || browserRenderScheduled) return;
  browserRenderScheduled = true;
  requestAnimationFrame(() => {
    browserRenderScheduled = false;
    if (!sceneSnapshot || !latestAppState) return;
    const key = JSON.stringify([sceneGeneration, sceneRevision, latestAppState.camera.position_cell, latestAppState.camera.position_offset_m,
      latestAppState.camera.yaw, latestAppState.camera.pitch, latestAppState.camera.fov_y_rad,
      latestAppState.render.width, latestAppState.render.height, latestAppState.render.domain_visible, latestAppState.selection]);
    if (key === browserRenderMetrics.key) return;
    // Keep the software renderer responsive on high-DPI and large monitors.
    // The canvas remains CSS-scaled to the full viewport; picking uses its
    // actual intrinsic dimensions, so this quality cap does not shift clicks.
    const scale = Math.min(1, 1280 / latestAppState.render.width, 720 / latestAppState.render.height);
    const viewport = { ...latestAppState.render,
      width: Math.max(64, Math.round(latestAppState.render.width * scale)),
      height: Math.max(64, Math.round(latestAppState.render.height * scale)) };
    const renderStart = performance.now();
    const rendered = sceneRenderer.render(sceneSnapshot, latestAppState.camera, viewport, latestAppState.selection);
    browserRenderMetrics = { ...rendered, renderMs: performance.now() - renderStart,
      renders: browserRenderMetrics.renders + 1, key };
    window.__cosmosRenderMetrics = browserRenderMetrics;
    window.__cosmosCamera = latestAppState.camera;
    window.__cosmosSceneRevision = sceneRevision;
    window.__cosmosSceneGeneration = sceneGeneration;
  });
}
let sceneFailures = 0, forceSceneSnapshot = true;
function sceneKey(obj) { return obj?.id ? String(obj.id.category) + ":" + String(obj.id.id) : null; }
function applySceneUpdate(update) {
  if (!sceneSnapshot || update.from_revision !== sceneRevision || update.revision !== sceneRevision + 1 || !Array.isArray(update.ops)) return false;
  const next = { ...sceneSnapshot, simulation_step:update.simulation_step, scale_factor:update.scale_factor,
    redshift:update.redshift, simulation_time_s:update.simulation_time_s, simulation_name:update.simulation_name,
    snapshot_payload_sha256:update.snapshot_payload_sha256, config_sha256:update.config_sha256,
    model_identity:update.model_identity, domain:update.domain,
    placed:[...sceneSnapshot.placed], unplaced:[...sceneSnapshot.unplaced] };
  for (const op of update.ops) {
    if (op.op === "create" || op.op === "update") {
      const key = sceneKey(op.object);
      if (!key || !["placed", "unplaced"].includes(op.kind)) return false;
      next.placed = next.placed.filter(x => sceneKey(x) !== key);
      next.unplaced = next.unplaced.filter(x => sceneKey(x) !== key);
      next[op.kind].push(op.object);
    } else if (["transform", "visibility", "relationship"].includes(op.op)) {
      const key = sceneKey({id:op.id});
      if (!key || !["placed", "unplaced"].includes(op.kind)) return false;
      const target = next[op.kind].findIndex(x => sceneKey(x) === key);
      if (target < 0) return false;
      const patch = op.op === "transform" ? {position:op.position}
        : op.op === "visibility" ? {visible:op.visible}
        : {parents:op.parents, events:op.events};
      if (Object.values(patch).some(v => v === undefined)) return false;
      next[op.kind][target] = {...next[op.kind][target], ...patch};
    } else if (op.op === "delete") {
      const key = sceneKey({ id:op.id });
      if (!key) return false;
      next.placed = next.placed.filter(x => sceneKey(x) !== key);
      next.unplaced = next.unplaced.filter(x => sceneKey(x) !== key);
    } else return false;
  }
  next.revision = update.revision;
  sceneSnapshot = next;
  sceneRevision = update.revision;
  return true;
}
async function pollScene() {
  try {
    const cursor = forceSceneSnapshot ? "" : "?after=" + sceneRevision + "&generation=" + encodeURIComponent(sceneGeneration);
    const res = await fetch("/api/scene" + cursor, { cache:"no-store" });
    if (res.status === 304) {
      sceneFailures = 0;
      sceneConnected = true;
      setConnected(pollFailures < 2);
    } else if (res.ok) {
      const payload = await res.json();
      const generation = res.headers.get("X-Scene-Generation") || "";
      if (payload.kind === "snapshot" && payload.scene && Number.isSafeInteger(payload.revision)) {
        const generationChanged = sceneGeneration && generation !== sceneGeneration;
        if (generationChanged || payload.revision >= sceneRevision || sceneSnapshot === null) {
          sceneSnapshot = payload.scene;
          sceneRevision = payload.revision;
          sceneGeneration = generation;
          forceSceneSnapshot = false;
          renderBrowserScene();
        }
      } else if (payload.kind === "updates" && Array.isArray(payload.updates)) {
        if (generation !== sceneGeneration || payload.revision < sceneRevision) {
          forceSceneSnapshot = true;
        } else {
          const priorScene = sceneSnapshot, priorRevision = sceneRevision;
          let valid = true;
          for (const update of payload.updates) if (!applySceneUpdate(update)) { valid = false; break; }
          if (!valid || sceneRevision !== payload.revision) {
            sceneSnapshot = priorScene; sceneRevision = priorRevision; forceSceneSnapshot = true;
          } else if (payload.updates.length) renderBrowserScene();
        }
      } else forceSceneSnapshot = true;
      if (forceSceneSnapshot) sceneFailures++;
      else { sceneFailures = 0; sceneConnected = true; setConnected(pollFailures < 2); }
    } else throw new Error("scene HTTP " + res.status);
  } catch (e) { sceneFailures++; }
  if (sceneFailures >= 2) {
    forceSceneSnapshot = true;
    sceneConnected = false;
    setConnected(false);
  }
  setTimeout(pollScene, sceneFailures ? 1000 : 250);
}
pollScene();

// ---------- state polling (backend is the single source of truth) -------
async function refreshAppState() {
  const response = await fetch("/api/state", {cache:"no-store"});
  if (!response.ok) throw new Error("state HTTP " + response.status);
  const state = await response.json();
  latestAppState = state;
  applyState(state);
  renderBrowserScene();
  return state;
}
async function pollState() {
  try {
    // Self-heal the framebuffer size if the viewport wrap drifted (§11).
    {
      const wrap = $("viewportWrap");
      const dpr = Math.min(window.devicePixelRatio || 1, DPR_CAP);
      const w = Math.max(64, Math.min(2048, Math.round(wrap.clientWidth * dpr)));
      const h = Math.max(64, Math.min(2048, Math.round(wrap.clientHeight * dpr)));
      if (window._lastRW !== w || window._lastRH !== h) {
        window._lastRW = w; window._lastRH = h;
        post("/api/render/size", { w, h }).catch(() => {});
      }
    }
    const res = await fetch("/api/state", { cache: "no-store" });
    if (!res.ok) throw new Error("state HTTP " + res.status);
    const s = await res.json();
    pollFailures = 0;
    setConnected(true);
    // The App tick loop owns camera state and integrates held keys/approach.
    // Consume the authoritative camera on every poll so continuous backend
    // controls and clamped speed changes reach the browser renderer.
    latestAppState = s;
    applyState(s);
    renderBrowserScene();
  } catch (e) {
    pollFailures += 1;
    if (pollFailures >= 2) {
      setConnected(false);
      showError("disconnected", "Cannot reach the simulation server (" + esc(e.message) +
        "). The last valid scene is still displayed.");
    }
  }
  // Match the backend's 60 Hz camera tick; slower polling makes WASD step.
  setTimeout(pollState, 16);
}


let draggingSlider = false;
function applyState(s) {
  const sim = s.sim, r = s.render, cam = s.camera;
  // --- play button (Stage D §4: text + styling follow backend state) ----
  const advancing = ["EVOLVING", "RUNNING TO REDSHIFT", "PROCESSING QUEUED STEPS"].includes(sim.advancement_status);
  const queuedSteps = Number(sim.queued_steps) || 0;
  $("btnSteps").disabled = queuedSteps > 0;
  $("btnSteps").textContent = queuedSteps > 0 ? `${queuedSteps} left` : "Go";
  $("btnSteps").title = queuedSteps > 0 ? "Queued steps are running; use Pause to cancel the remaining steps." : "Advance N simulation steps";
  $("btnDomain").classList.toggle("active", !!r.domain_visible);
  const playButton = $("btnPlay");
  const playMode = advancing ? "pause" : "play";
  // applyState runs on every poll; only replace the SVG/text when the mode
  // actually changes, otherwise the icon is torn down and repainted at 60 Hz.
  if (playButton.dataset.mode !== playMode) {
    playButton.innerHTML = advancing
      ? '<svg class="icon" aria-hidden="true" focusable="false"><use href="/icons.svg#pause" xlink:href="/icons.svg#pause"/></svg>Pause'
      : '<svg class="icon" aria-hidden="true" focusable="false"><use href="/icons.svg#play-dynamic" xlink:href="/icons.svg#play-dynamic"/></svg>Play';
    playButton.dataset.mode = playMode;
    playButton.setAttribute("aria-label",advancing?"Pause simulation":"Play simulation");
    playButton.title=advancing?"Pause the simulation (Space)":"Play the simulation (Space)";
    playButton.classList.toggle("active", advancing);
  }
  // --- universe label: the active simulation name (single source: backend
  //     /api/state sim.name; never fabricated, never "loading"). ----------
  $("universe").textContent = sim.name || "";
  // --- error banner (Stage D §3) --------------------------------------
  if (s.error) {
    showError("sim error at step " + s.error.at_step + " (" + s.error.kind + ")", s.error.message);
    $("btnClearErr").style.display = "";
    $("btnRestore").style.display = "";
  } else {
    $("btnClearErr").style.display = "none";
    $("btnRestore").style.display = "none";
    if (connected) hideErrorBar();
  }
  // --- camera speed slider (absolute; Stage D §6) ----------------------
  const lo = cam.speed_min_m || 1e3, hi = cam.speed_max_m || 1e26;
  const frac = Math.log(Math.max(cam.speed_m, lo) / lo) / Math.log(hi / lo);
  if (!draggingSlider) $("speed").value = String(Math.min(1, Math.max(0, frac)));
  $("speedVal").textContent = fmtSpeed(cam.speed_m);
  // --- simulation info -------------------------------------------------
  const kvs = $("simkv");
  kvs.textContent = "";
  kvRow(kvs, "universe", sim.name);
  kvRow(kvs, "mode", sim.mode === "particle_only"
    ? "particle-only (no statistical models)" : "coupled statistical models");
  kvRow(kvs, "step", String(sim.step));
  kvRow(kvs, "scale factor a", sim.scale_factor.toExponential(6));
  kvRow(kvs, "redshift z", sim.redshift.toFixed(4));
  kvRow(kvs, "cosmic time", sim.cosmic_time_s
    ? (sim.cosmic_time_s / 3.15576e16).toFixed(4) + " Gyr" : "—");
  kvRow(kvs, "target z", sim.target_z == null ? "—" : String(sim.target_z));
  kvRow(kvs, "queued steps", String(sim.queued_steps));
  kvRow(kvs, "snapshot", sim.snapshot_payload_sha256.slice(0, 16) + "…");
  kvRow(kvs, "config", sim.config_sha256.slice(0, 16) + "…");
  kvRow(kvs, "models", sim.model_identity.structure + " / " + sim.model_identity.galaxy +
    " / " + sim.model_identity.planetary);
  // --- telemetry -------------------------------------------------------
  const tv = $("telem");
  tv.textContent = "";
  kvRow(tv, "renderer", browserRenderMetrics.backend || sceneRenderer.backend);
  kvRow(tv, "scene revision", String(sceneRevision));
  kvRow(tv, "framebuffer", browserRenderMetrics.width + "×" + browserRenderMetrics.height + " RGBA8");
  const webglActive = browserRenderMetrics.backend === "WebGL2";
  kvRow(tv, webglActive ? "JS submit" : "CPU render", browserRenderMetrics.renderMs.toFixed(2) + " ms");
  if (webglActive && Number.isFinite(browserRenderMetrics.gpuMs))
    kvRow(tv, "GPU elapsed", browserRenderMetrics.gpuMs.toFixed(2) + " ms");
  $("rendererLabel").textContent = "universe environment · " +
    (webglActive ? "WebGL2 rendering" : "CPU software rendering");
  kvRow(tv, "objects projected", String(browserRenderMetrics.projected));
  kvRow(tv, browserRenderMetrics.backend === "WebGL2" ? "GPU point primitives" : "CPU pixels written",
    String(browserRenderMetrics.backend === "WebGL2" ? browserRenderMetrics.projected : browserRenderMetrics.fragments));
  // --- status footer ---------------------------------------------------
  const counts = Object.entries(s.counts || {})
    .map(([k, v]) => esc(k.replace(/_/g, " ")) + ": <b>" + v + "</b>").join(" · ");
  const playCls = s.error ? "bad" : (advancing ? "live" : "paused");
  const playTxt = "● " + (sim.advancement_status || (s.error ? "ERROR" : "PAUSED"));
  $("status").innerHTML = '<span class="' + playCls + '">' + playTxt + "</span>" +
    "<span>step <b>" + sim.step + "</b></span>" +
    "<span>z = <b>" + sim.redshift.toFixed(3) + "</b></span>" +
    "<span>a = <b>" + sim.scale_factor.toFixed(5) + "</b></span>" +
    "<span>" + counts + "</span>" +
    '<span style="margin-left:auto">Structured 3D scene · ' +
    (browserRenderMetrics.backend === "WebGL2" ? "WebGL2 renderer" : "CPU renderer") + '</span>';
  // --- selection: one canonical source (Stage D §8) --------------------
  applySelection(s.selection);
  // --- nav availability ----------------------------------------------
  const nav = s.selection && s.selection.navigable;
  $("btnFocus").disabled = !nav;
  $("btnApproach").disabled = !nav;
}
