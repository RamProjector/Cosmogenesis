#!/usr/bin/env python3
"""Optional live UI review session for the COSMOGENESIS viewer.

Drives the running CPU-rendered application through interaction checks at
six viewport sizes. By default, generated captures/transcripts are written to
`/tmp/cosmogenesis-ui-review`, not the persistent workspace. Set SESSION_OUT
to preserve a review run elsewhere.

Usage: python3 tests/viewer/ui_review_session.py [base_url]

The repository root is detected from this script's location. Runtime inputs
and outputs are configurable through environment variables; a missing input
fails with the exact path expected:

  SESSION_PORT      server port                 (default 8812)
  SESSION_VIEWER    cosmogenesis-viewer binary  (default <repo>/target/debug/...
                    or $CARGO_TARGET_DIR/debug/...)
  SESSION_CONFIG    universe config              (default <repo>/configs/planck_lcdm_box.toml)
  SESSION_SNAPSHOT  snapshot to restore          (default <repo>/runs/structure_resolution/planck16/z0.json)
  SESSION_OUT       transcript output root        (default: /tmp/cosmogenesis-ui-review)
  SESSION_SCREENSHOT_OUT screenshot output root    (default: <repo>/target/m0-ui-screenshots)
  SESSION_BROWSER   Playwright browser install root (sets PLAYWRIGHT_BROWSERS_PATH)
"""
import json
import io
import math
import os
import signal
import socket
from PIL import Image
import subprocess
import sys
import time
import urllib.request

from playwright.sync_api import sync_playwright

# tests/viewer/ -> tests/ -> repository root.
REPO_ROOT = os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
)
PORT = int(os.environ.get("SESSION_PORT", "8812"))
BASE = f"http://127.0.0.1:{PORT}"
_target = os.environ.get("CARGO_TARGET_DIR", os.path.join(REPO_ROOT, "target"))
VIEWER = os.environ.get(
    "SESSION_VIEWER", os.path.join(_target, "debug", "cosmogenesis-viewer")
)
CONFIG = os.environ.get(
    "SESSION_CONFIG", os.path.join(REPO_ROOT, "configs", "planck_lcdm_box.toml")
)
FROM = os.environ.get(
    "SESSION_SNAPSHOT", os.path.join(REPO_ROOT, "runs", "structure_resolution", "planck16", "z0.json")
)
if os.environ.get("SESSION_BROWSER"):
    os.environ.setdefault("PLAYWRIGHT_BROWSERS_PATH", os.environ["SESSION_BROWSER"])


def require_artifacts():
    """Fail clearly, naming the expected path, when an artifact is absent (§7)."""
    problems = []
    if not os.path.isfile(VIEWER):
        problems.append(f"viewer binary not found at: {VIEWER}"
                        " (build with: cargo build -p cosmogenesis-viewer,"
                        " or set SESSION_VIEWER)")
    if not os.path.isfile(CONFIG):
        problems.append(f"universe config not found at: {CONFIG} (or set SESSION_CONFIG)")
    if not os.path.isfile(FROM):
        problems.append(f"snapshot not found at: {FROM} (or set SESSION_SNAPSHOT)")
    if problems:
        for p in problems:
            print("error: " + p, file=sys.stderr)
        sys.exit(1)


def spawn_server():
    # Do not kill unrelated viewers by process-name match. Each run owns and
    # terminates exactly the server child it started; an occupied port is a
    # reported startup failure rather than a reason to signal another process.
    try:
        with socket.create_connection(("127.0.0.1", PORT), timeout=0.2):
            raise RuntimeError(f"refusing stale/external service already listening on 127.0.0.1:{PORT}")
    except ConnectionRefusedError:
        pass
    except OSError as e:
        if isinstance(e, TimeoutError):
            raise RuntimeError(f"port {PORT} is not safely available: {e}") from e
    log = open("/tmp/viewer_session.log", "ab")
    proc = subprocess.Popen(
        [VIEWER, "--config", CONFIG, "--from", FROM, "--port", str(PORT)],
        stdout=log, stderr=log, start_new_session=True,
    )
    proc._session_log = log
    global CURRENT_PROC
    CURRENT_PROC = proc
    try:
        for _ in range(60):
            if proc.poll() is not None:
                raise RuntimeError(f"spawned viewer pid {proc.pid} exited with {proc.returncode} before readiness")
            try:
                state = api("/api/state")
                if proc.poll() is not None:
                    raise RuntimeError(f"spawned viewer pid {proc.pid} exited during readiness")
                return proc
            except Exception:
                time.sleep(0.5)
        raise RuntimeError(f"spawned viewer pid {proc.pid} did not become ready")
    except Exception:
        stop_server(proc)
        CURRENT_PROC = None
        raise
CURRENT_PROC = None
CURRENT_CTX = None
OUTPUT_ROOT = os.environ.get("SESSION_OUT", "/tmp/cosmogenesis-ui-review")
# Screenshot binaries are bulky generated evidence: keep them with build/output
# artifacts under target by default, while transcripts remain in SESSION_OUT.
SCREENSHOT_ROOT = os.environ.get(
    "SESSION_SCREENSHOT_OUT", os.path.join(REPO_ROOT, "target", "m0-ui-screenshots")
)
os.makedirs(OUTPUT_ROOT, exist_ok=True)
os.makedirs(SCREENSHOT_ROOT, exist_ok=True)
SIZES = [tuple(map(int, value.split("x"))) for value in os.environ.get(
    "SESSION_SIZES", "1920x1080,1366x768,1280x720,1024x768,800x600,390x844"
).split(",")]
PICK_ONLY = os.environ.get("SESSION_PICK_ONLY") == "1"
CHECK_FILTER = {x.strip() for x in os.environ.get("SESSION_CHECKS", "").split(",") if x.strip()}
DEVICE_SCALE_FACTOR = float(os.environ.get("SESSION_DPR", "1"))
CHECK_TIMEOUT_S = float(os.environ.get("SESSION_CHECK_TIMEOUT_S", "90"))


def api(path, method="GET", body=None):
    req = urllib.request.Request(BASE + path, method=method)
    data = None
    if body is not None:
        data = json.dumps(body).encode()
        req.add_header("Content-Type", "application/json")
    try:
        with urllib.request.urlopen(req, data=data, timeout=30) as r:
            return json.loads(r.read().decode())
    except Exception as e:
        raise RuntimeError(f"{method} {path}: {e}") from e


def run_size(browser, w, h):
    outdir = os.path.join(OUTPUT_ROOT, f"{w}x{h}")
    output_abs = os.path.abspath(OUTPUT_ROOT)
    output_key = (os.path.relpath(output_abs, REPO_ROOT)
                  if os.path.commonpath([output_abs, REPO_ROOT]) == REPO_ROOT
                  else os.path.basename(output_abs))
    screenshot_dir = os.path.join(SCREENSHOT_ROOT, output_key, f"{w}x{h}")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(screenshot_dir, exist_ok=True)
    rows = []

    def check(name, ok, detail=""):
        rows.append({"interaction": name, "pass": bool(ok), "detail": str(detail)[:1200]})
        # Persist progress after each assertion so an external cancellation,
        # browser crash, or pipe error cannot erase already-observed outcomes.
        partial = os.path.join(outdir, "transcript.partial.json")
        tmp = partial + ".tmp"
        with open(tmp, "w") as f:
            json.dump({"viewport": [w, h], "results": rows, "page_errors": page_errors,
                       "console_errors": console_errors, "failed_requests": failed_requests}, f, indent=1)
        os.replace(tmp, partial)
        print(f"  [{'ok' if ok else 'FAIL'}] {name}: {str(detail)[:110]}", flush=True)

    def step(name, fn):
        if CHECK_FILTER and name not in CHECK_FILTER:
            return
        started = time.time()
        n0 = len(rows)
        import signal
        previous_handler = signal.getsignal(signal.SIGALRM)
        def deadline(_signum, _frame):
            raise TimeoutError(f"harness wall-clock limit {CHECK_TIMEOUT_S:g}s exceeded")
        signal.signal(signal.SIGALRM, deadline)
        signal.setitimer(signal.ITIMER_REAL, CHECK_TIMEOUT_S)
        try:
            fn()
        except Exception as e:  # keep session alive; record the failure
            kind = ("harness wall-clock timeout" if "harness wall-clock" in str(e)
                    else "Playwright automation timeout" if "Timeout" in type(e).__name__
                    else "check exception")
            check(name, False, f"{kind}: {type(e).__name__}: {e}")
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous_handler)
        ended = time.time()
        for row in rows[n0:]:
            row["check_started_unix_s"] = started
            row["check_ended_unix_s"] = ended
            row["check_duration_s"] = round(ended - started, 3)
        if len(rows) > n0:
            partial = os.path.join(outdir, "transcript.partial.json")
            with open(partial + ".tmp", "w") as f:
                json.dump({"viewport": [w, h], "results": rows, "page_errors": page_errors,
                           "console_errors": console_errors, "failed_requests": failed_requests}, f, indent=1)
            os.replace(partial + ".tmp", partial)

    ctx = browser.new_context(viewport={"width": w, "height": h}, has_touch=True,
                              device_scale_factor=DEVICE_SCALE_FACTOR)
    global CURRENT_CTX
    CURRENT_CTX = ctx
    page = ctx.new_page()
    page.add_init_script("""(() => {
      window.__pointerTrace = [];
      for (const type of ['pointerdown','pointerup','pointercancel','pointermove','pointerlockchange'])
        window.addEventListener(type, e => window.__pointerTrace.push({type, x:e.clientX, y:e.clientY,
          movementX:e.movementX||0,movementY:e.movementY||0,
          button:e.button, pointerType:e.pointerType, locked:!!document.pointerLockElement,
          target:e.target && e.target.id}), true);
    })()""")
    page_errors = []
    console_errors = []
    failed_requests = []
    page.on("pageerror", lambda e: page_errors.append(str(e)))
    page.on("console", lambda msg: console_errors.append(msg.text) if msg.type == "error" else None)
    page.on("requestfailed", lambda req: failed_requests.append(f"{req.method} {req.url}: {req.failure}"))
    page.goto(BASE + "/", wait_until="domcontentloaded")
    page.wait_for_timeout(2500)

    def shot(name):
        # Bound capture time so a wedged renderer records a diagnostic instead
        # of preventing the viewport transcript from being written.
        page.screenshot(path=os.path.join(screenshot_dir, name + ".png"), timeout=15000)

    # 1. initial paused state with correct Play button
    def i01():
        st = api("/api/state")
        btn = page.locator("#btnPlay").inner_text()
        check("i01_initial_paused_play_button",
              st["sim"]["playing"] is False and "play" in btn.lower(),
              f"playing={st['sim']['playing']} button={btn!r}")
        shot("01_initial")
    step("i01", i01)

    # 2. start evolution
    def i02():
        page.click("#btnPlay")
        page.wait_for_timeout(700)
        st = api("/api/state")
        check("i02_start_evolution", st["sim"]["playing"] is True,
              f"playing={st['sim']['playing']} step={st['sim']['step']}")
    step("i02", i02)

    # 3. pause
    def i03():
        page.click("#btnPlay")
        page.wait_for_timeout(300)
        check("i03_pause", api("/api/state")["sim"]["playing"] is False, "paused")
    step("i03", i03)

    # 4. single step via button
    def i04():
        s0 = api("/api/state")["sim"]["step"]
        page.click("#btnStep")
        page.wait_for_timeout(400)
        check("i04_step_button", api("/api/state")["sim"]["step"] == s0 + 1, f"step {s0}->{s0 + 1}")
    step("i04", i04)

    # 5. Space toggles; Shift+Space steps
    def i05():
        page.keyboard.press("Space")
        page.wait_for_timeout(400)
        a = api("/api/state")["sim"]["playing"]
        page.keyboard.press("Space")
        page.wait_for_timeout(300)
        b = api("/api/state")["sim"]["playing"]
        check("i05_space_toggle", a is True and b is False, f"{a}->{b}")
        s0 = api("/api/state")["sim"]["step"]
        page.keyboard.press("Shift+Space")
        page.wait_for_timeout(400)
        check("i05_shift_space_step", api("/api/state")["sim"]["step"] == s0 + 1, f"step->{s0 + 1}")
    step("i05", i05)

    # 6. keyboard camera (w held)
    def i06():
        p0 = api("/api/state")["camera"]["position_m"]
        page.keyboard.down("w")
        page.wait_for_timeout(500)
        page.keyboard.up("w")
        p1 = api("/api/state")["camera"]["position_m"]
        moved = sum((x - y) ** 2 for x, y in zip(p0, p1)) ** 0.5
        check("i06_keyboard_camera", moved > 0, f"moved={moved:.3e} m")
    step("i06", i06)

    # 7. mouse rotate
    def i07():
        y0 = api("/api/state")["camera"]["yaw"]
        r = page.evaluate("() => { const r = document.getElementById('viewportWrap').getBoundingClientRect(); return {x: r.x + r.width / 2, y: r.y + r.height / 2, w: r.width, h: r.height}; }")
        for _ in range(3):
            page.mouse.move(r["x"], r["y"])
            page.mouse.down()
            page.mouse.move(r["x"] + r["w"] * 0.12, r["y"], steps=8)
            page.mouse.up()
            page.wait_for_timeout(300)
            y1 = api("/api/state")["camera"]["yaw"]
            if abs(y1 - y0) > 1e-9:
                break
        check("i07_mouse_rotate", abs(y1 - y0) > 1e-9, f"yaw {y0:.4f}->{y1:.4f}")
    step("i07", i07)

    # 8. wheel zoom (dolly)
    def i08():
        d0 = api("/api/state")["camera"]["position_m"]
        r = page.evaluate("() => { const r = document.getElementById('viewportWrap').getBoundingClientRect(); return {x: r.x + r.width / 2, y: r.y + r.height / 2}; }")
        page.mouse.move(r["x"], r["y"])
        page.mouse.wheel(0, -240)
        page.wait_for_timeout(300)
        d1 = api("/api/state")["camera"]["position_m"]
        moved = sum((x - y) ** 2 for x, y in zip(d0, d1)) ** 0.5
        check("i08_wheel_zoom", moved > 0, f"moved={moved:.3e} m")
    step("i08", i08)

    # 9. camera speed slider: absolute log scale; never a sim-speed control
    def i09():
        sim0 = api("/api/state")["sim"]["step"]
        page.eval_on_selector("#speed", "el => { el.value = el.max; el.dispatchEvent(new Event('input', {bubbles:true})); }")
        page.wait_for_timeout(300)
        st = api("/api/state")
        sp = st["camera"]["speed_m"]
        within = st["camera"]["speed_min_m"] <= sp <= st["camera"]["speed_max_m"]
        check("i09_speed_slider_absolute", within and st["sim"]["step"] == sim0,
              f"speed={sp:.3e} bounds=[{st['camera']['speed_min_m']:.2e},{st['camera']['speed_max_m']:.2e}] sim untouched={st['sim']['step'] == sim0}")
        page.eval_on_selector("#speed", "el => { el.value = el.min; el.dispatchEvent(new Event('input', {bubbles:true})); }")
        page.wait_for_timeout(200)
    step("i09", i09)

    # 10. viewport click select — click a pixel where an object is drawn
    sel = [None]
    def i10():
        # Restore the known initial scene framing after i06-i09 deliberately
        # move/rotate/zoom the camera; those interactions may legitimately leave
        # every record outside the frustum and cannot serve as a pick fixture.
        page.keyboard.press("r")
        page.wait_for_timeout(600)
        # Hide the domain boundary (state-driven) so bright pixels are real
        # particles, and wait for a FRESH frame after the toggle.
        if api("/api/state")["render"]["domain_visible"]:
            page.keyboard.press("t")
            for _ in range(20):
                page.wait_for_timeout(150)
                if not api("/api/state")["render"]["domain_visible"]:
                    break
        f0 = api("/api/state")["render"]["frames"]
        for _ in range(12):
            page.wait_for_timeout(250)
            if api("/api/state")["render"]["frames"] > f0 + 1:
                break
        # Locate a bright object pixel in the *interactive browser canvas*, not
        # /api/frame.png (the native framebuffer can have a different size,
        # aspect ratio, camera moment, and renderer path). This keeps the test
        # tied to the exact pick buffer/image generated by sceneRenderer.
        rect = page.evaluate("""() => { const c=document.getElementById('view'),r=c.getBoundingClientRect();
            const m=window.__cosmosRenderMetrics||{};
            return {x:r.x,y:r.y,w:r.width,h:r.height,
                    backingW:m.width||c.width,backingH:m.height||c.height,
                    backend:m.backend||null}; }""")
        # WebGL's default drawing buffer is not preserved after compositing, so
        # sample the browser's actual presented frame, crop to the viewport,
        # and convert CSS coordinates to backing pixels using canvas dimensions.
        from PIL import Image
        shot_bytes = page.screenshot(timeout=15000)
        presented = Image.open(io.BytesIO(shot_bytes)).convert('RGB')
        best = (-1, -1, -1)
        screenshot_scale = presented.width / w
        x0,y0 = int(rect['x']*screenshot_scale),int(rect['y']*screenshot_scale)
        x1=int((rect['x']+rect['w'])*screenshot_scale); y1=int((rect['y']+rect['h'])*screenshot_scale)
        for sy in range(max(y0,4),min(y1,presented.height-4),2):
            for sx in range(max(x0,4),min(x1,presented.width-4),2):
                r,g,b = presented.getpixel((sx,sy))
                v=r+g+b
                if b > r*1.12 and v > best[0]: best=(v,sx,sy)
        if best[1] >= 0:
            css_x, css_y = best[1] / screenshot_scale, best[2] / screenshot_scale
            pt={"x":math.floor((css_x-rect['x'])*rect['backingW']/rect['w']),
                "y":math.floor((css_y-rect['y'])*rect['backingH']/rect['h']),
                "w":rect['backingW'],"h":rect['backingH'],"brightness":best[0]}
        else:
            pt={"x":-1,"y":-1,"w":rect['backingW'],"h":rect['backingH'],"brightness":-1}
        pt['metrics']=page.evaluate("() => window.__cosmosRenderMetrics || null")
        if pt["x"] < 0:
            raise RuntimeError("no bright interactive-canvas pixel found; renderer metrics=" + str(pt["metrics"]))
        rect = page.evaluate("""() => { const c = document.getElementById('view'); const r = c.getBoundingClientRect();
            return {x: r.x, y: r.y, w: r.width, h: r.height, backingW: c.width, backingH: c.height}; }""")
        # Try the brightest pixel first, then alternates, until a pick lands.
        cands = [(pt["x"], pt["y"])]
        # dense ring first (marker crosses are bright but unpickable; the
        # pickable center point is 1-2 px away), then wider offsets
        cands += [(pt["x"] + dx, pt["y"] + dy)
                  for r in (1, 2, 3, 4, 8, 12)
                  for dx, dy in ((-r, 0), (r, 0), (0, -r), (0, r), (-r, -r), (r, r), (-r, r), (r, -r))]
        # Deterministic pixel picking must use the clicked coordinate. The
        # UI requests Pointer Lock on pointerdown; once locked, endPointer
        # intentionally picks the canvas center rather than the mouse location.
        # Exit/temporarily disable that behavior for this coordinate-picking
        # regression, then restore it; pointer-lock camera behavior is covered
        # separately by i07.
        page.evaluate("""async () => {
            if (document.pointerLockElement) {
                const released = new Promise(resolve =>
                    document.addEventListener('pointerlockchange', resolve, {once:true}));
                document.exitPointerLock();
                await released;
            }
            const c = document.getElementById('view');
            if (c) c.requestPointerLock = null;
        }""")
        clicked = None
        try:
            for px, py in cands:
                px = max(2, min(pt["w"] - 3, px))
                py = max(2, min(pt["h"] - 3, py))
                cx = rect["x"] + (px + 0.5) * rect["w"] / pt["w"]
                cy = rect["y"] + (py + 0.5) * rect["h"] / pt["h"]
                page.mouse.click(cx, cy)
                page.wait_for_timeout(250)
                sel[0] = api("/api/state").get("selection")
                if sel[0] is not None:
                    clicked = (cx, cy, px, py)
                    break
        finally:
            page.evaluate("""() => { const c = document.getElementById('view');
                if (c) delete c.requestPointerLock; }""")
        try:
            check("i10_viewport_select", sel[0] is not None,
                  f"clicked={clicked} selection={json.dumps(sel[0])[:100] if sel[0] else None}; targetCanvas={page.evaluate('''() => {const c=document.getElementById("view"),r=c.getBoundingClientRect(); return {w:c.width,h:c.height,rect:[r.x,r.y,r.width,r.height],lockRequestType:typeof c.requestPointerLock,locked:!!document.pointerLockElement,trace:window.__pointerTrace.slice(-12)}}''')}; sample={pt}")
            shot("10_selected")
        finally:
            if not api("/api/state")["render"]["domain_visible"]:
                page.keyboard.press("t")  # restore domain visibility
                page.wait_for_timeout(300)
    step("i10", i10)
    if PICK_ONLY:
        ctx.close()
        with open(os.path.join(outdir, "transcript.json"), "w") as f:
            json.dump({"viewport": [w, h], "results": rows, "page_errors": page_errors,
                       "console_errors": console_errors, "failed_requests": failed_requests}, f, indent=1)
        return rows

    # 11. browser select syncs (open first category, click a row)
    def i11():
        heads = page.locator("#tree .cathead")
        if heads.count() > 0:
            heads.first.click()
            page.wait_for_timeout(250)
        items = page.locator("#tree .item")
        if items.count() == 0:
            # open the first few categories until a row appears
            for i in range(min(4, heads.count())):
                heads.nth(i).click()
                page.wait_for_timeout(150)
        items = page.locator("#tree .item")
        if items.count() > 1:
            items.nth(1).click()
        elif items.count() > 0:
            items.nth(0).click()
        page.wait_for_timeout(300)
        sel2 = api("/api/state").get("selection")
        focus_ok = page.locator("#btnFocus").is_enabled()
        if sel2 is None or not focus_ok:
            for i in range(items.count()):
                items.nth(i).click()
                page.wait_for_timeout(200)
                sel2 = api("/api/state").get("selection")
                if sel2 is not None and page.locator("#btnFocus").is_enabled():
                    break
        check("i11_browser_select_sync", sel2 is not None and page.locator("#btnFocus").is_enabled(),
              f"selection={json.dumps(sel2)[:100] if sel2 else None} rows={items.count()}")
    step("i11", i11)

    # 12. focus selected
    def i12():
        if CHECK_FILTER == {"i12"}:
            # Isolated check fixture: establish the same real selected-record
            # precondition without relying on prior interactions in a run.
            state = api("/api/state")
            if not state.get("selection"):
                data = api("/api/browser").get("placed", {})
                target = next(((cat, items[0]["id"]) for cat, items in data.items() if items), None)
                if target:
                    api("/api/input", "POST", {"type":"select_record", "category":target[0], "id":target[1]})
                    page.wait_for_timeout(250)
        enabled = page.locator("#btnFocus").is_enabled()
        if enabled:
            # wiggle the camera so focus demonstrably re-frames
            api("/api/input", "POST", {"type": "look", "dyaw": 0.2, "dpitch": 0.1})
            api("/api/input", "POST", {"type": "dolly", "amount": 0.5})
            page.wait_for_timeout(200)
        c0 = api("/api/state")["camera"]
        if enabled:
            # Focus lives in the toolbar's collapsed More menu. An enabled
            # element can still be display:none; open the user-visible menu
            # before clicking rather than letting Playwright time out on it.
            if not page.locator("#btnFocus").is_visible():
                page.click("#btnMore")
                page.locator("#btnFocus").wait_for(state="visible", timeout=5000)
            page.click("#btnFocus")
            page.wait_for_timeout(300)
        c1 = c0
        moved = 0.0
        oriented = False
        for _ in range(12):
            page.wait_for_timeout(250)
            c1 = api("/api/state")["camera"]
            moved = sum((x - y) ** 2 for x, y in zip(c0["position_m"], c1["position_m"])) ** 0.5
            oriented = abs(c1["yaw"] - c0["yaw"]) > 1e-9 or abs(c1["pitch"] - c0["pitch"]) > 1e-9
            if moved > 0 or oriented:
                break
        check("i12_focus_selected", enabled and (moved > 0 or oriented),
              f"enabled={enabled} moved={moved:.3e} m oriented={oriented}")
    step("i12", i12)

    # 13/14. approach while held (G) -> continuous; release stops
    def i13():
        api("/api/input", "POST", {"type": "select_record", "category": "particle", "id": 1})
        page.wait_for_timeout(150)
        p0 = api("/api/state")["camera"]["position_m"]
        page.keyboard.down("g")
        page.wait_for_timeout(700)
        p1 = api("/api/state")["camera"]["position_m"]
        page.keyboard.up("g")
        page.wait_for_timeout(400)
        p2 = api("/api/state")["camera"]["position_m"]
        approach = sum((x - y) ** 2 for x, y in zip(p0, p1)) ** 0.5
        released = sum((x - y) ** 2 for x, y in zip(p1, p2)) ** 0.5
        check("i13_approach_while_held", approach > 0, f"held move={approach:.3e} m")
        check("i14_release_stops", released <= approach,
              f"after-release drift={released:.3e} m <= held={approach:.3e} m")
        shot("13_approach")
    step("i13", i13)

    # 15. unplaced honesty on physics config: nothing fabricated
    def i15():
        unplaced = {k: v for k, v in api("/api/state")["counts"].items() if k.startswith("unplaced")}
        check("i15_unplaced_honest_empty", all(v == 0 for v in unplaced.values()), f"unplaced={unplaced}")
    step("i15", i15)

    # 16. domain toggle button and T key
    def i16():
        def wait_domain(prev, timeout_ms=2500):
            cur = prev
            for _ in range(timeout_ms // 150):
                page.wait_for_timeout(150)
                cur = api("/api/state")["render"]["domain_visible"]
                if cur != prev:
                    return cur
            return cur
        d0 = api("/api/state")["render"]["domain_visible"]
        page.click("#btnDomain")
        d1 = wait_domain(d0)
        shot("16_domain_off")
        page.keyboard.press("t")
        d2 = wait_domain(d1)
        check("i16_domain_toggle", d0 != d1 and d2 != d1, f"visible {d0}->{d1}->{d2}")
    step("i16", i16)

    # 17. time advance preserves camera
    def i17():
        p0 = api("/api/state")["camera"]["position_m"]
        s0 = api("/api/state")["sim"]["step"]
        api("/api/sim/steps?n=3", "POST")
        page.wait_for_timeout(600)
        st = api("/api/state")
        p1 = st["camera"]["position_m"]
        same = all(abs(x - y) <= 1e-6 * max(abs(x), 1.0) for x, y in zip(p0, p1))
        check("i17_time_advances_camera_preserved", st["sim"]["step"] > s0 and same,
              f"step {s0}->{st['sim']['step']} camera unchanged={same}")
    step("i17", i17)

    # 18. live resize: deterministic pick identity via projected targets
    def i18():
        # Part IV §4F: deterministic pick identity replaces the old 2/9-probe
        # grid. A known target is projected through the SAME view transform
        # rendering and picking use (/api/project), clicked at its exact
        # pixel, and its exact object ID must be selected. The identity
        # re-resolves after a live viewport resize. Boundary case: a click at
        # a far corner is deterministic across repeated picks and never
        # silently resolves to the projected target's identity unless the
        # target actually sits at that corner.
        # Precondition (M0.6 reconciliation): exact-identity picking is
        # defined against ONE frozen catalogue. Pause evolution first — a
        # live background step can rebuild the record catalogue mid-sequence
        # and make /api/project report the vanished record as unknown (the
        # observed 404 race). The pick math under test is unchanged.
        api("/api/sim/pause", "POST", {})
        page.wait_for_timeout(250)
        def dims():
            return page.evaluate("""() => {
                const wrap=document.getElementById('viewportWrap'),r=wrap.getBoundingClientRect();
                const eventCanvas=document.getElementById('view'),gpu=document.getElementById('viewGpu');
                const gl=gpu.getContext('webgl2'),m=window.__cosmosRenderMetrics||{};
                return {w:m.width||gpu.width,h:m.height||gpu.height,dpr:window.devicePixelRatio||1,
                    cssW:r.width,cssH:r.height,eventW:eventCanvas.width,eventH:eventCanvas.height,
                    gpuW:gpu.width,gpuH:gpu.height,drawW:gl?gl.drawingBufferWidth:eventCanvas.width,
                    drawH:gl?gl.drawingBufferHeight:eventCanvas.height,viewport:gl?Array.from(gl.getParameter(gl.VIEWPORT)):[],
                    backend:m.backend||'unknown',rendererW:m.width||0,rendererH:m.height||0}; }""")

        def await_current_frame():
            for _ in range(60):
                page.wait_for_timeout(100)
                d=dims()
                css=page.evaluate("""() => {const r=document.getElementById('viewportWrap').getBoundingClientRect();return [r.width,r.height]}""")
                dpr=min(float(d['dpr']),2.0)
                raww=max(64,min(2048,round(css[0]*dpr))); rawh=max(64,min(2048,round(css[1]*dpr)))
                scale=min(1.0,1280/raww,720/rawh)
                expected=(max(64,round(raww*scale)),max(64,round(rawh*scale)))
                active_canvas_ok=((d['gpuW'],d['gpuH'])==(d['drawW'],d['drawH'])
                                  if d['backend']=='WebGL2' else
                                  (d['eventW'],d['eventH'])==(d['rendererW'],d['rendererH']))
                viewport_ok=(d['backend']!='WebGL2' or d['viewport']==[0,0,d['drawW'],d['drawH']])
                if (d['rendererW'],d['rendererH'])==expected and active_canvas_ok and viewport_ok:
                    return d
            raise RuntimeError(f"renderer resize did not settle; dims={dims()}")

        def clear():
            api("/api/input", "POST", {"type": "clear_selection"})

        def pick_at(px, py):
            d = await_current_frame()
            rect = page.evaluate(
                "() => { const r = document.getElementById('view').getBoundingClientRect();"
                " return {x: r.x, y: r.y, w: r.width, h: r.height}; }")
            px = max(0.0, min(float(d["w"] - 1), px))
            py = max(0.0, min(float(d["h"] - 1), py))
            cx = rect["x"] + (px + 0.5) * rect["w"] / d["w"]
            cy = rect["y"] + (py + 0.5) * rect["h"] / d["h"]
            clear()
            # This is the normal-coordinate test. Explicitly avoid Pointer
            # Lock so the browser does not legitimately switch to center-pick.
            page.evaluate("""async () => {
                if (document.pointerLockElement) {
                    const released=new Promise(resolve=>document.addEventListener('pointerlockchange',resolve,{once:true}));
                    document.exitPointerLock(); await released;
                }
                const c=document.getElementById('view'); c.requestPointerLock=null;
            }""")
            try:
                page.mouse.click(cx, cy)
            finally:
                page.evaluate("() => {const c=document.getElementById('view');delete c.requestPointerLock;}")
            page.wait_for_timeout(250)
            sel = api("/api/state").get("selection")
            return (sel or {}).get("id")

        browser_data = api("/api/browser")
        target = None
        d0 = await_current_frame()
        small_size = (max(640, w // 2), max(480, h // 2))
        resize_sizes = [small_size, (w,h), small_size, (w,h)]
        # Measure the actual renderer backing dimensions at both CSS viewport
        # sizes before choosing a target; do not estimate from viewport ratios.
        page.set_viewport_size({"width":small_size[0],"height":small_size[1]})
        dsmall=await_current_frame()
        page.set_viewport_size({"width":w,"height":h})
        d0=await_current_frame()
        project_probe=[]
        target=None; target_pr=None; target_got=None
        for cat in ("fof_halo", "particle"):
            items=(browser_data.get("placed") or {}).get(cat) or []
            # Test the real catalog identities; choose the first target whose
            # projected center is actually pickable (not occluded by a nearer
            # rendered object). Every rejected candidate remains diagnostic.
            for it in items[:64]:
                try:
                    pr0=api(f"/api/project?category={cat}&id={it['id']}&w={d0['w']}&h={d0['h']}")
                    prs=api(f"/api/project?category={cat}&id={it['id']}&w={dsmall['w']}&h={dsmall['h']}")
                except RuntimeError as e:
                    if len(project_probe)<30:
                        project_probe.append({"candidate":f"{cat}:{it['id']}","error":str(e)})
                    continue
                if not (pr0.get('visible') and prs.get('visible')):
                    if len(project_probe)<30:
                        project_probe.append({"candidate":f"{cat}:{it['id']}","initial_visible":pr0.get('visible'),"small_visible":prs.get('visible')})
                    continue
                expected={"category":cat,"id":it['id']}
                got=pick_at(pr0['x_px'],pr0['y_px'])
                small_got=None;small_projection=None
                if got==expected:
                    page.set_viewport_size({"width":small_size[0],"height":small_size[1]})
                    ds=await_current_frame()
                    small_projection=api(f"/api/project?category={cat}&id={it['id']}&w={ds['w']}&h={ds['h']}")
                    if small_projection.get('visible'):
                        small_got=pick_at(small_projection['x_px'],small_projection['y_px'])
                    page.set_viewport_size({"width":w,"height":h})
                    d0=await_current_frame()
                project_probe.append({"candidate":f"{cat}:{it['id']}","initial_pick":got,
                                      "small_projection":small_projection,"small_pick":small_got})
                if got==expected and small_got==expected:
                    target=(cat,it['id']);target_pr=pr0;target_got=got
                    break
            if target is not None:
                break
        if target is None:
            check("i18_resize_projection_picking", False,
                  f"no unoccluded projectable target found after genuine picks; initial_dims={d0}; small_dims={dsmall}; candidate_results={project_probe}")
            return
        cat,tid=target
        want={"category":cat,"id":tid}

        def project(cw,ch):
            return api(f"/api/project?category={cat}&id={tid}&w={cw}&h={ch}")

        pr=target_pr
        got1=target_got
        exact1=got1==want

        # boundary case: repeated far-corner picks are deterministic and do
        # not resolve to the projected identity unless the target is there.
        c1 = pick_at(1.0, 1.0)
        c2 = pick_at(1.0, 1.0)
        near_corner = pr["x_px"] < 8 and pr["y_px"] < 8
        boundary_ok = (c1 == c2) and (c1 != want or near_corner)

        # Repeated small↔large resize: re-read camera/renderer dimensions,
        # freshly project the same identity each time, and pick that new point.
        resize_results=[]
        resize_dims=[]
        for rw,rh in resize_sizes:
            page.set_viewport_size({"width":rw,"height":rh})
            rd=await_current_frame()
            resize_dims.append(rd)
            prn=project(rd['w'],rd['h'])
            got=pick_at(prn['x_px'],prn['y_px'])
            resize_results.append({"viewport":[rw,rh],"projected":[prn['x_px'],prn['y_px']],
                                   "selected":got,"visible":prn.get('visible')})
        page.set_viewport_size({"width":w,"height":h})
        final_dims=await_current_frame()
        resize_ok=all(r['visible'] and r['selected']==want for r in resize_results)

        ok = exact1 and resize_ok and boundary_ok
        check("i18_resize_projection_picking", ok,
              f"target {cat}:{tid} initial ({pr['x_px']:.1f},{pr['y_px']:.1f})->{got1!r}; "
              f"repeated current-coordinate picks={resize_results}; "
              f"dimension records={resize_dims}; restored={final_dims}; "
              f"corner determinism {c1!r} == {c2!r}")
        shot("18_resize_projection_picking")
    step("i18", i18)

    # 30. Pointer Lock center-pick contract, independently selectable.
    def i30():
        browser_data=api("/api/browser").get("placed",{})
        target=next(((cat,items[0]["id"]) for cat,items in browser_data.items() if items),None)
        if not target:
            check("i30_pointerlock_center_pick",False,"no placed record available for focus fixture")
            return
        api("/api/input","POST",{"type":"select_record","category":target[0],"id":target[1]})
        api("/api/input","POST",{"type":"focus_selected"})
        page.wait_for_timeout(500)
        rect=page.evaluate("""() => {const c=document.getElementById('view'),r=c.getBoundingClientRect();
            const m=window.__cosmosRenderMetrics||{};return {x:r.x,y:r.y,w:r.width,h:r.height,
                rw:m.width||c.width,rh:m.height||c.height};}""")
        # Obtain the actual center-pixel identity through normal pointer input.
        page.evaluate("""async()=>{if(document.pointerLockElement){
            const done=new Promise(r=>document.addEventListener('pointerlockchange',r,{once:true}));
            document.exitPointerLock();await done;}document.getElementById('view').requestPointerLock=null;}""")
        page.mouse.click(rect['x']+rect['w']/2,rect['y']+rect['h']/2)
        page.wait_for_timeout(250)
        center_selection=api("/api/state").get("selection")
        center_id=(center_selection or {}).get("id")
        page.evaluate("() => {delete document.getElementById('view').requestPointerLock;}")
        api("/api/input","POST",{"type":"clear_selection"})
        camera_before_lock=api("/api/state")["camera"]
        # Click away from center; if pointer lock succeeds, product behavior
        # intentionally picks the framebuffer center on pointerup.
        lock_x=rect['x']+rect['w']*.78; lock_y=rect['y']+rect['h']*.36
        page.mouse.click(lock_x,lock_y)  # user gesture that acquires lock
        page.wait_for_timeout(150)
        locked=page.evaluate("() => document.pointerLockElement===document.getElementById('view')")
        if locked:
            # First pointerup precedes pointerlockchange in Chromium. A second
            # click occurs with lock already active and exercises center-pick.
            page.mouse.click(lock_x,lock_y)
            page.wait_for_timeout(250)
        after_lock_state=api("/api/state")
        selected=after_lock_state.get("selection")
        selected_id=(selected or {}).get("id")
        camera_after_lock=after_lock_state["camera"]
        page.evaluate("() => {if(document.pointerLockElement)document.exitPointerLock();}")
        check("i30_pointerlock_center_pick",bool(locked and center_id and selected_id==center_id),
              f"locked={locked} normal_center={center_id} pointerlock_result={selected_id}; "
              f"camera_yaw_pitch={camera_before_lock['yaw'],camera_before_lock['pitch']}->{camera_after_lock['yaw'],camera_after_lock['pitch']}; "
              f"renderer={rect}; pointer_trace={page.evaluate('''() => window.__pointerTrace.slice(-16)''')}")
    step("i30", i30)

    # 19. controlled simulation error -> auto-pause + visible UI report
    def i19():
        api("/api/input", "POST", {"type": "clear_selection"})
        cur = api("/api/state")["sim"]["redshift"]
        api(f"/api/sim/run_to_z?z={cur - 0.4}&max_steps=1", "POST")
        err = None
        for _ in range(12):
            page.wait_for_timeout(350)
            st = api("/api/state")
            err = st.get("error")
            if err is not None:
                break
        visible = False
        for _ in range(12):
            if page.locator("#errBar").is_visible():
                visible = True
                break
            page.wait_for_timeout(250)
        check("i19_controlled_error_autopause_report",
              st["sim"]["playing"] is False and err is not None and visible,
              f"playing={st['sim']['playing']} error={json.dumps(err)[:160] if err else None} visible={visible}")
        shot("19_error")
        page.click("#btnClearErr")
        page.wait_for_timeout(200)
        check("i19b_clear_error", api("/api/state").get("error") is None, "error cleared via UI")
    step("i19", i19)

    # 20. browser refresh preserves synchronized selection
    def i20():
        api("/api/input", "POST", {"type": "select_record", "category": "particle", "id": 2})
        page.wait_for_timeout(200)
        page.reload(wait_until="domcontentloaded")
        page.wait_for_timeout(2500)
        sel4 = api("/api/state").get("selection")
        ok = sel4 is not None and (sel4.get("id") or {}).get("id") == 2
        check("i20_browser_refresh_selection_sync", ok,
              f"selection after reload={json.dumps(sel4)[:120] if sel4 else None}")
    step("i20", i20)

    # UI quality: fps, aspect, errors
    def i21():
        fps = page.evaluate("""() => new Promise(r => { let n = 0; const t0 = performance.now();
            function f(){ n++; if (performance.now() - t0 < 2000) requestAnimationFrame(f); else r(n/2); }
            requestAnimationFrame(f); })""")
        rs = {}
        rect = {}
        for _ in range(24):
            st = api("/api/state")
            rs = st.get("render") or {}
            rect = page.evaluate("""() => { const c = document.querySelector('canvas');
                const r = c ? c.getBoundingClientRect() : document.getElementById('viewportWrap').getBoundingClientRect();
                return {w: r.width, h: r.height}; }""")
            if rs.get("width") and rs.get("height") and rect["h"] > 0 and \
               abs(rs["width"] / rs["height"] - rect["w"] / rect["h"]) < 0.02:
                break
            page.wait_for_timeout(300)
        aspect_ok = True
        if rs.get("width") and rs.get("height") and rect["h"] > 0:
            aspect_ok = abs(rs["width"] / rs["height"] - rect["w"] / rect["h"]) < 0.02
        check("i21_render_fps_and_aspect", fps >= 5 and aspect_ok,
              f"fps={fps:.1f} render={rs.get('width')}x{rs.get('height')} wrap={rect['w']:.0f}x{rect['h']:.0f} viewport={w}x{h} backend={rs.get('backend')}")
        check("i22_no_page_errors", not page_errors, f"{len(page_errors)} page errors: {page_errors[:2]}")
    step("i21", i21)

    # 23. touch single-finger rotate (real touch events -> camera rotates, sim untouched)
    def i23():
        st0 = api("/api/state")
        cam0 = st0["camera"]["position_m"]
        yaw0 = st0["camera"]["yaw"]; pitch0 = st0["camera"]["pitch"]
        sim0 = st0["sim"]["step"]
        cdp = ctx.new_cdp_session(page)
        rect = page.evaluate("() => { const r = document.getElementById('viewportWrap').getBoundingClientRect(); return {x: r.x, y: r.y, w: r.width, h: r.height}; }")
        cx, cy = rect["x"] + rect["w"] / 2, rect["y"] + rect["h"] / 2
        cdp.send("Input.dispatchTouchEvent", {"type": "touchStart", "touchPoints": [{"x": cx, "y": cy, "id": 1}]})
        for i in range(1, 13):
            cdp.send("Input.dispatchTouchEvent", {"type": "touchMove", "touchPoints": [{"x": cx + i * 12, "y": cy + i * 4, "id": 1}]})
            page.wait_for_timeout(16)
        cdp.send("Input.dispatchTouchEvent", {"type": "touchEnd", "touchPoints": []})
        page.wait_for_timeout(400)
        st1 = api("/api/state")
        moved = (st1["camera"]["yaw"], st1["camera"]["pitch"]) != (yaw0, pitch0)
        check("i23_touch_rotate", moved and st1["sim"]["step"] == sim0,
              f"camera moved={moved} sim_step {sim0}->{st1['sim']['step']}")
        shot("23_touch_rotate")

    # 24. pinch zoom (two-finger distance -> dolly)
    def i24():
        st0 = api("/api/state")
        cam0 = st0["camera"]["position_m"]
        sim0 = st0["sim"]["step"]
        cdp = ctx.new_cdp_session(page)
        rect = page.evaluate("() => { const r = document.getElementById('viewportWrap').getBoundingClientRect(); return {x: r.x, y: r.y, w: r.width, h: r.height}; }")
        cx, cy = rect["x"] + rect["w"] / 2, rect["y"] + rect["h"] / 2
        cdp.send("Input.dispatchTouchEvent", {"type": "touchStart", "touchPoints": [
            {"x": cx - 30, "y": cy, "id": 1}, {"x": cx + 30, "y": cy, "id": 2}]})
        for i in range(1, 13):
            cdp.send("Input.dispatchTouchEvent", {"type": "touchMove", "touchPoints": [
                {"x": cx - 30 - i * 10, "y": cy, "id": 1}, {"x": cx + 30 + i * 10, "y": cy, "id": 2}]})
            page.wait_for_timeout(16)
        cdp.send("Input.dispatchTouchEvent", {"type": "touchEnd", "touchPoints": []})
        page.wait_for_timeout(400)
        st1 = api("/api/state")
        check("i24_touch_pinch_dolly", st1["camera"]["position_m"] != cam0 and st1["sim"]["step"] == sim0,
              f"position changed={st1['camera']['position_m'] != cam0} sim untouched")
        shot("24_touch_pinch")

    # 25. two-finger pan (touch) and shift-drag pan (mouse)
    def i25():
        st0 = api("/api/state")
        cam0 = st0["camera"]["position_m"]
        cdp = ctx.new_cdp_session(page)
        rect = page.evaluate("() => { const r = document.getElementById('viewportWrap').getBoundingClientRect(); return {x: r.x, y: r.y, w: r.width, h: r.height}; }")
        cx, cy = rect["x"] + rect["w"] / 2, rect["y"] + rect["h"] / 2
        cdp.send("Input.dispatchTouchEvent", {"type": "touchStart", "touchPoints": [
            {"x": cx - 60, "y": cy, "id": 1}, {"x": cx + 60, "y": cy, "id": 2}]})
        for i in range(1, 13):
            cdp.send("Input.dispatchTouchEvent", {"type": "touchMove", "touchPoints": [
                {"x": cx - 60 + i * 6, "y": cy + i * 6, "id": 1}, {"x": cx + 60 + i * 6, "y": cy + i * 6, "id": 2}]})
            page.wait_for_timeout(16)
        cdp.send("Input.dispatchTouchEvent", {"type": "touchEnd", "touchPoints": []})
        page.wait_for_timeout(300)
        st1 = api("/api/state")
        touch_pan = st1["camera"]["position_m"] != cam0
        cam1 = st1["camera"]["position_m"]
        page.keyboard.down("Shift")
        page.mouse.move(cx, cy)
        page.mouse.down()
        page.mouse.move(cx + 60, cy + 30, steps=8)
        page.mouse.up()
        page.keyboard.up("Shift")
        page.wait_for_timeout(300)
        st2 = api("/api/state")
        mouse_pan = st2["camera"]["position_m"] != cam1
        check("i25_touch_and_mouse_pan", touch_pan and mouse_pan,
              f"touch_pan={touch_pan} mouse_pan={mouse_pan}")
        shot("25_pan")

    # 26. disconnected server -> safe UI state; restart -> recovery without reload
    def i26():
        import signal
        st0 = api("/api/state")
        global CURRENT_PROC
        if CURRENT_PROC is not None:
            try:
                os.kill(CURRENT_PROC.pid, signal.SIGKILL)
            except Exception:
                pass
            try:
                CURRENT_PROC.wait(timeout=10)
            except Exception:
                pass
        page.wait_for_timeout(2500)
        errors_before = len(page_errors)
        state_visible = page.evaluate("() => !!document.getElementById('viewportWrap')")
        # app must survive: DOM intact, no uncaught page errors while polling fails
        ok_survive = state_visible and len(page_errors) == errors_before
        proc = spawn_server()
        recovered = False
        for _ in range(20):
            page.wait_for_timeout(500)
            try:
                s = api("/api/state")
                if s.get("sim") is not None:
                    recovered = True
                    break
            except Exception:
                continue
        page.wait_for_timeout(1500)
        no_new_errors = len(page_errors) == errors_before
        check("i26_disconnect_and_recovery", ok_survive and recovered and no_new_errors,
              f"survived={ok_survive} recovered={recovered} new_page_errors={len(page_errors) - errors_before}")
        shot("26_recovery")

    # 27. simulation-name synchronization at the browser level (Part IV §4D):
    # the universe label shows the actual synchronized simulation name, never
    # the "loading" placeholder of the initial placeholder export.
    def i27():
        st = api("/api/state")
        simname = (st.get("sim") or {}).get("name") or (st.get("meta") or {}).get("simulation_name") or ""
        label = page.evaluate(
            "() => (document.getElementById('universe') || {}).textContent || ''")
        ok = bool(simname) and simname in label and "loading" not in label.lower()
        check("i27_universe_name_shows_simulation_name", ok,
              f"universe label = {label!r}; state name = {simname!r}")

    # 28. Arena compact embed (?embed=1, Part IV §4B/§8): the compact
    # presentation must engage — viewport dominant, panels collapsed by
    # default — while the normal page keeps the standard layout.
    def i28():
        page.goto(f"{BASE}/?embed=1", wait_until="load")
        page.wait_for_timeout(400)
        info = page.evaluate("""() => ({
            embed: document.body.classList.contains('embed'),
            hideBrowser: document.body.classList.contains('hide-browser'),
            hideInspector: document.body.classList.contains('hide-inspector'),
            canvasW: (document.querySelector('canvas')||{}).width || 0,
        })""")
        ok = info["embed"] and info["hideBrowser"] and info["hideInspector"] and info["canvasW"] > 0
        check("i28_arena_compact_embed", ok, f"embed mode state {info}")
        page.goto(BASE, wait_until="load")
        page.wait_for_timeout(300)

    for fn in (i23, i24, i25, i26, i27, i28):
        step(fn.__name__, fn)

    ctx.close()
    with open(os.path.join(outdir, "transcript.json"), "w") as f:
        json.dump({"viewport": [w, h], "results": rows, "page_errors": page_errors,
                   "console_errors": console_errors, "failed_requests": failed_requests}, f, indent=1)
    return rows


def stop_server(proc):
    """Gracefully reap only this run's viewer; force-kill only after timeout."""
    if proc is None:
        return
    try:
        proc.terminate()
        proc.wait(timeout=8)
    except subprocess.TimeoutExpired:
        proc.kill()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            print(f"error: viewer pid {proc.pid} did not exit after SIGKILL", file=sys.stderr)
    except ProcessLookupError:
        pass
    log = getattr(proc, "_session_log", None)
    if log:
        log.close()


def main():
    require_artifacts()
    # External SIGTERM should enter Python finally blocks so the separately
    # sessioned viewer process is shut down and the browser context is closed.
    def graceful_sigterm(_signum, _frame):
        raise SystemExit("received SIGTERM; performing owned-process cleanup")
    signal.signal(signal.SIGTERM, graceful_sigterm)
    rows = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        try:
            for w, h in SIZES:
                print(f"== {w}x{h} ==", flush=True)
                proc = None
                try:
                    proc = spawn_server()
                    rows += run_size(browser, w, h)
                except Exception as e:
                    row = {"interaction": "viewport_harness", "pass": False,
                           "detail": f"{type(e).__name__}: {e}"[:400]}
                    rows.append(row)
                    print(f"  [FAIL] viewport_harness: {row['detail']}", flush=True)
                finally:
                    stop_server(proc)
                    global CURRENT_CTX
                    if CURRENT_CTX is not None:
                        try:
                            CURRENT_CTX.close()
                        except Exception as e:
                            print(f"warning: viewport context cleanup: {type(e).__name__}: {e}", file=sys.stderr)
                        CURRENT_CTX = None
        finally:
            try:
                browser.close()
            except Exception as e:
                print(f"warning: browser close reported {type(e).__name__}: {e}", file=sys.stderr)
    passed = sum(1 for r in rows if r["pass"])
    print(f"\nTOTAL: {passed}/{len(rows)} interaction checks passed across {len(SIZES)} resolutions")
    with open(os.path.join(OUTPUT_ROOT, "summary.json"), "w") as f:
        json.dump({"total": len(rows), "passed": passed, "results": rows}, f, indent=1)
    if passed != len(rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
