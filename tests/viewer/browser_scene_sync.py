#!/usr/bin/env python3
"""Focused Stage E browser integration checks. Requires Playwright/Chromium.
Run against a running viewer: python3 tests/viewer/browser_scene_sync.py [base-url]."""
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright

URL = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:18767"
VIEWPORTS = [(1920, 1080), (1366, 768), (1280, 720), (1024, 768), (800, 600), (390, 844)]

with sync_playwright() as p:
    chrome = next(Path("/opt/playwright/browsers").glob("chromium-*/chrome-linux64/chrome"))
    browser = p.chromium.launch(headless=True, executable_path=str(chrome))
    passed = 0
    try:
        for width, height in VIEWPORTS:
            page = browser.new_page(viewport={"width": width, "height": height})
            errors = []
            page.on("pageerror", lambda exc: errors.append(str(exc)))
            page.goto(URL, wait_until="domcontentloaded")
            page.wait_for_function("window.__cosmosRenderMetrics?.renders > 0", timeout=15000)
            before = page.evaluate("({m:window.__cosmosRenderMetrics.renders, rev:window.__cosmosSceneRevision, yaw:window.__cosmosCamera?.yaw, generation:window.__cosmosSceneGeneration})")
            snapshot_bytes = page.evaluate("fetch('/api/scene').then(r=>r.text()).then(t=>new TextEncoder().encode(t).length)")
            rect = page.locator("#view").bounding_box()
            x, y = rect["x"] + rect["width"] * .5, rect["y"] + rect["height"] * .5
            page.mouse.move(x, y); page.mouse.down(); page.mouse.move(x + 35, y + 12, steps=8); page.mouse.up()
            page.wait_for_timeout(150)
            moved = page.evaluate("window.__cosmosRenderMetrics.renders") > before["m"]
            camera = page.evaluate("window.__cosmosCamera?.yaw")
            revision = page.evaluate("window.__cosmosSceneRevision")
            assert moved, f"{width}x{height}: camera interaction did not refresh browser renderer"
            assert camera is not None, "camera diagnostics missing"
            response = page.evaluate("""async (rev) => {
              const s=await fetch('/api/scene?after='+rev+'&generation='+encodeURIComponent(window.__cosmosSceneGeneration));
              return {status:s.status, body:s.status===200?await s.json():null};
            }""", revision)
            assert response["status"] == 304, f"expected no-change 304, got {response['status']}"
            step = page.evaluate("fetch('/api/sim/step?n=1',{method:'POST'}).then(r=>r.status)")
            assert step in (200, 202), f"step route failed: {step}"
            page.wait_for_function("rev => window.__cosmosSceneRevision > rev", arg=revision, timeout=20000)
            after_update = page.evaluate("({rev:window.__cosmosSceneRevision,yaw:window.__cosmosCamera?.yaw,m:window.__cosmosRenderMetrics.renders})")
            assert after_update["yaw"] == camera, f"{width}x{height}: scene update overwrote camera"
            assert after_update["rev"] > revision, f"{width}x{height}: scene revision did not advance"
            assert after_update["m"] > before["m"], f"{width}x{height}: renderer did not refresh"
            page.set_viewport_size({"width":900,"height":700})
            page.wait_for_function("n => window.__cosmosRenderMetrics.renders > n", arg=after_update["m"], timeout=15000)
            resized = page.evaluate("({rev:window.__cosmosSceneRevision,yaw:window.__cosmosCamera?.yaw})")
            assert resized["rev"] == after_update["rev"] and resized["yaw"] == camera, "resize altered scene revision or camera"
            delta = page.evaluate("""async ({rev,generation}) => {
              const r=await fetch('/api/scene?after='+rev+'&generation='+encodeURIComponent(generation));
              const text=await r.text(); return {status:r.status,bytes:new TextEncoder().encode(text).length,body:text?JSON.parse(text):null};
            }""", {"rev":revision,"generation":before["generation"]})
            assert delta["status"] == 200 and delta["body"]["kind"] == "updates", f"incremental stream missing: {delta}"
            assert delta["body"]["updates"][0]["from_revision"] == revision
            stale = page.request.get(URL + "/api/scene?after=999999&generation=old-generation").json()
            assert stale["kind"] == "snapshot", f"stale cursor did not recover: {stale['kind']}"
            assert not errors, f"{width}x{height}: page errors {errors}"
            operations = sum(len(u["ops"]) for u in delta["body"]["updates"])
            render_ms = page.evaluate("window.__cosmosRenderMetrics.renderMs")
            print(f"PASS {width}x{height}: camera refresh; revision {revision}->{after_update['rev']}; camera preserved; snapshot={snapshot_bytes}B delta={delta['bytes']}B ops={operations} last-render={render_ms:.2f}ms")
            passed += 1
            page.close()

        # Inject a forged out-of-order batch. The browser must keep its prior
        # coherent scene and immediately request an authoritative snapshot.
        page = browser.new_page(viewport={"width": 800, "height": 600})
        page.goto(URL, wait_until="domcontentloaded")
        page.wait_for_function("window.__cosmosSceneRevision > 0", timeout=15000)
        cursor = page.evaluate("window.__cosmosSceneRevision")
        generation = page.evaluate("window.__cosmosSceneGeneration")
        injected = {"done": False, "snapshot": False, "seen": []}
        def corrupt_once(route):
            request_url = route.request.url
            injected["seen"].append(request_url)
            if not injected["done"] and "after=" in request_url:
                injected["done"] = True
                route.fulfill(status=200, content_type="application/json",
                    headers={"X-Scene-Revision":str(cursor+1), "X-Scene-Generation":generation},
                    body='{"kind":"updates","revision":%d,"updates":[{"from_revision":%d,"revision":%d,"ops":[]}]}' % (cursor+1,cursor-1,cursor))
            else:
                if injected["done"] and "after=" not in request_url:
                    injected["snapshot"] = True
                route.continue_()
        page.route("**/api/scene*", corrupt_once)
        with page.expect_response(lambda response: "/api/scene" in response.url and "after=" not in response.url, timeout=15000) as recovery_response:
            pass
        recovered_payload = recovery_response.value.json()
        assert recovered_payload["kind"] == "snapshot", "recovery request did not return snapshot"
        assert injected["done"] and injected["snapshot"], "out-of-order update did not trigger full snapshot recovery"
        page.wait_for_function("rev => window.__cosmosSceneRevision === rev", arg=cursor, timeout=10000)
        assert page.evaluate("window.__cosmosSceneRevision") == cursor, "invalid update changed the active revision"
        assert not page.evaluate("document.getElementById('viewStatus').textContent.includes('disconnected')"), "snapshot recovery left viewer disconnected"
        passed += 1
        print("PASS malformed/out-of-order incremental update rejected; full snapshot recovery completed")
        page.close()
    finally:
        browser.close()
print(f"{passed}/{len(VIEWPORTS)+1} browser synchronization checks passed")
