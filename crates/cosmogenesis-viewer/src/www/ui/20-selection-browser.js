// ---------- selection & inspector (Stage D §8) -------------------------
let selectedKey = null;
function keyOf(sel) { return sel ? sel.id.category + ":" + sel.id.id : null; }
function applySelection(sel) {
  selectedKey = keyOf(sel);
  highlightBrowserSelection();
  const body = $("selBody");
  body.textContent = "";
  if (!sel) {
    body.className = "empty";
    body.textContent = "Click a rendered object or a browser entry. Unplaced records open " +
      "here but have no navigation destination.";
    return;
  }
  body.className = "";
  const head = el("div", "kv");
  kvRow(head, "identifier", sel.id.category + ":" + sel.id.id);
  kvRow(head, "name", sel.name || "—");
  kvRow(head, "category", sel.id.category);
  kvRow(head, "provenance", sel.provenance);
  kvRow(head, "resolution", sel.resolution);
  kvRow(head, "model", sel.model || "—");
  kvRow(head, "position", sel.spatial.position_m
    ? sel.spatial.position_m.map((v) => v.toExponential(6)).join(", ") + " m"
    : "unplaced — no defensible anchor");
  kvRow(head, "spatial status", sel.spatial.status);
  kvRow(head, "navigation", sel.navigable
    ? "available (focus / approach)" : "none — unplaced record");
  body.appendChild(head);
  const labels = Object.entries(sel.labels || {});
  if (labels.length) {
    body.appendChild(el("h4", null, "labels"));
    for (const [k, v] of labels) body.appendChild(el("span", "pill", k + ": " + v));
  }
  body.appendChild(el("h4", null, "physical properties"));
  const props = Object.entries(sel.properties || {});
  if (!props.length) body.appendChild(el("div", "empty", "none available"));
  else {
    const pkv = el("div", "kv");
    for (const [k, v] of props) {
      pkv.appendChild(el("div", "propk", k));
      pkv.appendChild(el("div", "mono", typeof v === "number" ? v.toExponential(6) : String(v)));
    }
    body.appendChild(pkv);
  }
  const parents = sel.parents || [];
  if (parents.length) {
    body.appendChild(el("h4", null, "parent records"));
    for (const p of parents) body.appendChild(el("div", "ev", "↳ " + p.category + ":" + p.id));
  }
  const events = sel.events || [];
  if (events.length) {
    body.appendChild(el("h4", null, "causal events"));
    for (const e of events) body.appendChild(el("div", "ev", "⚡ " + e.kind + " #" + e.event_id));
  }
  if (sel.id.category === "galaxy" && (sel.labels || {}).pathway === "particle_derived_fof_lineage_semianalytic") {
    body.appendChild(el("h4", null, "recorded sampled trajectory"));
    body.appendChild(el("div", "empty", "Saved host-tracking samples only; no intermediate physical motion is inferred."));
    const samples = el("div", "kv");
    const button = el("button", "btn", "Load saved samples");
    button.type = "button";
    button.addEventListener("click", async () => {
      button.disabled = true;
      try {
        const r = await fetch("/api/trajectory?category=galaxy&id=" + encodeURIComponent(sel.id.id), {cache:"no-store"});
        if (!r.ok) throw new Error("trajectory unavailable (" + r.status + ")");
        const data = await r.json();
        samples.textContent = "";
        for (const s of data.states || []) {
          const time = s.cosmic_time_s == null ? "time unavailable" : (s.cosmic_time_s / 3.15576e7).toExponential(5) + " yr";
          const pos = (s.position_m || []).map(v => Number(v).toExponential(4)).join(", ") + " m (catalog frame)";
          samples.appendChild(el("div", "ev", "step " + s.step + " · " + time + " · " + pos));
        }
        samples.appendChild(el("div", "empty", data.interpolation || "saved states only"));
      } catch (e) {
        samples.textContent = "";
        samples.appendChild(el("div", "empty", String(e)));
      } finally { button.disabled = false; }
    });
    body.appendChild(button);
    body.appendChild(samples);
  }
}

// ---------- object browser (Stage D §10: stateful, incremental) --------
const rowByKey = new Map();   // only currently materialized rows
const expanded = new Set();   // "placed|unplaced:cat"
const browserCategoryData = new Map();
const browserVisibleLimit = new Map();
const BROWSER_PAGE_SIZE = 200;
function groupKey(group, cat) { return group + ":" + cat; }
function clearBrowserCategory(catEl) {
  const itemsEl = catEl.querySelector(".items");
  if (!itemsEl) return;
  for (const row of itemsEl.querySelectorAll(".item[data-rk]")) rowByKey.delete(row.dataset.rk);
  itemsEl.textContent = "";
}
function renderBrowserCategory(gk, catEl) {
  const data = browserCategoryData.get(gk);
  if (!data) return;
  clearBrowserCategory(catEl);
  const itemsEl = catEl.querySelector(".items");
  const limit = browserVisibleLimit.get(gk) || BROWSER_PAGE_SIZE;
  for (const it of data.items.slice(0, limit)) {
    const rk = data.cat + ":" + it.id + ":" + (data.group === "placed" ? "p" : "u");
    const row = el("div", "item");
    row.dataset.rk = rk;
    row.appendChild(el("span", "nm", data.cat + ":" + it.id));
    row.appendChild(el("span", "dimv", it.main_property
      ? "  " + Object.entries(it.main_property).map(([k, v]) => k + "=" + (+v).toExponential(2)).join("")
      : ""));
    row.addEventListener("click", () => selectFromBrowser(data.cat, it.id, data.group));
    rowByKey.set(rk, row);
    itemsEl.appendChild(row);
  }
  if (data.items.length > limit) {
    const more = el("button", "toolbtn item-more", `Show ${Math.min(BROWSER_PAGE_SIZE, data.items.length - limit)} more (${data.items.length - limit} remaining)`);
    more.type = "button";
    more.addEventListener("click", (event) => {
      event.stopPropagation();
      browserVisibleLimit.set(gk, limit + BROWSER_PAGE_SIZE);
      renderBrowserCategory(gk, catEl);
    });
    itemsEl.appendChild(more);
  }
}

// Object-browser rendering states (Part IV §4C): exactly one of Loading,
// Populated, Empty, or Failed is shown; the transient message never sits
// beside rendered records.
function setTreeState(state, msg) {
  const st = document.getElementById("treeState");
  if (!st) return;
  if (state === "populated") { st.style.display = "none"; return; }
  st.style.display = "";
  st.textContent = msg || (state === "loading" ? "Loading\u2026"
    : state === "empty" ? "No observable records."
    : "Object browser disconnected \u2014 retrying\u2026");
}

async function loadBrowser() {
  let b;
  try {
    const res = await fetch("/api/browser", { cache: "no-store" });
    if (!res.ok) throw new Error("browser HTTP " + res.status);
    b = await res.json();
  } catch (e) {
    setTreeState("failed");
    setTimeout(loadBrowser, 2000);
    return;
  }
  const tree = $("tree");
  const seen = new Set();
  for (const group of ["placed", "unplaced"]) {
    for (const [cat, items] of Object.entries(b[group] || {})) {
      const gk = groupKey(group, cat);
      seen.add(gk);
      let catEl = tree.querySelector('[data-gk="' + CSS.escape(gk) + '"]');
      if (!catEl) {
        catEl = el("div", "cat");
        catEl.dataset.gk = gk;
        const head = el("div", "cathead");
        head.appendChild(el("span", null, cat.replace(/_/g, " ")));
        const tag = el("span", "tag " + (group === "placed" ? "placed" : "unplaced"), "");
        head.appendChild(tag);
        head.onclick = () => {
          const open = catEl.classList.toggle("open");
          if (open) {
            expanded.add(gk);
            renderBrowserCategory(gk, catEl);
          } else {
            expanded.delete(gk);
            clearBrowserCategory(catEl);
          }
        };
        catEl.appendChild(head);
        catEl.appendChild(el("div", "items"));
        tree.appendChild(catEl);
      }
      catEl.querySelector(".tag").textContent =
        items.length + (group === "placed" ? " spatially placed" : " unplaced");
      browserCategoryData.set(gk, { group, cat, items });
      if (expanded.has(gk)) {
        catEl.classList.add("open");
        renderBrowserCategory(gk, catEl);
      }
    }
  }
  // drop empty categories that vanished entirely
  for (const child of [...tree.children]) {
    if (child.dataset.gk && !seen.has(child.dataset.gk)) {
      clearBrowserCategory(child);
      browserCategoryData.delete(child.dataset.gk);
      browserVisibleLimit.delete(child.dataset.gk);
      expanded.delete(child.dataset.gk);
      child.remove();
    }
  }
  setTreeState(tree.children.length ? "populated" : "empty");
  highlightBrowserSelection();
  const totalRecords = [...browserCategoryData.values()].reduce((n, x) => n + x.items.length, 0);
  // Large evolved catalogs change slowly; avoid repeatedly downloading and
  // parsing megabytes of browser metadata while the user is navigating.
  setTimeout(loadBrowser, totalRecords > 1000 ? 8000 : 2000);
}

function highlightBrowserSelection() {
  for (const [rk, row] of rowByKey) {
    const [c, i, pu] = rk.split(":");
    const k = c + ":" + i;
    row.classList.toggle("sel", k === selectedKey);
    if (k === selectedKey && !row.closest(".cat").classList.contains("open") &&
        expanded.has(row.closest(".cat").dataset.gk)) {
      row.closest(".cat").classList.add("open");
    }
  }
}

async function selectFromBrowser(category, id, group) {
  await post("/api/input", { type: "select_record", category, id });
  await refreshSelection();
}

async function refreshSelection() {
  try {
    const s = await (await fetch("/api/state", { cache: "no-store" })).json();
    applyState(s);
  } catch (e) { /* next poll will sync */ }
}
