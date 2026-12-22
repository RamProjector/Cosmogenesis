// ---------- toolbar buttons -------------------------------------------
$("btnReset").onclick = () => postInput({ type: "reset_camera" });
$("btnReturn").onclick = () => postInput({ type: "return_previous" });
$("btnFocus").onclick = () => postInput({ type: "focus_selected" });
$("btnZoomIn").onclick = () => postInput({ type: "dolly", amount: 0.12 });
$("btnZoomOut").onclick = () => postInput({ type: "dolly", amount: -0.12 });
$("btnDomain").onclick = () => postInput({ type: "toggle_domain" });
$("btnPlay").onclick = () => simControl("/api/sim/toggle");
$("btnStep").onclick = () => simControl("/api/sim/step?n=1");
$("btnSteps").onclick = () => {
  const raw = Number($("stepsN").value);
  if (!Number.isInteger(raw) || raw < 1) {
    showError("invalid step count", "Enter a whole number of simulation steps from 1 to 1,000,000.");
    return;
  }
  const n = Math.min(1e6, raw);
  $("stepsN").value = String(n);
  simControl("/api/sim/steps?n=" + n);
};
$("btnRunZ").onclick = () => {
  const z = parseFloat($("targetZ").value);
  if (!isFinite(z)) return;
  post("/api/sim/run_to_z?z=" + z).then((r) => {
    if (r.ok) refreshSelection();
    else r.json().then((j) => showError("target rejected", j.error || "unreachable target"));
  }).catch(() => {});
};
$("btnClearErr").onclick = () => simControl("/api/sim/clear_error");
$("btnRestore").onclick = () => simControl("/api/sim/restore");
$("btnDismissErr").onclick = hideErrorBar;
$("btnCollapseAll").onclick = () => {
  expanded.clear();
  document.querySelectorAll(".cat.open").forEach((c) => {
    c.classList.remove("open");
    clearBrowserCategory(c);
  });
};
$("btnHelp").onclick = () => $("help").classList.toggle("visible");
const settingsDialog=$("settingsDialog");
$("prefRememberLayout").checked=uiLayout.remember;
$("prefCompact").checked=uiLayout.compact;$("prefHints").checked=uiLayout.showHints;$("prefCrosshair").checked=uiLayout.showCrosshair;
$("btnSettings").onclick=()=>settingsDialog.showModal();
$("btnCloseSettings").onclick=()=>settingsDialog.close();$("btnDoneSettings").onclick=()=>settingsDialog.close();
settingsDialog.addEventListener("click",event=>{if(event.target===settingsDialog)settingsDialog.close();});
settingsDialog.addEventListener("close",()=>$("btnSettings").focus());
$("prefCompact").onchange=()=>{document.body.classList.toggle("ui-compact",$("prefCompact").checked);saveUiLayout();};
$("prefHints").onchange=()=>{$("hint").hidden=!$("prefHints").checked;saveUiLayout();};
$("prefCrosshair").onchange=()=>{$("cross").hidden=!$("prefCrosshair").checked;saveUiLayout();};
$("prefRememberLayout").onchange=()=>saveUiLayout();
const commandDialog=$("commandDialog"),commandSearch=$("commandSearch"),commandResults=$("commandResults");
const commands=[
  ["Switch workspace: Explore",()=>setWorkspace("explore")],
  ["Switch workspace: Simulate",()=>setWorkspace("simulate")],
  ["Switch workspace: Analyze",()=>setWorkspace("analyze")],
  ["Toggle Explorer panel",()=>setPanelOpen("explorer",document.body.classList.contains("hide-browser"))],
  ["Toggle Inspector panel",()=>setPanelOpen("inspector",document.body.classList.contains("hide-inspector"))],
  ["Open settings",()=>settingsDialog.showModal()],
  ["Reset workspace layout",()=>$("btnResetLayout").click()],
  ["Reset camera",()=>$("btnReset").click()],
  ["Focus selected object",()=>$("btnFocus").click()],
  ["Toggle domain boundary",()=>$("btnDomain").click()],
  ["Play or pause simulation",()=>$("btnPlay").click()],
  ["Advance one simulation step",()=>$("btnStep").click()],
  ["Show controls and shortcuts",()=>$("btnHelp").click()]
];
let commandMatches=[],commandIndex=0;
function renderCommands(){
  const query=commandSearch.value.trim().toLowerCase();commandMatches=commands.filter(([label])=>label.toLowerCase().includes(query));commandIndex=Math.min(commandIndex,Math.max(0,commandMatches.length-1));commandResults.textContent="";
  commandMatches.forEach(([label,run],index)=>{const item=el("div","command-item",label);item.id="command-option-"+index;item.setAttribute("role","option");item.setAttribute("aria-selected",String(index===commandIndex));item.onclick=()=>{commandDialog.close();run();};commandResults.appendChild(item);});
  if(commandMatches.length)commandSearch.setAttribute("aria-activedescendant","command-option-"+commandIndex);else{commandSearch.removeAttribute("aria-activedescendant");commandResults.appendChild(el("div","empty","No matching commands."));}
}
function openCommandSearch(){commandSearch.value="";commandIndex=0;renderCommands();commandDialog.showModal();requestAnimationFrame(()=>commandSearch.focus());}
$("btnCommand").onclick=openCommandSearch;$("btnCloseCommands").onclick=()=>commandDialog.close();
commandSearch.addEventListener("input",()=>{commandIndex=0;renderCommands();});
commandSearch.addEventListener("keydown",event=>{
  if(event.key==="ArrowDown"||event.key==="ArrowUp"){event.preventDefault();if(commandMatches.length){commandIndex=(commandIndex+(event.key==="ArrowDown"?1:-1)+commandMatches.length)%commandMatches.length;renderCommands();}}
  else if(event.key==="Enter"&&commandMatches.length){event.preventDefault();const run=commandMatches[commandIndex][1];commandDialog.close();run();}
});
window.addEventListener("keydown",event=>{if((event.ctrlKey||event.metaKey)&&event.shiftKey&&event.key.toLowerCase()==="p"){event.preventDefault();openCommandSearch();}});
$("btnResetLayout").onclick=()=>{
  uiLayout={...DEFAULT_UI_LAYOUT};pinnedExplorer=true;pinnedInspector=true;$("btnPinExplorer").setAttribute("aria-pressed","true");$("btnPinInspector").setAttribute("aria-pressed","true");document.documentElement.style.setProperty("--left-pane","260px");document.documentElement.style.setProperty("--right-pane","300px");
  document.body.classList.remove("hide-browser","hide-inspector","ui-compact");$("hint").hidden=false;$("cross").hidden=false;
  $("prefCompact").checked=false;$("prefHints").checked=true;$("prefCrosshair").checked=true;$("prefRememberLayout").checked=true;
  setPanelOpen("explorer",true,false);setPanelOpen("inspector",true,false);setWorkspace("explore",false);setLeftTab("objects",false);setRightTab("properties",false);saveUiLayout();
};
for(const [which,id,defaultWidth,min,max] of [["left","splitLeft",260,180,420],["right","splitRight",300,200,460]]){
  const handle=$(id),property=which==="left"?"--left-pane":"--right-pane";let drag=null;
  const setWidth=value=>{const width=Math.max(min,Math.min(max,Math.round(value)));document.documentElement.style.setProperty(property,width+"px");handle.setAttribute("aria-valuenow",String(width));return width;};
  handle.addEventListener("pointerdown",event=>{if(event.button!==0)return;drag={x:event.clientX,width:parseFloat(getComputedStyle(document.documentElement).getPropertyValue(property))||defaultWidth};handle.classList.add("dragging");handle.setPointerCapture(event.pointerId);event.preventDefault();});
  handle.addEventListener("pointermove",event=>{if(!drag)return;const delta=event.clientX-drag.x;setWidth(drag.width+(which==="left"?delta:-delta));});
  const endDrag=()=>{if(!drag)return;drag=null;handle.classList.remove("dragging");saveUiLayout();if(typeof scheduleResize==="function")scheduleResize();};
  handle.addEventListener("pointerup",endDrag);handle.addEventListener("pointercancel",endDrag);handle.addEventListener("lostpointercapture",endDrag);
  handle.addEventListener("keydown",event=>{const current=parseFloat(getComputedStyle(document.documentElement).getPropertyValue(property))||defaultWidth;let next=current;const step=event.shiftKey?40:12;
    if(event.key==="ArrowLeft")next+=which==="left"?-step:step;else if(event.key==="ArrowRight")next+=which==="left"?step:-step;else if(event.key==="Home")next=min;else if(event.key==="End")next=max;else if(event.key==="Enter"){setPanelOpen(which==="left"?"explorer":"inspector",document.body.classList.contains(which==="left"?"hide-browser":"hide-inspector"));event.preventDefault();return;}else return;
    event.preventDefault();setWidth(next);saveUiLayout();if(typeof scheduleResize==="function")scheduleResize();
  });
}
const compactStart=window.matchMedia("(max-width: 639px)").matches;
$("btnBrowser").setAttribute("aria-pressed",String(!uiLayout.hideBrowser));$("btnInspector").setAttribute("aria-pressed",String(!compactStart&&!uiLayout.hideInspector));
window.addEventListener("keydown",event=>{if((event.ctrlKey||event.metaKey)&&event.key===","){event.preventDefault();settingsDialog.showModal();}});
function setPanelOpen(which,open,persist=true) {
  const compact=window.matchMedia("(max-width: 639px)").matches;
  const cls=which==="explorer"?"hide-browser":"hide-inspector";
  document.body.classList.toggle(cls,!open);
  if(compact){
    if(which==="explorer"&&open){document.body.classList.remove("show-inspector");$("btnInspector").setAttribute("aria-pressed","false");}
    if(which==="inspector"){
      document.body.classList.toggle("show-inspector",open);
      if(open)$("btnBrowser").setAttribute("aria-pressed","false");
    }
  }
  const toggle=$(which==="explorer"?"btnBrowser":"btnInspector");
  if(toggle)toggle.setAttribute("aria-pressed",String(open));
  if(persist)saveUiLayout();
  if(typeof scheduleResize==="function")scheduleResize();
}
$("btnBrowser").onclick = () => setPanelOpen("explorer",document.body.classList.contains("hide-browser")||document.body.classList.contains("show-inspector"));
$("btnHideExplorer").onclick = () => setPanelOpen("explorer",false);
$("btnHideInspector").onclick = () => setPanelOpen("inspector",false);
function setPanelPinned(which,pinned){
  const explorer=which==="explorer",button=$(explorer?"btnPinExplorer":"btnPinInspector");
  if(explorer)pinnedExplorer=pinned;else pinnedInspector=pinned;
  button.setAttribute("aria-pressed",String(pinned));button.setAttribute("aria-label",`${pinned?"Unpin":"Pin"} ${explorer?"Explorer":"Inspector"} panel`);
  button.title=pinned?`Pinned ${explorer?"Explorer":"Inspector"} panel`:"Unpinned: auto-hide when focus moves outside this panel";
  saveUiLayout();
}
$("btnPinExplorer").onclick=()=>setPanelPinned("explorer",!pinnedExplorer);
$("btnPinInspector").onclick=()=>setPanelPinned("inspector",!pinnedInspector);
$("btnPinExplorer").setAttribute("aria-pressed",String(pinnedExplorer));$("btnPinInspector").setAttribute("aria-pressed",String(pinnedInspector));
$("btnPinExplorer").setAttribute("aria-label",`${pinnedExplorer?"Unpin":"Pin"} Explorer panel`);$("btnPinInspector").setAttribute("aria-label",`${pinnedInspector?"Unpin":"Pin"} Inspector panel`);
document.addEventListener("pointerdown",event=>{
  if(!pinnedExplorer&&!document.body.classList.contains("hide-browser")&&!$("browser").contains(event.target)&&!$("btnBrowser").contains(event.target))setPanelOpen("explorer",false);
  if(!pinnedInspector&&!document.body.classList.contains("hide-inspector")&&!$("inspector").contains(event.target)&&!$("btnInspector").contains(event.target))setPanelOpen("inspector",false);
});
document.addEventListener("focusin",event=>{
  if(!pinnedExplorer&&!document.body.classList.contains("hide-browser")&&!$("browser").contains(event.target)&&!$("btnBrowser").contains(event.target))setPanelOpen("explorer",false);
  if(!pinnedInspector&&!document.body.classList.contains("hide-inspector")&&!$("inspector").contains(event.target)&&!$("btnInspector").contains(event.target))setPanelOpen("inspector",false);
});
$("btnMore").onclick = () => {
  document.body.classList.toggle("show-more");
};
// Compact iframe presentation: ?embed=1 collapses the panels by default and
// the CSS keeps the viewport dominant (Part IV §4B).
try {
  const qs = new URLSearchParams(location.search);
  if (qs.get("embed") === "1") {
    document.body.classList.add("embed", "hide-browser", "hide-inspector");
  }
} catch (e) { /* no URLSearchParams: normal layout */ }
$("btnInspector").onclick = () => setPanelOpen("inspector",window.matchMedia("(max-width: 639px)").matches?!document.body.classList.contains("show-inspector"):document.body.classList.contains("hide-inspector"));

// ---------- responsive framebuffer (Stage D §11) ----------------------
const DPR_CAP = 2;
function scheduleResize() {
  clearTimeout(window._resizeT);
  window._resizeT = setTimeout(sendResize, 150);
}
function sendResize() {
  const wrap = $("viewportWrap");
  const dpr = Math.min(window.devicePixelRatio || 1, DPR_CAP);
  const w = Math.max(64, Math.min(2048, Math.round(wrap.clientWidth * dpr)));
  const h = Math.max(64, Math.min(2048, Math.round(wrap.clientHeight * dpr)));
  post("/api/render/size", { w, h }).catch(() => {});
}
if (window.ResizeObserver) new ResizeObserver(scheduleResize).observe($("viewportWrap"));
window.addEventListener("resize", scheduleResize);

// ---------- boot ------------------------------------------------------
applySelection(null);
loadBrowser();
pollState();
syncSpeedBounds();
setTimeout(sendResize, 300);
