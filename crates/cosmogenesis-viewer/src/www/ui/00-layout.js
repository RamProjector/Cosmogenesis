"use strict";
import { $, esc, el, kvRow } from "/ui/dom.js";
import { fmtSpeed } from "/ui/format.js";
const canvas = $("view");
const ctx = canvas.getContext("2d");
const UI_LAYOUT_KEY = "cosmogenesis.ui-layout.v2";
const DEFAULT_UI_LAYOUT = { workspace:"explore", leftTab:"objects", rightTab:"properties", leftWidth:260, rightWidth:300, hideBrowser:false, hideInspector:false, pinnedExplorer:true, pinnedInspector:true, compact:false, showHints:false, showCrosshair:true, remember:true };
function readUiLayout() {
  try {
    const saved=JSON.parse(localStorage.getItem(UI_LAYOUT_KEY)||"null");
    if(!saved||typeof saved!=="object")return {...DEFAULT_UI_LAYOUT};
    return {...DEFAULT_UI_LAYOUT,...saved,
      workspace:["explore","simulate","analyze"].includes(saved.workspace)?saved.workspace:"explore",
      leftTab:["objects","simulation"].includes(saved.leftTab)?saved.leftTab:"objects",
      rightTab:["properties","performance"].includes(saved.rightTab)?saved.rightTab:"properties",
      leftWidth:Number.isFinite(saved.leftWidth)?Math.max(180,Math.min(420,saved.leftWidth)):260,
      rightWidth:Number.isFinite(saved.rightWidth)?Math.max(200,Math.min(460,saved.rightWidth)):300,
      pinnedExplorer:saved.pinnedExplorer!==false,pinnedInspector:saved.pinnedInspector!==false};
  } catch (_) { return {...DEFAULT_UI_LAYOUT}; }
}
let uiLayout=readUiLayout();
let pinnedExplorer=uiLayout.pinnedExplorer,pinnedInspector=uiLayout.pinnedInspector;
function saveUiLayout() {
  try {
    if(!$("prefRememberLayout")?.checked){localStorage.removeItem(UI_LAYOUT_KEY);return;}
    uiLayout={...uiLayout,pinnedExplorer,pinnedInspector,leftWidth:parseFloat(getComputedStyle(document.documentElement).getPropertyValue("--left-pane"))||260,
      rightWidth:parseFloat(getComputedStyle(document.documentElement).getPropertyValue("--right-pane"))||300,
      hideBrowser:document.body.classList.contains("hide-browser"),hideInspector:document.body.classList.contains("hide-inspector"),
      compact:document.body.classList.contains("ui-compact"),showHints:!$("hint").hidden,showCrosshair:!$("cross").hidden,
      remember:$("prefRememberLayout").checked};
    localStorage.setItem(UI_LAYOUT_KEY,JSON.stringify(uiLayout));
  } catch (_) { /* private browsing/storage restrictions: keep this session usable */ }
}

function activateTab(buttonIds,panelIds,index,save=true) {
  const selected=Math.max(0,Math.min(buttonIds.length-1,index));
  buttonIds.forEach((id,i)=>{const button=$(id);button.setAttribute("aria-selected",String(i===selected));button.tabIndex=i===selected?0:-1;$(panelIds[i]).hidden=i!==selected;});
  return selected;
}
function setupTabList(buttonIds,panelIds,onChange) {
  buttonIds.forEach((id,index)=>{
    const button=$(id);button.addEventListener("click",()=>onChange(index));
    button.addEventListener("keydown",(event)=>{
      let next=index;if(event.key==="ArrowRight")next=(index+1)%buttonIds.length;else if(event.key==="ArrowLeft")next=(index+buttonIds.length-1)%buttonIds.length;else if(event.key==="Home")next=0;else if(event.key==="End")next=buttonIds.length-1;else return;
      event.preventDefault();onChange(next);$(buttonIds[next]).focus();
    });
  });
}
function setWorkspace(name,persist=true) {
  const names=["explore","simulate","analyze"],ids=["workspaceExplore","workspaceSimulate","workspaceAnalyze"];
  const active=names.includes(name)?name:"explore";
  ids.forEach((id,i)=>{const button=$(id);button.setAttribute("aria-selected",String(names[i]===active));button.tabIndex=names[i]===active?0:-1;});
  document.body.dataset.workspace=active;
  if(active==="simulate")setLeftTab("simulation",false);
  else setLeftTab("objects",false);
  setRightTab(active==="analyze"?"performance":"properties",false);
  uiLayout.workspace=active;
  if(persist)saveUiLayout();
}
function setLeftTab(name,persist=true) {
  const index=name==="simulation"?1:0;uiLayout.leftTab=index?"simulation":"objects";
  activateTab(["tabObjects","tabSimulation"],["objectsPanel","simulationPanel"],index);
  if(persist)saveUiLayout();
}
function setRightTab(name,persist=true) {
  const index=name==="performance"?1:0;uiLayout.rightTab=index?"performance":"properties";
  activateTab(["tabProperties","tabPerformance"],["propertiesPanel","performancePanel"],index);
  if(persist)saveUiLayout();
}
setupTabList(["tabObjects","tabSimulation"],["objectsPanel","simulationPanel"],i=>setLeftTab(i?"simulation":"objects"));
setupTabList(["tabProperties","tabPerformance"],["propertiesPanel","performancePanel"],i=>setRightTab(i?"performance":"properties"));
setupTabList(["workspaceExplore","workspaceSimulate","workspaceAnalyze"],[],i=>setWorkspace(["explore","simulate","analyze"][i]));
setLeftTab(uiLayout.leftTab,false);setRightTab(uiLayout.rightTab,false);setWorkspace(uiLayout.workspace,false);
document.documentElement.style.setProperty("--left-pane",uiLayout.leftWidth+"px");
document.documentElement.style.setProperty("--right-pane",uiLayout.rightWidth+"px");
$("splitLeft").setAttribute("aria-valuenow",String(uiLayout.leftWidth));$("splitRight").setAttribute("aria-valuenow",String(uiLayout.rightWidth));
document.body.classList.toggle("hide-browser",uiLayout.hideBrowser);document.body.classList.toggle("hide-inspector",uiLayout.hideInspector);
document.body.classList.toggle("ui-compact",uiLayout.compact);$("hint").hidden=!uiLayout.showHints;$("cross").hidden=!uiLayout.showCrosshair;
