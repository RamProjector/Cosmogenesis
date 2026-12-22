# Viewer UI asset map

`app.html` is the semantic page shell. All reusable toolbar/panel SVG symbols (including dynamic Play/Pause states) live in `icons.svg` and are referenced through same-origin `<use>` links. Theme variables live in `ui/tokens.css`; structural and responsive component styles live in `app.css`.

The browser entry `/app.js` is assembled at compile time in `src/www.rs` from ordered fragments. They are concatenated into one script so existing cross-feature state remains in one scope while files are being separated safely:

1. `ui/00-layout.js` — imports shared helpers and initializes saved workbench layout/tabs.
2. `ui/10-scene-state.js` — connection state, scene synchronization, renderer integration, and polling.
3. `ui/20-selection-browser.js` — selection, inspector, and incremental object browser.
4. `ui/30-camera-input.js` — API dispatch, camera controls, pointer/touch, keyboard, and approach.
5. `ui/40-toolbar-panels-boot.js` — toolbar commands, panel behavior, resize, and startup.

Shared ES modules are served independently as `/ui/dom.js` and `/ui/format.js`. The render backends remain separate (`scene-renderer.js` and `webgl-scene-renderer.js`). The server embeds all assets with `include_str!`; no runtime filesystem lookup is required in a release build.

When moving a fragment, preserve ordering in `www.rs` and update `APP_SOURCE` so source-level UI tests inspect the same combined application. Next modularization step: replace implicit shared lexical state with an explicit app context, then convert the feature fragments to independently testable ES modules.
