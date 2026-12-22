//! Embedded browser frontend: revisioned scene snapshots, an optional WebGL2
//! scene renderer, and a bounded software CPU compatibility fallback.

/// Shared standalone SVG symbol sprite for all toolbar and panel icons.
pub const UI_ICONS_SVG: &str = include_str!("www/icons.svg");
/// UI design tokens and theme variables.
pub const UI_TOKENS_CSS: &str = include_str!("www/ui/tokens.css");
/// Shared DOM and formatting modules used by the workbench controller.
pub const UI_DOM_JS: &str = include_str!("www/ui/dom.js");
pub const UI_FORMAT_JS: &str = include_str!("www/ui/format.js");

/// Browser page shell (embedded at compile time).
pub const APP_HTML: &str = include_str!("www/app.html");
/// Workbench stylesheet, served as a separate static asset.
pub const APP_CSS: &str = include_str!("www/app.css");
/// Workbench controller assembled from ordered source modules into one classic
/// script scope. Keeping the dependency order explicit avoids fragile globals
/// across module boundaries while preserving the existing browser runtime.
pub const APP_JS: &str = concat!(
    include_str!("www/ui/00-layout.js"),
    include_str!("www/ui/10-scene-state.js"),
    include_str!("www/ui/20-selection-browser.js"),
    include_str!("www/ui/30-camera-input.js"),
    include_str!("www/ui/40-toolbar-panels-boot.js"),
);
/// Combined static source used by source-level consistency tests.
pub const APP_SOURCE: &str = concat!(
    include_str!("www/app.html"), include_str!("www/app.css"), include_str!("www/ui/tokens.css"), include_str!("www/icons.svg"),
    include_str!("www/ui/00-layout.js"), include_str!("www/ui/10-scene-state.js"),
    include_str!("www/ui/20-selection-browser.js"), include_str!("www/ui/30-camera-input.js"),
    include_str!("www/ui/40-toolbar-panels-boot.js"), include_str!("www/ui/dom.js"), include_str!("www/ui/format.js"),
    include_str!("www/webgl-scene-renderer.js"), include_str!("www/scene-renderer.js"));

/// CPU software scene renderer for structured browser scene snapshots.
pub const SCENE_RENDERER_JS: &str = include_str!("www/scene-renderer.js");

/// Optional WebGL2 renderer; the browser falls back to CPU when unavailable.
pub const WEBGL_SCENE_RENDERER_JS: &str = include_str!("www/webgl-scene-renderer.js");
