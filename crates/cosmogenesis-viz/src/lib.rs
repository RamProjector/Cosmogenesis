//! Observation-side camera core for Cosmogenesis (Phase 10 groundwork).
//!
//! This crate implements the *observation* side of CORE_REQUIREMENTS §4
//! ("Distant Observation"): camera state, scale-aware navigation, and level
//! selection — never physics. Every operation is a **pure function** over
//! read-only inputs, so the camera cannot affect physical outcomes or object
//! existence (`v1`, `v8`). The design follows SpaceEngine's proven approach
//! (free flight + object binding, speed auto-tuning, autopilot in
//! log-distance, reversed-Z depth) as recorded in RESEARCH_IMPROVEMENTS pass 8.
//!
//! Modules:
//! - [`position`] — dual-coordinate world positions (2⁴⁰ m integer cells +
//!   f64 offsets) keeping sub-millimetre precision anywhere in the observable
//!   volume, with camera-relative subtraction for rendering.
//! - [`camera`] — `CameraState`, the speed auto-tuning model, free-flight
//!   integration, and the log-distance [`camera::Autopilot`].
//! - [`quat`] — f64 quaternion orientation (minimal-rotation look-at,
//!   slerp) used by every camera mode.
//! - [`transform`] — camera-relative view transform, pinhole projection, and
//!   the reversed-Z (SpaceEngine 2015) / logarithmic (Kemen) depth mappings.
//! - [`lod`] — the eight CORE_REQUIREMENTS §4 [`lod::ObservationLevel`]s and
//!   the screen-error helper that Phase 10 LOD traversal will consume.
//!
//! Phase 10 (catalog-backed observation) adds [`catalog`] (the 1:1
//! source-truth layer over snapshot + history records), [`octree`]
//! (Fraedrich et al. 2009 sub-pixel LOD selection with density-weighted
//! caps), and [`render`] (deterministic [`render::RenderFrame`] + SVG).
//! Every drawn object resolves to exactly one real record (criterion 10);
//! the camera and LOD never affect physics or object existence (§4).
//! The GPU renderer and terrain/impostor backends remain named upgrades
//! (LIMITATIONS §11); superluminal camera speeds here are presentation-only
//! and never touch the physics layers.

#![forbid(unsafe_code)]

pub mod camera;
pub mod catalog;
pub mod lod;
pub mod octree;
pub mod position;
pub mod procedural;
pub mod quat;
pub mod raster;
pub mod render;
pub mod transform;

pub use camera::{
    Autopilot, CameraState, FlightCmd, LookPolicy, VelocityModel, auto_speed_m_s, step_free_flight,
};
pub use catalog::{
    CatalogObject, ExtendedCatalog, GalaxyRecord, ObservationCatalog, PlanetRecord,
    PlanetarySystemRecord, RecordRef, StarSynthesis, StarViewRecord, StellarSystemRecord,
};
pub use lod::{ObservationLevel, level_for_span, level_for_view, screen_error_px};
pub use octree::{LodParams, OctreeNode, OctreeParams, SceneOctree};
pub use position::{POSITION_CELL_M, WorldPosition};
pub use quat::Quat64;
pub use render::{DrawCmd, RenderFrame, Viewport, render_frame, render_svg};
pub use transform::{DepthMapping, Projected, ViewTransform};
