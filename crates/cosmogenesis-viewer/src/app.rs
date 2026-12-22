//! Live application core (Stages C–D): one persistent universe environment.
//!
//! Responsibilities stay independent (directive §12 of Stage C; Stage D §2):
//! * physics — the in-process `Engine` (layer A);
//! * observation — `observation_export` (layer B);
//! * CPU rendering — `cosmogenesis_viz::raster` (layer C);
//! * interaction — camera, input, selection (layer D, this crate).
//!
//! Stage D corrections:
//! * errors are never discarded: a failed simulation step pauses evolution,
//!   records the failure ([`AppError`]), and keeps the last valid state and
//!   frame available ([`App::restore_last_valid`] recovers deliberately);
//! * selection uses a stable [`RecordKey`] `(category, id)` — never a vector
//!   index — and is re-validated after every scene synchronization;
//! * camera speed is set absolutely ([`InputEvent::SetSpeed`]) within
//!   domain-derived bounds and is never a simulation-speed control;
//! * simulation time advances only through real engine integration
//!   (bounded, queued stepping / target redshift);
//! * absence of `[universe_evolution]` means **particle-only** mode: no
//!   default statistical hosts, no model-derived galaxies or planets.

use std::collections::VecDeque;
use std::path::Path;

use cosmogenesis_storage::config::{
    InitialConditionsConfig, UniverseEvolutionConfig, ValidatedUniverseConfig,
    load_and_validate_config,
};
use cosmogenesis_storage::observation::{ModelIdentity, ObservationExportV1};
use cosmogenesis_structure::{HaloLineageV1, catalog::FofParams};
use cosmogenesis_universe::{CouplerConfig, UniverseCoupler};
use cosmogenesis_viz::octree::{LodParams, OctreeParams, SceneOctree};
use cosmogenesis_viz::raster::{Framebuffer, RasterOptions, RasterStats, render_catalog_cpu, render_catalog_cpu_selected};
use cosmogenesis_viz::transform::{DepthMapping, ViewTransform};

use crate::camera_ctl::CameraController;
use crate::scene::SceneState;

/// Interactive input events (queued by the frontend, applied per tick).
#[derive(Debug, Clone, PartialEq)]
pub enum InputEvent {
    /// Mouse-look deltas (radians).
    Look {
        /// Yaw delta.
        dyaw: f64,
        /// Pitch delta.
        dpitch: f64,
    },
    /// Keyboard state change (`"w"`, `"a"`, `"s"`, `"d"`, `"q"`, `"e"`,
    /// `"shift"`, ...).
    Key {
        /// Lowercase key name.
        key: String,
        /// Pressed (true) / released (false).
        down: bool,
    },
    /// Screen-space pan drag (pixels).
    Pan {
        /// Horizontal delta (px).
        dx: f64,
        /// Vertical delta (px).
        dy: f64,
    },
    /// Dolly zoom (positive = forward).
    Dolly {
        /// Amount in speed-units.
        amount: f64,
    },
    /// Multiply movement speed (modifier-key nudging only).
    ScaleSpeed {
        /// Multiplicative factor (>1 faster).
        factor: f64,
    },
    /// Absolute camera travel speed (m/s), clamped to domain bounds
    /// (Stage D §6: never a stale multiplicative adjustment).
    SetSpeed {
        /// Requested travel speed, m/s.
        speed_m: f64,
    },
    /// Click at framebuffer pixel `(x, y)` — object selection.
    Click {
        /// X pixel.
        x: usize,
        /// Y pixel.
        y: usize,
    },
    /// Reset the camera to its initial state.
    ResetCamera,
    /// Return to the previous camera state.
    ReturnPrevious,
    /// Focus the selected object (orient + frame).
    FocusSelected,
    /// Approach the selected object once (keyboard fallback).
    Approach {
        /// Suggested per-tick seconds.
        dt: f64,
    },
    /// Hold/release continuous approach (button + key `g` share this path).
    ApproachHeld {
        /// Held (true) / released (false).
        held: bool,
    },
    /// Toggle the domain-boundary wireframe.
    ToggleDomain,
    /// Select a record by stable identity (browser or viewport).
    SelectRecord {
        /// Record category (snake_case).
        category: String,
        /// Record id.
        id: u64,
    },
    /// Select an unplaced record (kept for API compatibility; equivalent to
    /// [`InputEvent::SelectRecord`] when the record is unplaced).
    SelectUnplaced {
        /// Record category.
        category: String,
        /// Record id.
        id: u64,
    },
    /// Clear the current selection.
    ClearSelection,
}

/// Stable record identity (Stage D §8): `(category, id)`, never a vector
/// index. Survives scene re-synchronization and export reordering.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct RecordKey {
    /// Record category (snake_case label).
    pub category: String,
    /// Record id within the category.
    pub id: u64,
}

impl RecordKey {
    /// Builds a key from a stored record.
    #[must_use]
    pub fn of(record: &cosmogenesis_storage::observation::ObjectRecord) -> Self {
        Self {
            category: crate::scene::category_label(record.id.category).to_owned(),
            id: record.id.id,
        }
    }
}

fn catalog_source_matches_key(source: cosmogenesis_viz::catalog::RecordRef, key: &RecordKey) -> bool {
    use cosmogenesis_viz::catalog::RecordRef;
    match source {
        RecordRef::Particle { index } => key.category == "particle" && key.id == index,
        RecordRef::Halo { id } => key.category == "fof_halo" && key.id == id,
        RecordRef::Galaxy { id } => key.category == "galaxy" && key.id == id,
        RecordRef::StellarSystem { id } => key.category == "stellar_system" && key.id == id,
        RecordRef::PlanetarySystem { id } => key.category == "planetary_system" && key.id == id,
        RecordRef::Planet { id } => key.category == "planet" && key.id == id,
        // A star view is derived from an explicit synthesis record; selecting
        // that record keeps each of its actually catalogued views visible.
        RecordRef::StarView { synthesis_id, .. } => {
            key.category == "star_formation_episode" && key.id == synthesis_id
        },
        RecordRef::Background => false,
    }
}

fn select_catalog_indices_for_render(
    catalog: &cosmogenesis_viz::catalog::ObservationCatalog,
    tree: &SceneOctree,
    view: &ViewTransform,
    params: &LodParams,
    selection: Option<&RecordKey>,
) -> Vec<u32> {
    let mut selected = tree.select(view, params);
    if let Some(key) = selection {
        for (index, object) in catalog.objects.iter().enumerate() {
            if catalog_source_matches_key(object.source, key) {
                selected.push(index as u32);
            }
        }
        selected.sort_unstable();
        selected.dedup();
    }
    selected
}

#[cfg(test)]
mod lod_selection_tests {
    use super::*;
    use cosmogenesis_viz::catalog::RecordRef;

    #[test]
    fn selected_record_source_matches_only_stable_category_and_id() {
        assert!(catalog_source_matches_key(RecordRef::Halo { id: 42 }, &RecordKey { category: "fof_halo".into(), id: 42 }));
        assert!(!catalog_source_matches_key(RecordRef::Halo { id: 42 }, &RecordKey { category: "galaxy".into(), id: 42 }));
        assert!(catalog_source_matches_key(RecordRef::StarView { synthesis_id: 42, index: 0 }, &RecordKey { category: "star_formation_episode".into(), id: 42 }));
    }

    #[test]
    fn selected_real_record_is_added_back_after_large_scene_frustum_cull() {
        use cosmogenesis_viz::catalog::{CatalogObject, Geometry, ObservationCatalog};
        use cosmogenesis_viz::lod::ObservationLevel;
        use cosmogenesis_viz::octree::{LodParams, OctreeParams, SceneOctree};
        use cosmogenesis_viz::position::WorldPosition;
        use cosmogenesis_viz::quat::Quat64;
        let count = 10_001_usize;
        let objects: Vec<_> = (0..count).map(|i| CatalogObject {
            level: ObservationLevel::Galaxy,
            position: WorldPosition::from_meters([1.0e6, 0.0, -10.0]).unwrap(),
            radius_m: 0.0,
            geometry: Geometry::Celestial,
            source: RecordRef::Galaxy { id: i as u64 },
        }).collect();
        let catalog = ObservationCatalog { objects };
        let tree = SceneOctree::build(&catalog.objects, &OctreeParams::default());
        let view = ViewTransform {
            camera_pos: WorldPosition::origin(),
            orientation: Quat64::identity(),
            fov_y_rad: 1.0,
            aspect: 1.0,
            near_m: 0.1,
            far_m: 1.0e9,
            depth: DepthMapping::ReversedZ,
        };
        let params = LodParams { tau_px: 1.0, viewport_height_px: 64.0, fov_y_rad: 1.0, cap_objects_per_node: 128 };
        let unselected = select_catalog_indices_for_render(&catalog, &tree, &view, &params, None);
        assert!(unselected.is_empty(), "off-frustum tree should be culled");
        let key = RecordKey { category: "galaxy".into(), id: 7_777 };
        let selected = select_catalog_indices_for_render(&catalog, &tree, &view, &params, Some(&key));
        assert_eq!(selected, vec![7_777]);
    }
}

/// A recorded application/physics failure (Stage D §3). Inspectable through
/// `/api/state`; cleared only deliberately.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AppError {
    /// Failure class (`"simulation"`, `"render"`, `"synchronization"`).
    pub kind: String,
    /// Human-readable cause.
    pub message: String,
    /// Simulation step at which the failure occurred.
    pub at_step: u64,
    /// Application tick at which the failure occurred.
    pub at_tick: u64,
}

/// Per-frame timing/telemetry for the benchmark strip.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FrameInfo {
    /// Frames rendered by the loop since startup.
    pub frames: u64,
    /// Last frame LOD/culling selection time (ns; zero when bypassed).
    pub lod_ns: u64,
    /// Last frame framebuffer clear time (ns).
    pub clear_ns: u64,
    /// Last frame projection/assembly time (ns).
    pub projection_ns: u64,
    /// Last frame raster time (ns).
    pub raster_ns: u64,
    /// Last frame PNG encode time (ns).
    pub encode_ns: u64,
    /// Objects drawn last frame.
    pub drawn: u64,
    /// Simulation-state epoch of the scene.
    pub epoch: u64,
    /// Framebuffer width.
    pub width: usize,
    /// Framebuffer height.
    pub height: usize,
}

/// Physics layer (Stage D §14): statistical universe-model layers are
/// strictly opt-in through `[universe_evolution]`.
enum Engine {
    /// Particle-only: engine N-body state + particle-derived FoF detection.
    /// No statistical hosts, galaxies, or planetary systems.
    ParticleOnly(cosmogenesis_engine::simulation::Simulation),
    /// Opt-in statistical layers (EPS merger trees, semi-analytic galaxies,
    /// sampled planetary systems) over the particle simulation.
    Coupled(UniverseCoupler),
}

impl Engine {
    fn step_n(&mut self, n: u64) -> Result<(), String> {
        match self {
            Engine::ParticleOnly(s) => {
                for _ in 0..n {
                    s.step(None).map_err(|e| e.to_string())?;
                }
                Ok(())
            }
            Engine::Coupled(c) => c.step_n(n).map_err(|e| e.to_string()),
        }
    }

    fn snapshot(&self) -> Result<cosmogenesis_storage::SnapshotEnvelopeV1, String> {
        match self {
            Engine::ParticleOnly(s) => s.to_snapshot(None).map_err(|e| e.to_string()),
            Engine::Coupled(c) => c.sim().to_snapshot(None).map_err(|e| e.to_string()),
        }
    }
}

/// The persistent application state (guarded by one mutex; the render loop
/// owns the tick).
pub struct App {
    /// Live physics simulation (in-process).
    sim: Engine,
    /// Evolution-model identity (from the validated config).
    identity: ModelIdentity,
    /// Shared, validated FoF parameters (single source of truth, §15).
    fof: FofParams,
    /// Persistent scene (synced from the live observation pipeline).
    pub scene: SceneState,
    /// Bounded authoritative scene delta history. Entries are contiguous by scene epoch.
    scene_updates: VecDeque<serde_json::Value>,
    scene_update_bytes: usize,
    scene_update_peak_len: usize,
    scene_update_peak_bytes: usize,
    /// Persistent interactive camera.
    pub camera: CameraController,
    /// Domain wireframe visibility.
    pub domain_visible: bool,
    /// Auto-advance evolution (play/pause).
    pub playing: bool,
    /// Current selection (stable record identity).
    pub selection: Option<RecordKey>,
    /// Held movement keys.
    keys: std::collections::HashSet<String>,
    /// Continuous-approach hold (button + key `g`).
    approach_held: bool,
    /// Queued input events.
    input: VecDeque<InputEvent>,
    /// Latest encoded frame (PNG bytes); kept valid after failures.
    latest_frame: Vec<u8>,
    /// Reusable software framebuffer; resized only when the requested viewport changes.
    framebuffer: cosmogenesis_viz::raster::Framebuffer,
    /// Cache key for the last rendered PNG.
    frame_cache_key: Option<(u64, [u64; 7], usize, usize, bool)>,
    /// Reused catalog: camera-only redraws must not clone every render object.
    catalog_cache: Option<(u64, bool, cosmogenesis_viz::catalog::ObservationCatalog)>,
    /// Spatial hierarchy cached with the immutable catalog snapshot.
    lod_cache: Option<(u64, bool, SceneOctree)>,
    /// Frame telemetry.
    pub info: FrameInfo,
    /// Interactive render size.
    render_size: (usize, usize),
    /// Ticks since startup (for diagnostics).
    ticks: u64,
    /// Wall-time accumulator for cadence-independent playback (one step/s).
    playback_elapsed_s: f64,
    /// Domain metadata (half extent, center) from the snapshot box.
    domain_meta: Option<(f64, [f64; 3])>,
    /// Last recorded failure (never silently discarded).
    pub last_error: Option<AppError>,
    /// Last successfully synchronized snapshot (deliberate recovery source).
    last_valid: Option<cosmogenesis_storage::SnapshotEnvelopeV1>,
    /// Validated config (kept for deliberate engine rebuild after failure).
    cfg: ValidatedUniverseConfig,
    /// Engine configuration (kept for deliberate engine rebuild).
    engine_cfg: cosmogenesis_engine::EngineConfig,
    /// Queued manual simulation steps (bounded consumption per tick).
    queued_steps: u64,
    /// Optional target-redshift campaign for controlled advancement (§7).
    campaign: Option<Campaign>,
    /// Optional persisted particle-derived lineage supplied at startup.
    path_a_lineage: Option<HaloLineageV1>,
    /// Optional persistent Path A central-galaxy history.
    path_a_galaxies: Option<cosmogenesis_universe::ParticleGalaxyHistoryV1>,
}

/// A bounded real-integration campaign toward a target redshift (§7).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Campaign {
    /// Requested target redshift.
    pub target_z: f64,
    /// Maximum engine steps allowed before reporting failure.
    pub max_steps: u64,
    /// Steps taken so far.
    pub taken: u64,
}

/// Bounded stepping budget per interactive tick (§7: bounded, adaptive,
/// event-aware advancement; keeps the frame loop responsive).
pub const MAX_STEPS_PER_TICK: u64 = 1;
/// Number of scene revisions retained for incremental reconnects. Older cursors
/// receive a fresh snapshot; memory is bounded by this count.
pub const MAX_SCENE_UPDATE_HISTORY: usize = 128;
/// Total retained serialized delta budget, preventing large-object updates from
/// defeating the revision-count bound.
pub const MAX_SCENE_UPDATE_HISTORY_BYTES: usize = 16 * 1024 * 1024;

fn scene_object_key(value: &serde_json::Value) -> Option<String> {
    let id = value.get("id")?;
    Some(format!(
        "{}:{}",
        id.get("category")?.as_str()?,
        id.get("id")?.as_u64()?
    ))
}

fn collect_scene_objects(
    scene: &serde_json::Value,
) -> std::collections::BTreeMap<String, (String, serde_json::Value)> {
    let mut objects = std::collections::BTreeMap::new();
    for (kind, field) in [("placed", "placed"), ("unplaced", "unplaced")] {
        if let Some(items) = scene.get(field).and_then(serde_json::Value::as_array) {
            for item in items {
                if let Some(key) = scene_object_key(item) {
                    objects.insert(key, (kind.to_owned(), item.clone()));
                }
            }
        }
    }
    objects
}

fn scene_delta(
    before: &serde_json::Value,
    after: &serde_json::Value,
    from: u64,
    revision: u64,
) -> serde_json::Value {
    let old = collect_scene_objects(before);
    let new = collect_scene_objects(after);
    let mut ops = Vec::new();
    for (key, (kind, object)) in &new {
        match old.get(key) {
            None => ops.push(serde_json::json!({"op":"create", "kind":kind, "object":object})),
            Some((old_kind, _)) if old_kind != kind => {
                ops.push(serde_json::json!({"op":"delete", "id":object["id"], "kind":old_kind}));
                ops.push(serde_json::json!({"op":"create", "kind":kind, "object":object}));
            }
            Some((_, old_object)) if old_object != object => {
                let mut old_without_position = old_object.clone();
                let mut new_without_position = object.clone();
                if let (Some(old), Some(new)) = (
                    old_without_position.as_object_mut(),
                    new_without_position.as_object_mut(),
                ) {
                    old.remove("position");
                    new.remove("position");
                }
                let mut old_without_visibility = old_object.clone();
                let mut new_without_visibility = object.clone();
                if let (Some(old), Some(new)) = (
                    old_without_visibility.as_object_mut(),
                    new_without_visibility.as_object_mut(),
                ) {
                    old.remove("visible");
                    new.remove("visible");
                }
                let mut old_without_relationships = old_object.clone();
                let mut new_without_relationships = object.clone();
                if let (Some(old), Some(new)) = (
                    old_without_relationships.as_object_mut(),
                    new_without_relationships.as_object_mut(),
                ) {
                    for key in ["parents", "events"] {
                        old.remove(key);
                        new.remove(key);
                    }
                }
                if old_without_position == new_without_position {
                    ops.push(serde_json::json!({"op":"transform", "kind":kind, "id":object["id"], "position":object["position"]}));
                } else if old_without_visibility == new_without_visibility {
                    ops.push(serde_json::json!({"op":"visibility", "kind":kind, "id":object["id"], "visible":object["visible"]}));
                } else if old_without_relationships == new_without_relationships {
                    ops.push(serde_json::json!({"op":"relationship", "kind":kind, "id":object["id"], "parents":object["parents"], "events":object["events"]}));
                } else {
                    ops.push(serde_json::json!({"op":"update", "kind":kind, "object":object}));
                }
            }
            _ => {}
        }
    }
    for (key, (kind, object)) in &old {
        if !new.contains_key(key) {
            ops.push(serde_json::json!({"op":"delete", "kind":kind, "id":object["id"]}));
        }
    }
    serde_json::json!({
        "from_revision":from, "revision":revision, "simulation_step":after["simulation_step"],
        "scale_factor":after["scale_factor"], "redshift":after["redshift"],
        "simulation_time_s":after["simulation_time_s"], "simulation_name":after["simulation_name"],
        "snapshot_payload_sha256":after["snapshot_payload_sha256"], "config_sha256":after["config_sha256"],
        "model_identity":after["model_identity"], "domain":after["domain"], "ops":ops
    })
}

impl App {
    /// Builds the live environment from a validated universe config.
    ///
    /// * Without `[universe_evolution]`: **particle-only** mode (Stage D
    ///   §14) — no statistical hosts are created.
    /// * With `[universe_evolution]`: the named statistical model layers
    ///   (explicit opt-in).
    ///
    /// # Errors
    ///
    /// Propagates config, engine, and coupler errors.
    pub fn new(
        config_path: &Path,
        from_snapshot: Option<&Path>,
        render_size: (usize, usize),
        speed_m: f64,
    ) -> Result<Self, String> {
        Self::new_with_path_a(config_path, from_snapshot, render_size, speed_m, None, None)
    }

    /// Builds the live environment and optionally loads versioned Path A records.
    /// Both history files are required together; absent sampled snapshot matches
    /// simply produce the ordinary live export without a fabricated anchor.
    pub fn new_with_path_a(
        config_path: &Path,
        from_snapshot: Option<&Path>,
        render_size: (usize, usize),
        speed_m: f64,
        lineage_path: Option<&Path>,
        galaxies_path: Option<&Path>,
    ) -> Result<Self, String> {
        let cfg: ValidatedUniverseConfig =
            load_and_validate_config(config_path).map_err(|e| e.to_string())?;
        let engine_cfg = cosmogenesis_engine::EngineConfig::from_validated_config(&cfg)
            .map_err(|e| e.to_string())?;
        let (engine, identity) = match &cfg.universe_evolution {
            Some(ue) => {
                let identity = ModelIdentity {
                    structure_model: ue.structure_model.clone(),
                    galaxy_model: ue.galaxy_model.clone(),
                    planetary_model: ue.planetary_model.clone(),
                };
                let ccfg = coupler_identity(&cfg, ue);
                let s = restore_sim(from_snapshot, &cfg, engine_cfg.clone())?;
                (
                    Engine::Coupled(
                        UniverseCoupler::new(s, engine_cfg.clone(), ccfg)
                            .map_err(|e| e.to_string())?,
                    ),
                    identity,
                )
            }
            None => {
                // Particle-only: absence of [universe_evolution] must never
                // silently activate default statistical hosts (§14).
                let identity = ModelIdentity {
                    structure_model: "particle_nbody".to_owned(),
                    galaxy_model: "none".to_owned(),
                    planetary_model: "none".to_owned(),
                };
                (
                    Engine::ParticleOnly(restore_sim(from_snapshot, &cfg, engine_cfg.clone())?),
                    identity,
                )
            }
        };
        // Shared FoF settings: the validated structure defaults (b = 0.2,
        // min 10 particles) are the single source of truth (§15).
        let fof = FofParams::default();
        let (path_a_lineage, path_a_galaxies) = match (lineage_path, galaxies_path) {
            (None, None) => (None, None),
            (Some(lp), Some(gp)) => {
                let lineage = HaloLineageV1::load(lp).map_err(|e| e.to_string())?;
                let galaxies = cosmogenesis_universe::ParticleGalaxyHistoryV1::load(gp)?;
                if galaxies.source_lineage_sha256 != lineage.lineage_sha256 {
                    return Err("Path A galaxy history references a different lineage".into());
                }
                (Some(lineage), Some(galaxies))
            }
            _ => {
                return Err(
                    "--halo-lineage and --path-a-galaxies must be supplied together".into(),
                );
            }
        };
        let camera = CameraController::new([0.0, 0.0, 0.0], speed_m);
        let mut app = Self {
            sim: engine,
            identity,
            fof,
            scene: SceneState::from_export(&placeholder_export(), None),
            scene_updates: VecDeque::new(),
            scene_update_bytes: 0,
            scene_update_peak_len: 0,
            scene_update_peak_bytes: 0,
            camera,
            domain_visible: true,
            playing: false,
            selection: None,
            keys: std::collections::HashSet::new(),
            approach_held: false,
            input: VecDeque::new(),
            latest_frame: Vec::new(),
            framebuffer: Framebuffer::new(render_size.0, render_size.1),
            frame_cache_key: None,
            catalog_cache: None,
            lod_cache: None,
            info: FrameInfo::default(),
            render_size,
            ticks: 0,
            playback_elapsed_s: 0.0,
            domain_meta: None,
            last_error: None,
            last_valid: None,
            cfg: cfg.clone(),
            engine_cfg,
            queued_steps: 0,
            campaign: None,
            path_a_lineage,
            path_a_galaxies,
        };
        app.sync_scene()?;
        // Frame the volume initially: stand off along +Z from the center.
        if let Some((half, center)) = app.domain_meta {
            app.camera =
                CameraController::new([center[0], center[1], center[2] + 3.0 * half], speed_m);
            app.camera.speed_m = half * 0.2;
        }
        app.last_valid = app.sim.snapshot().ok();
        Ok(app)
    }

    /// Live observation export of the current simulation state.
    ///
    /// # Errors
    ///
    /// Propagates snapshot/export errors.
    pub fn export(&self) -> Result<ObservationExportV1, String> {
        let mut export = match &self.sim {
            Engine::Coupled(c) => c
                .observation_export(&self.identity, Some(&self.fof))
                .map_err(|e| e.to_string())?,
            Engine::ParticleOnly(s) => {
                let env = s.to_snapshot(None).map_err(|e| e.to_string())?;
                cosmogenesis_universe::observation::observation_export(
                    &env,
                    &self.identity,
                    Some(&self.fof),
                )
                .map_err(|e| e.to_string())?
            }
        };
        if let (Some(lineage), Some(galaxies)) = (&self.path_a_lineage, &self.path_a_galaxies) {
            if lineage.catalogs.iter().any(|c| {
                c.snapshot_payload_sha256 == export.snapshot_payload_sha256
                    || (c.config_sha256 == export.config_sha256
                        && c.step == export.step
                        && c.scale_factor == export.scale_factor)
            }) {
                cosmogenesis_universe::attach_particle_galaxies(&mut export, lineage, galaxies)
                    .map_err(|e| e.to_string())?;
            }
        }
        Ok(export)
    }

    /// Returns actual recorded Path A samples for one high-bit galaxy ID.
    /// This endpoint data is a list of saved states; no interpolation is performed.
    #[must_use]
    pub fn path_a_trajectory_json(&self, galaxy_object_id: u64) -> serde_json::Value {
        let Some(galaxies) = &self.path_a_galaxies else {
            return serde_json::Value::Null;
        };
        let Some(galaxy_id) =
            galaxy_object_id.checked_sub(cosmogenesis_universe::PATH_A_GALAXY_ID_BASE)
        else {
            return serde_json::Value::Null;
        };
        let states: Vec<_> = galaxies
            .states
            .iter()
            .filter(|s| s.galaxy_id == galaxy_id)
            .collect();
        if states.is_empty() {
            serde_json::Value::Null
        } else {
            serde_json::json!({"galaxy_id":galaxy_object_id,"pathway":"particle_derived_fof_lineage_semianalytic","interpolation":"none; saved sampled states only","states":states})
        }
    }

    /// Re-reads the live simulation state into the persistent scene (called
    /// on startup and after every simulation advance — never by the camera).
    ///
    /// Re-validates the selection against the new state (§8): a selected
    /// record that no longer exists clears the selection.
    ///
    /// # Errors
    ///
    /// Propagates export errors.
    pub fn sync_scene(&mut self) -> Result<(), String> {
        let prior_scene = self.scene_json();
        let prior_revision = self.scene.epoch;
        let export = match self.export() {
            Ok(e) => e,
            Err(e) => {
                self.record_error("synchronization", &e);
                return Err(e);
            }
        };
        // Domain metadata comes from the snapshot state (real box).
        let env = self.sim.snapshot()?;
        if let Some(box_size_m) = env.payload.state.box_size_m {
            let half = box_size_m / 2.0;
            self.domain_meta = Some((half, [half, half, half]));
        }
        self.scene.sync(&export);
        if let Some((half, center)) = self.domain_meta {
            self.scene.domain = Some(cosmogenesis_viz::catalog::CatalogObject {
                level: cosmogenesis_viz::lod::ObservationLevel::Universe,
                position: cosmogenesis_viz::position::WorldPosition::from_meters(center)
                    .unwrap_or_else(|_| cosmogenesis_viz::position::WorldPosition::origin()),
                radius_m: 0.0,
                geometry: cosmogenesis_viz::catalog::Geometry::DomainBoundary {
                    half_extent_m: half,
                },
                source: cosmogenesis_viz::catalog::RecordRef::Background,
            });
        }
        // Selection survives synchronization by identity, or is cleared.
        if let Some(key) = self.selection.clone() {
            if self.resolve_selection(&key).is_none() {
                self.selection = None;
            }
        }
        let current_scene = self.scene_json();
        let delta = scene_delta(
            &prior_scene,
            &current_scene,
            prior_revision,
            self.scene.epoch,
        );
        let delta_bytes = delta.to_string().len();
        if delta_bytes > MAX_SCENE_UPDATE_HISTORY_BYTES {
            // An oversized lifecycle batch invalidates retained history; the
            // next client request recovers from a consistent full snapshot.
            self.scene_updates.clear();
            self.scene_update_bytes = 0;
        } else {
            self.scene_update_bytes = self.scene_update_bytes.saturating_add(delta_bytes);
            self.scene_updates.push_back(delta);
        }
        while self.scene_updates.len() > MAX_SCENE_UPDATE_HISTORY
            || self.scene_update_bytes > MAX_SCENE_UPDATE_HISTORY_BYTES
        {
            if let Some(removed) = self.scene_updates.pop_front() {
                self.scene_update_bytes = self
                    .scene_update_bytes
                    .saturating_sub(removed.to_string().len());
            }
        }
        self.scene_update_peak_len = self.scene_update_peak_len.max(self.scene_updates.len());
        self.scene_update_peak_bytes = self.scene_update_peak_bytes.max(self.scene_update_bytes);
        Ok(())
    }

    /// Returns a gap-free incremental batch or a full snapshot when the
    /// client's cursor is outside retained history. Caller holds App mutex.
    #[must_use]
    pub fn scene_sync_since(&self, after: Option<u64>) -> serde_json::Value {
        let current = self.scene.epoch;
        let contiguous = after.is_some_and(|cursor| {
            cursor <= current
                && (cursor == current
                    || self.scene_updates.front().is_some_and(|first| {
                        first["from_revision"].as_u64().is_some_and(|r| r <= cursor)
                    }))
        });
        if !contiguous || after.is_none() {
            return serde_json::json!({"kind":"snapshot", "revision":current, "scene":self.scene_json()});
        }
        let cursor = after.unwrap_or(0);
        let updates: Vec<_> = self
            .scene_updates
            .iter()
            .filter(|u| u["revision"].as_u64().is_some_and(|r| r > cursor))
            .cloned()
            .collect();
        let mut expected = cursor;
        for update in &updates {
            if update["from_revision"].as_u64() != Some(expected) {
                return serde_json::json!({"kind":"snapshot", "revision":current, "scene":self.scene_json()});
            }
            expected = update["revision"].as_u64().unwrap_or(expected);
        }
        if expected != current {
            return serde_json::json!({"kind":"snapshot", "revision":current, "scene":self.scene_json()});
        }
        serde_json::json!({"kind":"updates", "revision":current, "updates":updates})
    }

    /// Queues an input event (thread-safe via the app mutex).
    pub fn enqueue(&mut self, ev: InputEvent) {
        self.input.push_back(ev);
    }

    /// Advances the simulation by `n` real steps and re-syncs the scene.
    ///
    /// On failure: evolution pauses, the error is recorded, and the last
    /// valid state/frame remain available (never silently discarded).
    ///
    /// # Errors
    ///
    /// Propagates simulation errors.
    pub fn step_simulation(&mut self, n: u64) -> Result<(), String> {
        match self.sim.step_n(n) {
            Ok(()) => {
                if let Err(e) = self.sync_scene() {
                    self.record_error("synchronization", &e);
                    return Err(e);
                }
                self.last_valid = self.sim.snapshot().ok();
                Ok(())
            }
            Err(e) => {
                self.playing = false;
                self.queued_steps = 0;
                self.campaign = None;
                self.record_error("simulation", &e);
                Err(e)
            }
        }
    }

    /// Queues `n` manual simulation steps (consumed in bounded batches).
    pub fn queue_steps(&mut self, n: u64) {
        // Explicit queued stepping replaces any other advancement mode.
        self.playing = false;
        self.campaign = None;
        self.playback_elapsed_s = 0.0;
        self.queued_steps = self.queued_steps.saturating_add(n.min(1_000_000));
    }

    /// Starts continuous playback, replacing campaign/queued modes.
    pub fn play(&mut self) {
        if self.last_error.is_some() {
            return;
        }
        self.campaign = None;
        self.queued_steps = 0;
        self.playback_elapsed_s = 0.0;
        self.playing = true;
    }

    /// Cancels every pending advancement path; a later explicit step is allowed.
    pub fn pause(&mut self) {
        self.playing = false;
        self.campaign = None;
        self.queued_steps = 0;
        self.playback_elapsed_s = 0.0;
    }

    /// Current user-visible advancement state.
    #[must_use]
    pub fn has_pending_advancement(&self) -> bool {
        self.playing || self.campaign.is_some() || self.queued_steps > 0
    }

    #[must_use]
    pub fn advancement_status(&self) -> &'static str {
        if self.last_error.is_some() {
            "ERROR"
        } else if self.campaign.is_some() {
            "RUNNING TO REDSHIFT"
        } else if self.queued_steps > 0 {
            "PROCESSING QUEUED STEPS"
        } else if self.playing {
            "EVOLVING"
        } else {
            "PAUSED"
        }
    }

    /// Requests evolution toward a target redshift through real engine
    /// integration (§7). The target is reached by stepping; it is never
    /// assigned directly. `max_steps` bounds the campaign: if the engine
    /// cannot reach the target within the budget the limitation is reported
    /// as a recorded error and evolution halts.
    ///
    /// # Errors
    ///
    /// Returns an error for unreachable targets (already past, or `z ≤ -1`).
    pub fn request_target_z_budget(&mut self, z: f64, max_steps: u64) -> Result<(), String> {
        if !z.is_finite() || z <= -1.0 {
            return Err("target redshift must be greater than -1 (a > 0)".to_owned());
        }
        let current = self.scene.meta.redshift;
        if z >= current {
            return Err(format!(
                "target z={z} is not reachable: the simulation is already at z={current} \
                 (a target below the current redshift requires re-initialization)"
            ));
        }
        // A target campaign replaces queued and continuous advancement.
        self.playing = false;
        self.queued_steps = 0;
        self.campaign = Some(Campaign {
            target_z: z,
            max_steps: max_steps.max(1),
            taken: 0,
        });
        Ok(())
    }

    /// Requests a target-redshift campaign with the default step budget.
    ///
    /// # Errors
    ///
    /// See [`App::request_target_z_budget`].
    pub fn request_target_z(&mut self, z: f64) -> Result<(), String> {
        self.request_target_z_budget(z, 2_000_000)
    }

    /// Clears the recorded error deliberately (recovery acknowledgement).
    pub fn clear_error(&mut self) {
        self.last_error = None;
    }

    /// Restores the last valid simulation state after a failure (§3).
    ///
    /// Rebuilds the engine from the last successfully synchronized snapshot
    /// and re-derives the scene — the deliberate recovery path.
    ///
    /// # Errors
    ///
    /// Returns an error when no checkpoint is available or restore fails.
    pub fn restore_last_valid(&mut self) -> Result<(), String> {
        let env = self
            .last_valid
            .clone()
            .ok_or_else(|| "no valid checkpoint available".to_owned())?;
        let s = cosmogenesis_engine::simulation::Simulation::from_snapshot(
            &env,
            self.engine_cfg.clone(),
            true,
        )
        .map_err(|e| e.to_string())?;
        self.sim = match &self.cfg.universe_evolution {
            Some(ue) => {
                let ccfg = coupler_identity(&self.cfg, ue);
                Engine::Coupled(
                    UniverseCoupler::new(s, self.engine_cfg.clone(), ccfg)
                        .map_err(|e| e.to_string())?,
                )
            }
            None => Engine::ParticleOnly(s),
        };
        self.queued_steps = 0;
        self.campaign = None;
        self.sync_scene()?;
        self.clear_error();
        Ok(())
    }

    /// One loop tick: apply input, optionally advance physics, render.
    pub fn tick(&mut self, dt: f64) {
        self.ticks = self.ticks.wrapping_add(1);
        // 1. Apply queued input (camera + UI actions only). Clicks resolve
        // after this tick's render so they query the pick plane for the frame
        // that will be presented, not a separately regenerated approximation.
        let mut pending_click = None;
        while let Some(ev) = self.input.pop_front() {
            if let InputEvent::Click { x, y } = ev {
                pending_click = Some((x, y));
            } else {
                self.apply_input(ev, dt);
            }
        }
        // Continuous movement while keys are held.
        let (mut f, mut r, mut u) = (0.0, 0.0, 0.0);
        if self.keys.contains("w") {
            f += 1.0;
        }
        if self.keys.contains("s") {
            f -= 1.0;
        }
        if self.keys.contains("d") {
            r += 1.0;
        }
        if self.keys.contains("a") {
            r -= 1.0;
        }
        if self.keys.contains("e") {
            u += 1.0;
        }
        if self.keys.contains("q") {
            u -= 1.0;
        }
        if self.keys.contains("shift") || self.keys.contains("control") {
            let factor = if self.keys.contains("shift") {
                1.0 + 3.0 * dt
            } else {
                1.0 / (1.0 + 3.0 * dt)
            };
            self.camera.scale_speed(factor);
            // Held-key speed scaling must honor the same domain-derived
            // absolute bounds as the slider (§6) — never drift outside them.
            let (lo, hi) = self.speed_bounds_m();
            self.camera.set_speed(self.camera.speed_m.clamp(lo, hi));
        }
        if f != 0.0 || r != 0.0 || u != 0.0 {
            self.camera.fly(f, r, u, dt);
        }
        if self.approach_held || self.keys.contains("g") {
            self.approach(dt);
        }
        // 2. Physics advancement — never silently discarded (§3).
        if self.playing && self.queued_steps == 0 && self.campaign.is_none() {
            self.playback_elapsed_s += dt.max(0.0);
            if self.playback_elapsed_s >= 1.0 {
                self.playback_elapsed_s -= 1.0;
                if let Err(_e) = self.step_simulation(1) {
                    // Recorded and paused inside step_simulation; the frame loop
                    // continues presenting the last valid state.
                }
            }
        } else if !self.playing {
            self.playback_elapsed_s = 0.0;
        }
        if self.queued_steps > 0 {
            let n = self.queued_steps.min(MAX_STEPS_PER_TICK);
            self.queued_steps -= n;
            let _ = self.step_simulation(n); // errors recorded + paused above
        } else if let Some(mut c) = self.campaign.take() {
            if self.scene.meta.redshift <= c.target_z {
                // Reached by real integration.
            } else if c.taken >= c.max_steps {
                self.record_error(
                    "simulation",
                    &format!(
                        "target redshift z={} not reached within {} engine steps \
                         (stopped at z={}); raise the budget or inspect the run",
                        c.target_z, c.max_steps, self.scene.meta.redshift
                    ),
                );
            } else {
                c.taken += 1;
                if self.step_simulation(1).is_ok() {
                    self.campaign = Some(c);
                }
                // On failure the error is already recorded + paused.
            }
        }
        // 3. The live browser renderer consumes scene data, not PNG frames.
        // The Rust rasterizer is retained for explicit captures and on-demand
        // picking only; do not spend simulation-loop time encoding screenshots.
        if let Some((x, y)) = pending_click {
            self.render_and_store();
            self.pick_from_framebuffer(x, y);
        }
    }

    fn apply_input(&mut self, ev: InputEvent, dt: f64) {
        match ev {
            InputEvent::Look { dyaw, dpitch } => self.camera.look(dyaw, dpitch),
            InputEvent::Key { key, down } => {
                if down {
                    self.keys.insert(key);
                } else {
                    self.keys.remove(&key);
                }
            }
            InputEvent::Pan { dx, dy } => {
                let h = self.render_size.1 as f64;
                self.camera.pan(dx, dy, h);
            }
            InputEvent::Dolly { amount } => self.camera.dolly(amount),
            InputEvent::ScaleSpeed { factor } => {
                self.camera.scale_speed(factor);
                let (lo, hi) = self.speed_bounds_m();
                self.camera.set_speed(self.camera.speed_m.clamp(lo, hi));
            }
            InputEvent::SetSpeed { speed_m } => {
                let (lo, hi) = self.speed_bounds_m();
                self.camera.set_speed(speed_m.clamp(lo, hi));
            }
            InputEvent::Click { x, y } => self.pick(x, y),
            InputEvent::ResetCamera => self.camera.reset(),
            InputEvent::ReturnPrevious => self.camera.return_to_previous(),
            InputEvent::FocusSelected => self.focus_selected(),
            InputEvent::Approach { dt: d } => self.approach(d.max(dt)),
            InputEvent::ApproachHeld { held } => self.approach_held = held,
            InputEvent::ToggleDomain => self.domain_visible = !self.domain_visible,
            InputEvent::SelectRecord { category, id }
            | InputEvent::SelectUnplaced { category, id } => {
                let key = RecordKey { category, id };
                if self.resolve_selection(&key).is_some() {
                    self.selection = Some(key);
                }
            }
            InputEvent::ClearSelection => self.selection = None,
        }
    }

    /// Resolves a record key to `(is_placed, position_m, radius_m)`.
    fn resolve_selection(&self, key: &RecordKey) -> Option<(bool, Option<[f64; 3]>, f64)> {
        if let Some(o) = self
            .scene
            .placed
            .iter()
            .find(|o| RecordKey::of(&o.record) == *key)
        {
            let p = o
                .render
                .position
                .to_relative_m(&cosmogenesis_viz::position::WorldPosition::origin());
            return Some((true, Some(p), o.render.radius_m));
        }
        self.scene
            .unplaced
            .iter()
            .find(|u| RecordKey::of(&u.record) == *key)
            .map(|u| (false, u.record.spatial.position_m, 0.0))
    }

    fn selected_position(&self) -> Option<([f64; 3], f64)> {
        let key = self.selection.as_ref()?;
        match self.resolve_selection(key)? {
            (true, Some(p), r) => Some((p, r)),
            _ => None,
        }
    }

    fn focus_selected(&mut self) {
        if let Some((pos, radius)) = self.selected_position() {
            self.camera.focus(pos, radius);
        }
    }

    fn approach(&mut self, dt: f64) {
        if let Some((pos, _)) = self.selected_position() {
            self.camera.approach(pos, dt);
        }
    }

    fn pick(&mut self, x: usize, y: usize) {
        self.pick_from_framebuffer(x, y);
    }

    fn pick_from_framebuffer(&mut self, x: usize, y: usize) {
        self.selection = self.pick_resolution_at(x, y);
    }

    /// Resolves a pixel using the pick plane of the most recently rendered
    /// interactive framebuffer. Does not allocate or perform a second render.
    #[must_use]
    pub fn pick_resolution_at(&self, x: usize, y: usize) -> Option<RecordKey> {
        let (w, h) = self.render_size;
        if self.latest_frame.is_empty() || w == 0 || h == 0 {
            return None;
        }
        self.framebuffer
            .pick_at(x.min(w.saturating_sub(1)), y.min(h.saturating_sub(1)))
            .filter(|id| *id != 0)
            .and_then(|id| self.scene.placed.get(id as usize - 1))
            .map(|o| RecordKey::of(&o.record))
    }

    /// Records a failure (never silently discarded) and pauses evolution.
    fn record_error(&mut self, kind: &str, message: &str) {
        self.last_error = Some(AppError {
            kind: kind.to_owned(),
            message: message.to_owned(),
            at_step: self.scene.meta.step,
            at_tick: self.ticks,
        });
        self.pause();
    }

    /// Camera travel-speed bounds derived from the physical domain (§6).
    #[must_use]
    pub fn speed_bounds_m(&self) -> (f64, f64) {
        match self.domain_meta {
            Some((half, _)) => (half * 1.0e-5, half * 10.0),
            None => (1.0e3, 1.0e26),
        }
    }

    /// Updates the interactive framebuffer size (Stage D §11). Keeps the
    /// CPU render size consistent with the displayed viewport aspect.
    pub fn set_render_size(&mut self, w: usize, h: usize) {
        let size = (w.clamp(64, 2048), h.clamp(64, 2048));
        if self.render_size != size {
            self.render_size = size;
            self.frame_cache_key = None;
        }
    }

    /// The current interactive render size.
    #[must_use]
    pub fn render_size(&self) -> (usize, usize) {
        self.render_size
    }

    /// A verified snapshot of the live physics state (test/telemetry).
    ///
    /// # Errors
    ///
    /// Propagates snapshot errors.
    pub fn engine_snapshot(&self) -> Result<cosmogenesis_storage::SnapshotEnvelopeV1, String> {
        self.sim.snapshot()
    }

    /// The current view transform (camera → projection).
    #[must_use]
    pub fn view_transform(&self) -> ViewTransform {
        let origin = cosmogenesis_viz::position::WorldPosition::origin();
        let p = self.camera.position.to_relative_m(&origin);
        ViewTransform {
            camera_pos: cosmogenesis_viz::position::WorldPosition::from_meters(p)
                .unwrap_or_else(|_| cosmogenesis_viz::position::WorldPosition::origin()),
            orientation: self.camera.orientation(),
            fov_y_rad: self.camera.fov_y_rad,
            aspect: self.render_size.0 as f64 / self.render_size.1 as f64,
            near_m: self.near_plane(),
            far_m: 1.0e30,
            depth: DepthMapping::ReversedZ,
        }
    }

    /// Near plane scaled to the scene (prevents z-fighting at cosmic
    /// scales while keeping close-ups clipped correctly).
    fn near_plane(&self) -> f64 {
        let speed = self.camera.speed_m.max(1.0e-9);
        (speed * 1.0e-3).clamp(1.0e-6, 1.0e21)
    }

    fn render_and_store(&mut self) {
        let (w, h) = self.render_size;
        let p = self
            .camera
            .position
            .to_relative_m(&cosmogenesis_viz::position::WorldPosition::origin());
        let key = (
            self.scene.epoch,
            [
                p[0].to_bits(),
                p[1].to_bits(),
                p[2].to_bits(),
                self.camera.yaw.to_bits(),
                self.camera.pitch.to_bits(),
                self.camera.fov_y_rad.to_bits(),
                self.camera.speed_m.to_bits(),
            ],
            w,
            h,
            self.domain_visible,
        );
        if self.frame_cache_key == Some(key) && !self.latest_frame.is_empty() {
            return;
        }
        if self
            .catalog_cache
            .as_ref()
            .is_none_or(|(epoch, visible, _)| {
                *epoch != self.scene.epoch || *visible != self.domain_visible
            })
        {
            self.catalog_cache = Some((
                self.scene.epoch,
                self.domain_visible,
                self.scene.to_catalog(self.domain_visible),
            ));
        }
        let view = self.view_transform();
        self.framebuffer.resize(w, h);
        let catalog = &self.catalog_cache.as_ref().expect("catalog initialized").2;
        let fb = &mut self.framebuffer;
        // For large scenes, select a deterministic view-dependent subset from
        // the spatial hierarchy. This is a read-only rendering decision: the
        // source catalog and simulation records are left intact, and stable
        // catalog indices preserve pick identity. Small scenes remain exact.
        let mut lod_ns = 0_u64;
        let stats: RasterStats = if catalog.objects.len() > 10_000 {
            let lod_start = std::time::Instant::now();
            if self.lod_cache.as_ref().is_none_or(|(epoch, visible, _)| {
                *epoch != self.scene.epoch || *visible != self.domain_visible
            }) {
                self.lod_cache = Some((
                    self.scene.epoch,
                    self.domain_visible,
                    SceneOctree::build(&catalog.objects, &OctreeParams::default()),
                ));
            }
            let selected = select_catalog_indices_for_render(
                catalog,
                &self.lod_cache.as_ref().expect("LOD tree initialized").2,
                &view,
                &LodParams {
                    tau_px: 1.0,
                    viewport_height_px: h as f64,
                    fov_y_rad: view.fov_y_rad,
                    cap_objects_per_node: 2_048,
                },
                self.selection.as_ref(),
            );
            lod_ns = lod_start.elapsed().as_nanos() as u64;
            render_catalog_cpu_selected(catalog, &view, fb, &RasterOptions::default(), Some(&selected))
        } else {
            render_catalog_cpu(catalog, &view, fb, &RasterOptions::default())
        };
        let t1 = std::time::Instant::now();
        match fb.encode_png() {
            Ok(png) => {
                let t2 = std::time::Instant::now();
                self.info.frames += 1;
                self.info.lod_ns = lod_ns;
                self.info.clear_ns = stats.clear_ns;
                self.info.projection_ns = stats.projection_ns;
                self.info.raster_ns = stats.raster_ns;
                self.info.encode_ns = t2.duration_since(t1).as_nanos() as u64;
                self.info.drawn = stats.points_drawn + stats.spheres_drawn + stats.lines_drawn + stats.triangles_drawn;
                self.info.epoch = self.scene.epoch;
                self.info.width = w;
                self.info.height = h;
                self.latest_frame = png;
                self.frame_cache_key = Some(key);
            }
            Err(e) => {
                // Never present a silent blank frame: keep the last valid
                // frame and surface the failure (§3).
                self.record_error("render", &format!("PNG encode failed: {e}"));
            }
        }
    }

    /// Produces a CPU-rendered PNG only on explicit capture requests.
    pub fn render_latest_frame(&mut self) {
        self.render_and_store();
    }

    /// Latest explicitly captured CPU-rendered frame (PNG bytes).
    #[must_use]
    pub fn latest_frame(&self) -> &[u8] {
        &self.latest_frame
    }

    /// Renders a one-off diagnostic frame at an arbitrary size (used for
    /// validation captures — still live CPU output of the current state).
    ///
    /// # Errors
    ///
    /// Propagates encoding errors.
    pub fn render_diagnostic(&self, w: usize, h: usize) -> Result<Vec<u8>, String> {
        let catalog = self.scene.to_catalog(self.domain_visible);
        let mut view = self.view_transform();
        view.aspect = w as f64 / h as f64;
        let mut fb = Framebuffer::new(w, h);
        let _ = render_catalog_cpu(&catalog, &view, &mut fb, &RasterOptions::default());
        fb.encode_png().map_err(|e| e.to_string())
    }

    /// Coherent structured presentation snapshot for a scene consumer. The
    /// scene epoch and simulation step identify the authoritative source state;
    /// positions remain dual-coordinate to avoid flattening large coordinates.
    #[must_use]
    pub fn scene_json(&self) -> serde_json::Value {
        use crate::scene::category_label;
        let placed: Vec<_> = self.scene.placed.iter().map(|object| {
            let position = object.render.position;
            serde_json::json!({
                "id": {"category": category_label(object.record.id.category), "id": object.record.id.id},
                "name": &object.record.name,
                "position": {"cell": position.cell.map(|cell| cell.to_string()), "offset_m": position.offset_m},
                "radius_m": object.render.radius_m,
                "level": format!("{:?}", object.render.level),
                "geometry": "celestial_sphere",
                "visible": true,
                "provenance": format!("{:?}", object.record.provenance),
                "model": &object.record.model,
                "parents": &object.record.parents,
                "events": &object.record.events,
                "properties": &object.record.properties,
                "labels": &object.record.labels,
                "resolution": format!("{:?}", object.record.resolution),
            })
        }).collect();
        let unplaced: Vec<_> = self.scene.unplaced.iter().map(|entry| {
            serde_json::json!({
                "id": {"category": category_label(entry.record.id.category), "id": entry.record.id.id},
                "name": &entry.record.name,
                "provenance": format!("{:?}", entry.record.provenance),
                "reason": entry.reason,
                // Unplaced objects cannot be drawn. Keep this stream lean; the
                // inspector obtains full scientific metadata on demand from
                // the browser/selection endpoints instead of duplicating it
                // for every scene snapshot and retained incremental revision.
            })
        }).collect();
        let domain = self.scene.domain.as_ref().map(|object| {
            match object.geometry {
                cosmogenesis_viz::catalog::Geometry::DomainBoundary { half_extent_m } => serde_json::json!({
                    "position": {"cell": object.position.cell.map(|cell| cell.to_string()), "offset_m": object.position.offset_m},
                    "half_extent_m": half_extent_m,
                    "visible": self.domain_visible,
                }),
                cosmogenesis_viz::catalog::Geometry::Celestial => serde_json::Value::Null,
            }
        });
        serde_json::json!({
            "revision": self.scene.epoch,
            "simulation_step": self.scene.meta.step,
            "scale_factor": self.scene.meta.scale_factor,
            "redshift": self.scene.meta.redshift,
            "simulation_time_s": self.scene.meta.cosmic_time_s,
            "simulation_name": self.scene.meta.simulation_name,
            "snapshot_payload_sha256": self.scene.meta.snapshot_payload_sha256,
            "config_sha256": self.scene.meta.config_sha256,
            "model_identity": self.scene.meta.model_identity,
            "domain": domain,
            "placed": placed,
            "unplaced": unplaced,
        })
    }

    /// JSON telemetry for the frontend state strip.
    #[must_use]
    pub fn state_json(&self) -> serde_json::Value {
        let origin = cosmogenesis_viz::position::WorldPosition::origin();
        let p = self.camera.position.to_relative_m(&origin);
        let (speed_lo, speed_hi) = self.speed_bounds_m();
        serde_json::json!({
            "sim": {
                "name": self.scene.meta.simulation_name,
                "step": self.scene.meta.step,
                "scale_factor": self.scene.meta.scale_factor,
                "redshift": self.scene.meta.redshift,
                "cosmic_time_s": self.scene.meta.cosmic_time_s,
                "snapshot_payload_sha256": self.scene.meta.snapshot_payload_sha256,
                "config_sha256": self.scene.meta.config_sha256,
                "model_identity": {
                    "structure": self.scene.meta.model_identity.structure_model,
                    "galaxy": self.scene.meta.model_identity.galaxy_model,
                    "planetary": self.scene.meta.model_identity.planetary_model,
                },
                "mode": match self.sim {
                    Engine::ParticleOnly(_) => "particle_only",
                    Engine::Coupled(_) => "coupled_statistical_models",
                },
                "playing": self.playing,
                "advancement_status": self.advancement_status(),
                "epoch": self.scene.epoch,
                "target_z": self.campaign.map(|c| c.target_z),
                "campaign_taken": self.campaign.map(|c| c.taken),
                "campaign_budget": self.campaign.map(|c| c.max_steps),
                "queued_steps": self.queued_steps,
            },
            "camera": {
                "position_m": p,
                "position_cell": self.camera.position.cell.map(|cell| cell.to_string()),
                "position_offset_m": self.camera.position.offset_m,
                "yaw": self.camera.yaw,
                "pitch": self.camera.pitch,
                "speed_m": self.camera.speed_m,
                "speed_min_m": speed_lo,
                "speed_max_m": speed_hi,
                "fov_y_rad": self.camera.fov_y_rad,
            },
            "render": {
                "frames": self.info.frames,
                "lod_ns": self.info.lod_ns,
                "clear_ns": self.info.clear_ns,
                "projection_ns": self.info.projection_ns,
                "raster_ns": self.info.raster_ns,
                "encode_ns": self.info.encode_ns,
                "drawn": self.info.drawn,
                "width": self.render_size.0,
                "height": self.render_size.1,
                "backend": "browser_cpu_software_scene_renderer",
                "domain_visible": self.domain_visible,
            },
            "scene_sync": {
                "revision": self.scene.epoch,
                "retained_updates": self.scene_updates.len(),
                "retained_bytes": self.scene_update_bytes,
                "history_limit": MAX_SCENE_UPDATE_HISTORY,
                "byte_limit": MAX_SCENE_UPDATE_HISTORY_BYTES,
                "peak_updates": self.scene_update_peak_len,
                "peak_bytes": self.scene_update_peak_bytes,
            },
            "counts": self.scene.counts(),
            "selection": self.selection_json(),
            "error": match &self.last_error {
                Some(e) => serde_json::json!({
                    "kind": e.kind, "message": e.message,
                    "at_step": e.at_step, "at_tick": e.at_tick,
                }),
                None => serde_json::Value::Null,
            },
        })
    }

    fn selection_json(&self) -> serde_json::Value {
        match self.selection.as_ref() {
            Some(key) => self.resolve_record_json(key),
            None => serde_json::Value::Null,
        }
    }

    fn resolve_record_json(&self, key: &RecordKey) -> serde_json::Value {
        if let Some(o) = self
            .scene
            .placed
            .iter()
            .find(|o| RecordKey::of(&o.record) == *key)
        {
            return record_json(&o.record, true);
        }
        if let Some(u) = self
            .scene
            .unplaced
            .iter()
            .find(|u| RecordKey::of(&u.record) == *key)
        {
            return record_json(&u.record, false);
        }
        serde_json::Value::Null
    }

    /// Full record JSON for the object browser / inspector.
    #[must_use]
    /// Projects a placed record to screen-pixel coordinates using the same
    /// view transform as rendering and picking (Part IV §4F). Returns
    /// `[x_px, y_px, depth_m]` at `width_px × height_px`, or `None` when the
    /// record is unplaced/unknown or projects behind the camera.
    pub fn project_record(
        &self,
        category: &str,
        id: u64,
        width_px: f64,
        height_px: f64,
    ) -> Option<[f64; 3]> {
        let key = RecordKey {
            category: category.to_owned(),
            id,
        };
        let target = self
            .scene
            .placed
            .iter()
            .find(|o| RecordKey::of(&o.record) == key)?;
        cosmogenesis_viz::raster::project_to_screen(
            &self.view_transform(),
            &target.render.position,
            width_px,
            height_px,
        )
    }

    pub fn record_by_id(&self, category: &str, id: u64) -> serde_json::Value {
        self.resolve_record_json(&RecordKey {
            category: category.to_owned(),
            id,
        })
    }

    /// Browser listing: category → item summaries.
    #[must_use]
    pub fn browser_json(&self) -> serde_json::Value {
        use std::collections::BTreeMap;
        let mut placed: BTreeMap<String, Vec<serde_json::Value>> = BTreeMap::new();
        for o in &self.scene.placed {
            let k = crate::scene::category_label(o.record.id.category).to_owned();
            placed.entry(k).or_default().push(item_summary(&o.record));
        }
        let mut unplaced: BTreeMap<String, Vec<serde_json::Value>> = BTreeMap::new();
        for u in &self.scene.unplaced {
            let k = crate::scene::category_label(u.record.id.category).to_owned();
            unplaced.entry(k).or_default().push(item_summary(&u.record));
        }
        serde_json::json!({ "placed": placed, "unplaced": unplaced })
    }
}

/// Coupler model identity derived from the validated config (single source):
/// the tree mass-variance model is sourced from the validated cosmology plus
/// the declared primordial spectrum (Phase 1 milestone M-A2). Lattice
/// (`Demonstration`-class) chains carry no primordial spectrum; the
/// documented reference shape (`n_s = 0.965`, `σ₈ = 0.81`) applies there.
fn coupler_identity(cfg: &ValidatedUniverseConfig, ue: &UniverseEvolutionConfig) -> CouplerConfig {
    let (n_s, sigma8, no_wiggle) = match &cfg.initial_conditions {
        Some(InitialConditionsConfig::GaussianZeldovich3D {
            n_s,
            sigma_8,
            no_wiggle,
            ..
        }) => (*n_s, *sigma_8, *no_wiggle),
        _ => (
            CouplerConfig::default().n_s,
            CouplerConfig::default().sigma8,
            CouplerConfig::default().no_wiggle,
        ),
    };
    CouplerConfig {
        n_hosts: ue.n_hosts,
        base_seed: ue.base_seed,
        structure_interval: ue.structure_interval,
        galaxy_interval: ue.galaxy_interval,
        planets_interval: ue.planets_interval,
        n_s,
        sigma8,
        no_wiggle,
        omega_m: cfg.cosmology.omega_m().get(),
        omega_lambda: cfg.cosmology.omega_lambda().get(),
        ..CouplerConfig::default()
    }
}

fn restore_sim(
    from_snapshot: Option<&Path>,
    cfg: &ValidatedUniverseConfig,
    engine_cfg: cosmogenesis_engine::EngineConfig,
) -> Result<cosmogenesis_engine::simulation::Simulation, String> {
    match from_snapshot {
        Some(p) => {
            let env = cosmogenesis_storage::load_snapshot(p).map_err(|e| e.to_string())?;
            cosmogenesis_engine::simulation::Simulation::from_snapshot(&env, engine_cfg, true)
                .map_err(|e| e.to_string())
        }
        None => cosmogenesis_engine::simulation::Simulation::from_config(cfg, None)
            .map_err(|e| e.to_string()),
    }
}

#[cfg(test)]
#[path = "playback_tests.rs"]
mod playback_tests;

fn item_summary(r: &cosmogenesis_storage::observation::ObjectRecord) -> serde_json::Value {
    let main_prop = [
        ("mass_kg", "mass_kg"),
        ("mass_mearth", "mass_mearth"),
        ("stellar_mass_msun", "stellar_mass_msun"),
        ("formed_mass_msun", "formed_mass_msun"),
    ]
    .iter()
    .find_map(|(k, label)| {
        r.properties
            .get(*k)
            .map(|v| serde_json::json!({ *label: v }))
    })
    .unwrap_or(serde_json::Value::Null);
    serde_json::json!({
        "id": r.id.id,
        "name": r.name,
        "main_property": main_prop,
        "provenance": format!("{:?}", r.provenance),
    })
}

fn record_json(
    r: &cosmogenesis_storage::observation::ObjectRecord,
    navigable: bool,
) -> serde_json::Value {
    serde_json::json!({
        "id": { "category": crate::scene::category_label(r.id.category), "id": r.id.id },
        "name": r.name,
        "model": r.model,
        "provenance": format!("{:?}", r.provenance),
        "resolution": format!("{:?}", r.resolution),
        "spatial": {
            "status": format!("{:?}", r.spatial.status),
            "position_m": r.spatial.position_m,
        },
        "navigable": navigable,
        "properties": r.properties,
        "labels": r.labels,
        "parents": r.parents.iter().map(|p| serde_json::json!({
            "category": crate::scene::category_label(p.category), "id": p.id
        })).collect::<Vec<_>>(),
        "events": r.events.iter().map(|e| serde_json::json!({
            "event_id": e.event_id, "kind": e.kind
        })).collect::<Vec<_>>(),
    })
}

fn placeholder_export() -> ObservationExportV1 {
    ObservationExportV1 {
        schema_version: cosmogenesis_storage::OBSERVATION_EXPORT_SCHEMA_VERSION,
        simulation_name: "loading".to_owned(),
        config_sha256: "0".repeat(64),
        snapshot_payload_sha256: "0".repeat(64),
        step: 0,
        scale_factor: 1.0,
        redshift: 0.0,
        cosmic_time_s: None,
        cosmology: cosmogenesis_storage::observation::CosmologyIdentity {
            h0_km_s_mpc: 0.0,
            omega_m: 0.0,
            omega_lambda: 0.0,
            omega_k: 0.0,
        },
        model_identity: ModelIdentity::default(),
        objects: Vec::new(),
    }
}

#[cfg(test)]
mod path_a_app_tests {
    use super::*;
    use cosmogenesis_storage::{WritePolicy, load_snapshot};
    use cosmogenesis_structure::{HaloLineageV1, load_halo_catalog};
    use cosmogenesis_universe::{
        PARTICLE_DERIVED_PATHWAY, ParticleGalaxyHistoryV1, ParticleGalaxyState,
    };
    use std::fs;

    #[test]
    fn app_loads_persisted_path_a_and_attaches_current_sample_to_live_scene() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let data = root.join("runs/structure_resolution/planck16");
        let mut catalogs = Vec::new();
        for z in ["20", "10", "5", "2", "1", "0.5", "0"] {
            catalogs
                .push(load_halo_catalog(&data.join(format!("halos_z{z}_b02_min10.json"))).unwrap());
        }
        let lineage = HaloLineageV1::build(&catalogs).unwrap();
        let current_index = lineage
            .catalogs
            .iter()
            .position(|c| {
                c.snapshot_payload_sha256
                    == load_snapshot(&data.join("z0.json")).unwrap().payload_sha256
            })
            .expect("z0 catalog provenance");
        let states = lineage
            .snapshot_halos
            .iter()
            .filter(|h| h.catalog_index == current_index)
            .map(|h| {
                let epoch = &lineage.catalogs[h.catalog_index];
                ParticleGalaxyState {
                    galaxy_id: h.lineage_id,
                    host_lineage_id: h.lineage_id,
                    host_catalog_index: h.catalog_index,
                    host_halo_id: h.halo_id,
                    step: epoch.step,
                    scale_factor: epoch.scale_factor,
                    redshift: epoch.redshift,
                    cosmic_time_s: epoch.cosmic_time_s,
                    position_m: h.center_of_mass_m,
                    velocity_peculiar_m_s: h.bulk_peculiar_velocity_m_s,
                    host_mass_kg: h.mass_kg,
                    modeled_accreted_baryons_msun: 0.0,
                    model_state: "initialized_zero_baryon_model".to_owned(),
                    stellar_mass_msun: 0.0,
                    cold_gas_msun: 0.0,
                    hot_gas_msun: 0.0,
                    ejected_gas_msun: 0.0,
                    smbh_mass_msun: 0.0,
                    sfr_msun_yr: None,
                    pathway: PARTICLE_DERIVED_PATHWAY.into(),
                    position_provenance: "host_fof_mass_weighted_com_halo_tracking_approximation"
                        .into(),
                    motion_interpretation: "sampled host states only".into(),
                }
            })
            .collect();
        let mut history = ParticleGalaxyHistoryV1 {
            format_version: 1,
            source_lineage_sha256: lineage.lineage_sha256.clone(),
            states,
            history_sha256: String::new(),
        };
        history.seal().unwrap();
        let suffix = format!("{}-{}", std::process::id(), history.history_sha256);
        let lp = std::env::temp_dir().join(format!("m1-app-lineage-{suffix}.json"));
        let gp = std::env::temp_dir().join(format!("m1-app-galaxies-{suffix}.json"));
        lineage.save_atomic(&lp, WritePolicy::Overwrite).unwrap();
        history.save_atomic(&gp, WritePolicy::Overwrite).unwrap();
        let app = App::new_with_path_a(
            &root.join("configs/planck_lcdm_box.toml"),
            Some(&data.join("z0.json")),
            (640, 360),
            1.0e20,
            Some(&lp),
            Some(&gp),
        )
        .unwrap();
        assert!(
            app.scene.placed.iter().any(|o| o.record.id.category
                == cosmogenesis_storage::observation::ObjectCategory::Galaxy),
            "current Path A galaxies should be visible in the scene"
        );
        let trajectory =
            app.path_a_trajectory_json(cosmogenesis_universe::PATH_A_GALAXY_ID_BASE + 1);
        assert!(
            trajectory
                .get("states")
                .and_then(serde_json::Value::as_array)
                .is_some_and(|v| !v.is_empty())
        );
        assert_eq!(
            trajectory["interpolation"],
            "none; saved sampled states only"
        );
        let _ = fs::remove_file(lp);
        let _ = fs::remove_file(gp);
    }
}
