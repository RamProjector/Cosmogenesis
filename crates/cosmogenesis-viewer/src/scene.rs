//! Persistent scene representation (Stage C): the live view of one universe
//! state as the CPU renderer and the interaction layer see it.
//!
//! The scene is built **once** from the observation pipeline and then
//! *synced in place* when the simulation advances (directive §3): object
//! records update, new records appear, vanished records are removed, and an
//! epoch counter distinguishes the current state from prior states. Camera
//! movement never rebuilds the scene.

use cosmogenesis_storage::observation::{
    ObjectCategory, ObjectRecord, ObservationExportV1, PositionSource,
};
use cosmogenesis_viz::catalog::{CatalogObject, Geometry, RecordRef};
use cosmogenesis_viz::lod::ObservationLevel;
use cosmogenesis_viz::position::WorldPosition;

/// One placed scene object: the renderable view plus its full record.
#[derive(Debug, Clone, PartialEq)]
pub struct SceneObject {
    /// Render-level object (position, radius, geometry, source).
    pub render: CatalogObject,
    /// Full observation record (properties, provenance, parents, events).
    pub record: ObjectRecord,
}

/// One unplaced record (no defensible spatial anchor): inspectable, never
/// navigable to.
#[derive(Debug, Clone, PartialEq)]
pub struct UnplacedEntry {
    /// Full observation record.
    pub record: ObjectRecord,
    /// Why it has no position (label from the record, or the generic
    /// no-anchor reason).
    pub reason: String,
}

/// Simulation metadata shown in the information strip.
#[derive(Debug, Clone, PartialEq)]
pub struct SceneMeta {
    /// Universe/run name.
    pub simulation_name: String,
    /// Snapshot identity (`payload_sha256`).
    pub snapshot_payload_sha256: String,
    /// Configuration identity.
    pub config_sha256: String,
    /// Model identity strings (structure/galaxy/planetary).
    pub model_identity: cosmogenesis_storage::ModelIdentity,
    /// Simulation step of the scene state.
    pub step: u64,
    /// Scale factor a.
    pub scale_factor: f64,
    /// Redshift z.
    pub redshift: f64,
    /// Cosmic time in seconds (None when undefined).
    pub cosmic_time_s: Option<f64>,
}

/// The persistent scene. `epoch` increments on every simulation-driven sync;
/// camera and UI actions never touch it.
#[derive(Debug, Clone, PartialEq)]
pub struct SceneState {
    /// Placed objects (deterministic order = export order).
    pub placed: Vec<SceneObject>,
    /// Unplaced records grouped for the object browser.
    pub unplaced: Vec<UnplacedEntry>,
    /// Domain-boundary object (from snapshot metadata; toggled at render).
    pub domain: Option<CatalogObject>,
    /// Scene metadata.
    pub meta: SceneMeta,
    /// Simulation-state epoch (incremented by `sync`, never by camera).
    pub epoch: u64,
}

fn level_of(c: ObjectCategory) -> ObservationLevel {
    match c {
        ObjectCategory::MonteCarloHostHalo | ObjectCategory::Galaxy => ObservationLevel::Galaxy,
        ObjectCategory::StarFormationEpisode | ObjectCategory::StellarSystem => {
            ObservationLevel::StellarSystem
        }
        ObjectCategory::PlanetarySystem => ObservationLevel::PlanetarySystem,
        ObjectCategory::Planet => ObservationLevel::Planet,
        ObjectCategory::Particle => ObservationLevel::CosmicWeb,
        ObjectCategory::FofHalo => ObservationLevel::GalaxyCluster,
    }
}

fn source_of(c: ObjectCategory, id: u64) -> RecordRef {
    match c {
        ObjectCategory::Galaxy => RecordRef::Galaxy { id },
        ObjectCategory::StellarSystem | ObjectCategory::StarFormationEpisode => {
            RecordRef::StellarSystem { id }
        }
        ObjectCategory::PlanetarySystem => RecordRef::PlanetarySystem { id },
        ObjectCategory::Planet => RecordRef::Planet { id },
        ObjectCategory::MonteCarloHostHalo | ObjectCategory::FofHalo => RecordRef::Halo { id },
        ObjectCategory::Particle => RecordRef::Particle { index: id },
    }
}

fn place(record: &ObjectRecord) -> Option<CatalogObject> {
    let pos = record.spatial.position_m?;
    if record.spatial.status == PositionSource::Unplaced {
        return None;
    }
    let radius_m = record
        .properties
        .get("virial_radius_proxy_proper_m")
        .copied()
        .unwrap_or(0.0);
    Some(CatalogObject {
        level: level_of(record.id.category),
        position: WorldPosition::from_meters(pos).ok()?,
        radius_m,
        geometry: Geometry::Celestial,
        source: source_of(record.id.category, record.id.id),
    })
}

impl SceneState {
    /// Builds the scene from one observation export plus optional domain
    /// metadata (`(half_extent_m, center_m)` from the snapshot box).
    #[must_use]
    pub fn from_export(export: &ObservationExportV1, domain: Option<(f64, [f64; 3])>) -> Self {
        let mut s = Self {
            placed: Vec::new(),
            unplaced: Vec::new(),
            domain: None,
            meta: SceneMeta {
                simulation_name: export.simulation_name.clone(),
                snapshot_payload_sha256: export.snapshot_payload_sha256.clone(),
                config_sha256: export.config_sha256.clone(),
                model_identity: export.model_identity.clone(),
                step: export.step,
                scale_factor: export.scale_factor,
                redshift: export.redshift,
                cosmic_time_s: export.cosmic_time_s,
            },
            epoch: 0,
        };
        if let Some((half_extent_m, center)) = domain {
            s.domain = Some(CatalogObject {
                level: ObservationLevel::Universe,
                position: WorldPosition::from_meters(center)
                    .unwrap_or_else(|_| WorldPosition::origin()),
                radius_m: 0.0,
                geometry: Geometry::DomainBoundary { half_extent_m },
                source: RecordRef::Background,
            });
        }
        s.sync(export);
        s
    }

    /// Syncs the scene with a newer observation export (the live simulation
    /// state).
    ///
    /// Design (Stage D §12): the collection is **rebuilt completely** from
    /// the export and the previous vectors are replaced. This is intentional
    /// and documented — measured rebuilding cost at current scale (≤ ~10⁴
    /// records) is negligible, and correctness does not depend on vector
    /// positions: every record carries the stable identity `(category, id)`
    /// ([`crate::app::RecordKey`]), and selection is stored and re-resolved
    /// against that identity, so export ordering or replacement can never
    /// silently change which record is selected. Records present in the new
    /// export appear; records absent from it vanish (including halos no
    /// longer detected). The camera and UI are untouched; `epoch` advances
    /// so historical and current states remain distinguishable.
    pub fn sync(&mut self, export: &ObservationExportV1) {
        let mut placed = Vec::new();
        let mut unplaced = Vec::new();
        for record in &export.objects {
            match place(record) {
                Some(render) => placed.push(SceneObject {
                    render,
                    record: record.clone(),
                }),
                None => unplaced.push(UnplacedEntry {
                    reason: record
                        .labels
                        .get("spatial_note")
                        .cloned()
                        .unwrap_or_else(|| "no_defensible_anchor".to_owned()),
                    record: record.clone(),
                }),
            }
        }
        self.placed = placed;
        self.unplaced = unplaced;
        self.meta.simulation_name = export.simulation_name.clone();
        self.meta.step = export.step;
        self.meta.scale_factor = export.scale_factor;
        self.meta.redshift = export.redshift;
        self.meta.cosmic_time_s = export.cosmic_time_s;
        self.meta.snapshot_payload_sha256 = export.snapshot_payload_sha256.clone();
        self.meta.config_sha256 = export.config_sha256.clone();
        self.meta.model_identity = export.model_identity.clone();
        self.epoch = self.epoch.wrapping_add(1);
    }

    /// Renders the catalog view of the placed objects (plus domain when
    /// `domain_visible`) for the CPU rasterizer.
    #[must_use]
    pub fn to_catalog(
        &self,
        domain_visible: bool,
    ) -> cosmogenesis_viz::catalog::ObservationCatalog {
        let mut objects: Vec<CatalogObject> =
            self.placed.iter().map(|o| o.render.clone()).collect();
        if domain_visible {
            if let Some(d) = &self.domain {
                objects.push(d.clone());
            }
        }
        cosmogenesis_viz::catalog::ObservationCatalog { objects }
    }

    /// Counts by category for the object browser (placed + unplaced).
    #[must_use]
    pub fn counts(&self) -> serde_json::Map<String, serde_json::Value> {
        use std::collections::BTreeMap;
        let mut placed_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        let mut unplaced_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        for o in &self.placed {
            *placed_counts
                .entry(category_label(o.record.id.category))
                .or_insert(0) += 1;
        }
        for u in &self.unplaced {
            *unplaced_counts
                .entry(category_label(u.record.id.category))
                .or_insert(0) += 1;
        }
        let mut m = serde_json::Map::new();
        for (k, v) in placed_counts {
            m.insert(format!("placed_{k}"), serde_json::json!(v));
        }
        for (k, v) in unplaced_counts {
            m.insert(format!("unplaced_{k}"), serde_json::json!(v));
        }
        m
    }
}

/// Stable snake_case category label.
#[must_use]
pub fn category_label(c: ObjectCategory) -> &'static str {
    match c {
        ObjectCategory::Particle => "particle",
        ObjectCategory::FofHalo => "fof_halo",
        ObjectCategory::MonteCarloHostHalo => "monte_carlo_host_halo",
        ObjectCategory::Galaxy => "galaxy",
        ObjectCategory::StarFormationEpisode => "star_formation_episode",
        ObjectCategory::StellarSystem => "stellar_system",
        ObjectCategory::PlanetarySystem => "planetary_system",
        ObjectCategory::Planet => "planet",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmogenesis_storage::observation::{
        CosmologyIdentity, ModelIdentity, ObjectId, ObjectRecord, ObservationExportV1,
        PositionSource, ProvenanceClass, ResolutionClass, SpatialInfo,
    };

    fn export(name: &str, step: u64) -> ObservationExportV1 {
        ObservationExportV1 {
            schema_version: cosmogenesis_storage::OBSERVATION_EXPORT_SCHEMA_VERSION,
            simulation_name: name.to_owned(),
            config_sha256: "a".repeat(64),
            snapshot_payload_sha256: "b".repeat(64),
            step,
            scale_factor: 1.0,
            redshift: 0.0,
            cosmic_time_s: None,
            cosmology: CosmologyIdentity {
                h0_km_s_mpc: 67.4,
                omega_m: 0.315,
                omega_lambda: 0.685,
                omega_k: 0.0,
            },
            model_identity: ModelIdentity::default(),
            objects: vec![ObjectRecord {
                id: ObjectId {
                    category: ObjectCategory::Particle,
                    id: 7,
                },
                name: String::new(),
                model: String::new(),
                provenance: ProvenanceClass::DirectlyCalculated,
                resolution: ResolutionClass::ParticleResolved,
                spatial: SpatialInfo {
                    status: PositionSource::SnapshotParticle,
                    position_m: Some([1.0e22, 2.0e22, 3.0e22]),
                },
                parents: Vec::new(),
                events: Vec::new(),
                properties: Default::default(),
                labels: Default::default(),
            }],
        }
    }

    /// Regression (Part IV §4D): `sync` must replace the `loading`
    /// placeholder simulation name with the actual configured/export name —
    /// `App::new` builds the scene from `placeholder_export()` ("loading")
    /// and later synchronizes with the real export.
    #[test]
    fn sync_replaces_loading_placeholder_with_actual_simulation_name() {
        let placeholder = ObservationExportV1 {
            simulation_name: "loading".to_owned(),
            ..export("loading", 0)
        };
        let mut scene = SceneState::from_export(&placeholder, None);
        assert_eq!(scene.meta.simulation_name, "loading");
        let e0 = scene.epoch;
        let real = export("planck_lcdm_16_100mpc", 201);
        scene.sync(&real);
        assert_eq!(scene.meta.simulation_name, "planck_lcdm_16_100mpc");
        assert_eq!(scene.meta.step, 201);
        assert_eq!(scene.epoch, e0 + 1);
    }

    #[test]
    fn path_a_central_is_separately_identifiable_and_placed_at_recorded_host_state() {
        let mut e = export("path-a", 7);
        e.objects.push(ObjectRecord {
            id: ObjectId {
                category: ObjectCategory::Galaxy,
                id: cosmogenesis_universe::PATH_A_GALAXY_ID_BASE,
            },
            name: "path_a_central".into(),
            model: "particle_derived_fof_lineage_semianalytic".into(),
            provenance: ProvenanceClass::ModelDerived,
            resolution: ResolutionClass::UnresolvedModel,
            spatial: SpatialInfo::placed(
                PositionSource::HaloTrackingApproximation,
                [4.0e22, 5.0e22, 6.0e22],
            )
            .unwrap(),
            parents: vec![],
            events: vec![],
            properties: Default::default(),
            labels: [(
                "pathway".to_owned(),
                "particle_derived_fof_lineage_semianalytic".to_owned(),
            )]
            .into(),
        });
        let scene = SceneState::from_export(&e, None);
        let galaxy = scene
            .placed
            .iter()
            .find(|o| o.record.id.category == ObjectCategory::Galaxy)
            .unwrap();
        assert_eq!(
            galaxy.record.id.id,
            cosmogenesis_universe::PATH_A_GALAXY_ID_BASE
        );
        assert_eq!(
            galaxy.record.spatial.status,
            PositionSource::HaloTrackingApproximation
        );
        assert_eq!(
            galaxy.render.source,
            RecordRef::Galaxy {
                id: cosmogenesis_universe::PATH_A_GALAXY_ID_BASE
            }
        );
    }

    /// The name tracks every later export, matching `from_export` behavior.
    #[test]
    fn sync_keeps_simulation_name_current_across_epochs() {
        let mut scene = SceneState::from_export(&export("first", 0), None);
        assert_eq!(scene.meta.simulation_name, "first");
        scene.sync(&export("second", 10));
        assert_eq!(scene.meta.simulation_name, "second");
        assert_eq!(scene.meta.step, 10);
    }
}
