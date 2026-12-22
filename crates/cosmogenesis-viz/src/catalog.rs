//! Observation catalog: the 1:1 source-truth layer between simulation
//! records and rendering (CORE_REQUIREMENTS §4, D2.6/D2.8; Phase 10 gate).
//!
//! Every [`CatalogObject`] carries the exact [`RecordRef`] it was built
//! from — a real record in a loaded snapshot file (background state,
//! particle, FoF halo) or in the extended history records (galaxy, stellar
//! system, statistical star view, planet). Nothing is invented: the
//! renderer may *omit* objects (LOD), but every drawn object resolves to
//! one source record (criterion 10).
//!
//! Statistical star views follow D2.8: a deterministic seeded synthesis of
//! computed aggregate state (`StarSynthesis`) that is a *view* of real
//! formed-mass records and never new state.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::vec3::Vec3;
use cosmogenesis_storage::SnapshotEnvelopeV1;
use cosmogenesis_structure::catalog::{FofParams, HaloCatalogV1};
use cosmogenesis_structure::fof::find_halos_in_snapshot;

use crate::lod::ObservationLevel;
use crate::position::WorldPosition;

/// Provenance of a catalog object: the exact source record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RecordRef {
    /// Snapshot background record (metadata + cosmology + state).
    Background,
    /// Snapshot particle at `index` in the canonical particle set.
    Particle {
        /// Particle index in the snapshot's SoA arrays.
        index: u64,
    },
    /// Friends-of-Friends halo catalog record.
    Halo {
        /// Deterministic halo catalog identifier.
        id: u64,
    },
    /// Semi-analytic galaxy record (extended history).
    Galaxy {
        /// Galaxy identifier.
        id: u64,
    },
    /// Stellar-system host record (extended history).
    StellarSystem {
        /// System identifier.
        id: u64,
    },
    /// Planetary-system record (orbits/belts scale; extended history).
    PlanetarySystem {
        /// Planetary-system identifier.
        id: u64,
    },
    /// Statistical star view of a [`StarSynthesis`] aggregate record.
    StarView {
        /// Synthesis record identifier this view belongs to.
        synthesis_id: u64,
        /// Deterministic view index within the synthesis.
        index: u64,
    },
    /// Planet record (extended history).
    Planet {
        /// Planet identifier.
        id: u64,
    },
}

/// Render geometry class of a catalog object (Stage B §6: the simulation
/// domain is metadata about the domain, never a celestial body).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Geometry {
    /// Point/radius celestial body (filled circle in the SVG backend).
    Celestial,
    /// The simulation-domain boundary: rendered as a wireframe box at the
    /// Universe level only, never as a filled circle over the universe.
    DomainBoundary {
        /// Half the box extent in meters, in the snapshot's stored
        /// coordinate space (0.0 when the box size is unknown).
        half_extent_m: f64,
    },
}

/// One observable object with its source record.
#[derive(Debug, Clone, PartialEq)]
pub struct CatalogObject {
    /// Observation level this object represents.
    pub level: ObservationLevel,
    /// World position (view placement; documented per level).
    pub position: WorldPosition,
    /// Physical radius in meters (0.0 for point records and domain
    /// boundaries).
    pub radius_m: f64,
    /// Render geometry class (celestial body vs domain boundary).
    pub geometry: Geometry,
    /// Exact source record.
    pub source: RecordRef,
}

/// Galaxy record (real semi-analytic result).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GalaxyRecord {
    /// Galaxy identifier.
    pub id: u64,
    /// Position in meters (host halo center of mass).
    pub position_m: [f64; 3],
    /// Physical radius in meters.
    pub radius_m: f64,
}

/// Stellar-system host record (sampled planetary-system host).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StellarSystemRecord {
    /// System identifier.
    pub id: u64,
    /// Position in meters.
    pub position_m: [f64; 3],
    /// Physical radius in meters.
    pub radius_m: f64,
}

/// Aggregate star-formation record that statistical views synthesize
/// (D2.8: computed aggregate state; views never add state).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StarSynthesis {
    /// Synthesis record identifier.
    pub id: u64,
    /// Galaxy whose formed mass this synthesizes.
    pub galaxy_id: u64,
    /// Total formed stellar mass (solar masses) — the real aggregate.
    pub formed_mass_msun: f64,
    /// Number of deterministic star views synthesized from the aggregate.
    pub view_count: u32,
}

/// One statistical star view (deterministic seeded synthesis).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StarViewRecord {
    /// Synthesis record identifier.
    pub synthesis_id: u64,
    /// View index within the synthesis.
    pub index: u64,
    /// Position in meters (documented seeded placement within the host).
    pub position_m: [f64; 3],
    /// Radius in meters.
    pub radius_m: f64,
}

/// Planetary-system record (orbits/belts scale of a host).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanetarySystemRecord {
    /// System identifier.
    pub id: u64,
    /// Host stellar-system identifier.
    pub host_system_id: u64,
    /// Position in meters.
    pub position_m: [f64; 3],
    /// Physical radius in meters (system extent).
    pub radius_m: f64,
}

/// Planet record (real formation outcome).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanetRecord {
    /// Planet identifier.
    pub id: u64,
    /// Host system identifier.
    pub host_system_id: u64,
    /// Semimajor axis in meters (orbital radius).
    pub semi_major_axis_m: f64,
    /// Physical radius in meters.
    pub radius_m: f64,
}

/// Why a record has no defensible spatial anchor (Stage B §3/§9).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnplacedReason {
    /// The model produces no spatial information for this record (see
    /// `docs/RESEARCH.md` §1).
    NoDefensibleAnchor,
    /// The host system itself is unplaced, so no orbital anchor exists.
    HostUnplaced,
    /// Individual outcomes were not preserved before Stage B.
    PreStageBCheckpoint,
}

/// A record with no defensible spatial anchor: listed for the object
/// browser and statistical panels, never placed at an invented location.
#[derive(Debug, Clone, PartialEq)]
pub struct UnplacedRecord {
    /// Object category (Monte-Carlo host halos stay distinct from FoF
    /// halos; this is the export's identity, not a render source).
    pub category: cosmogenesis_storage::observation::ObjectCategory,
    /// Identifier within the category.
    pub id: u64,
    /// Observation level this record represents.
    pub level: ObservationLevel,
    /// Why it is unplaced.
    pub reason: UnplacedReason,
    /// Physical properties for statistics panels (deterministic order).
    pub properties: Vec<(String, f64)>,
    /// Text labels (pathway, model provenance notes).
    pub labels: Vec<(String, String)>,
}

/// Extended history records for levels 4–8 (galaxies → planets).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ExtendedCatalog {
    /// Galaxy records.
    pub galaxies: Vec<GalaxyRecord>,
    /// Stellar-system host records.
    pub stellar_systems: Vec<StellarSystemRecord>,
    /// Planetary-system records (orbits/belts scale).
    pub planetary_systems: Vec<PlanetarySystemRecord>,
    /// Star synthesis aggregates (D2.8).
    pub syntheses: Vec<StarSynthesis>,
    /// Statistical star views (must reference a synthesis).
    pub star_views: Vec<StarViewRecord>,
    /// Planet records (must reference a host system).
    pub planets: Vec<PlanetRecord>,
    /// Spatially unplaced records (no invented coordinates, ever).
    pub unplaced: Vec<UnplacedRecord>,
}

impl ExtendedCatalog {
    /// Builds the extended catalog of a real observation export: records
    /// without a defensible spatial anchor become [`UnplacedRecord`]s and
    /// are NEVER given invented positions. Placed extended records (none in
    /// Stage B's model outputs) would populate the positioned vectors.
    #[must_use]
    pub fn from_observation(export: &cosmogenesis_storage::ObservationExportV1) -> Self {
        use cosmogenesis_storage::observation::{ObjectCategory, PositionSource};
        let level_of = |c: ObjectCategory| match c {
            ObjectCategory::MonteCarloHostHalo | ObjectCategory::Galaxy => ObservationLevel::Galaxy,
            ObjectCategory::StarFormationEpisode | ObjectCategory::StellarSystem => {
                ObservationLevel::StellarSystem
            }
            ObjectCategory::PlanetarySystem => ObservationLevel::PlanetarySystem,
            ObjectCategory::Planet => ObservationLevel::Planet,
            ObjectCategory::Particle => ObservationLevel::CosmicWeb,
            ObjectCategory::FofHalo => ObservationLevel::GalaxyCluster,
        };
        let mut unplaced = Vec::new();
        for o in &export.objects {
            // Placed records are built by `from_snapshot`; this constructor
            // handles the model records, which Stage B leaves unplaced.
            if o.spatial.status != PositionSource::Unplaced {
                continue;
            }
            let reason = if o.labels.contains_key("individual_outcomes") {
                UnplacedReason::PreStageBCheckpoint
            } else if o.labels.contains_key("spatial_note")
                && o.labels["spatial_note"].contains("host_unplaced")
            {
                UnplacedReason::HostUnplaced
            } else {
                UnplacedReason::NoDefensibleAnchor
            };
            unplaced.push(UnplacedRecord {
                category: o.id.category,
                id: o.id.id,
                level: level_of(o.id.category),
                reason,
                properties: o.properties.iter().map(|(k, v)| (k.clone(), *v)).collect(),
                labels: o
                    .labels
                    .iter()
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect(),
            });
        }
        Self {
            unplaced,
            ..Self::default()
        }
    }

    /// Deterministic footer notes for the renderer: one line per unplaced
    /// record, naming its identity and reason (never an invented position).
    #[must_use]
    pub fn unplaced_notes(&self) -> Vec<String> {
        use cosmogenesis_storage::observation::ObjectCategory;
        let reason_label = |r: UnplacedReason| match r {
            UnplacedReason::NoDefensibleAnchor => "no_defensible_anchor",
            UnplacedReason::HostUnplaced => "host_unplaced",
            UnplacedReason::PreStageBCheckpoint => "pre_stage_b_checkpoint",
        };
        let category_label = |c: cosmogenesis_storage::observation::ObjectCategory| match c {
            ObjectCategory::Particle => "particle",
            ObjectCategory::FofHalo => "fof_halo",
            ObjectCategory::MonteCarloHostHalo => "monte_carlo_host_halo",
            ObjectCategory::Galaxy => "galaxy",
            ObjectCategory::StarFormationEpisode => "star_formation_episode",
            ObjectCategory::StellarSystem => "stellar_system",
            ObjectCategory::PlanetarySystem => "planetary_system",
            ObjectCategory::Planet => "planet",
        };
        self.unplaced
            .iter()
            .map(|u| {
                format!(
                    "unresolved: {}:{} ({})",
                    category_label(u.category),
                    u.id,
                    reason_label(u.reason)
                )
            })
            .collect()
    }
}

/// The read-only observation catalog: all observable records of one loaded
/// universe state, each with its source.
#[derive(Debug, Clone, PartialEq)]
pub struct ObservationCatalog {
    /// Objects in canonical order (`(level, source)`).
    pub objects: Vec<CatalogObject>,
}

impl ObservationCatalog {
    /// Builds the snapshot-derived catalog (levels 1–3): one background
    /// record, every snapshot particle, and every FoF halo of the loaded
    /// envelope. Every object maps 1:1 to a record in the snapshot file.
    ///
    /// # Errors
    ///
    /// Propagates snapshot validation and FoF errors; refuses snapshots
    /// with zero particles (nothing observable).
    pub fn from_snapshot(
        envelope: &SnapshotEnvelopeV1,
        fof: &FofParams,
    ) -> Result<Self, cosmogenesis_structure::errors::StructureError> {
        let halos: HaloCatalogV1 = find_halos_in_snapshot(envelope, fof)?;
        let mut objects = Vec::new();
        let state = &envelope.payload.state;
        // The simulation domain is NOT a celestial object (Stage B §6): it
        // is domain metadata rendered as a wireframe at the Universe level,
        // with `radius_m = 0` — never a filled circle covering the
        // universe. Half extent and center are in the snapshot's stored
        // coordinate space (ComovingPeriodic: `positions_m` and `box_size_m`
        // are both comoving meters; `from_space` is the only converter).
        let half_extent_m = state.box_size_m.unwrap_or(0.0) / 2.0;
        objects.push(CatalogObject {
            level: ObservationLevel::Universe,
            position: world_position_of_arr([half_extent_m, half_extent_m, half_extent_m])
                .map_err(|e| {
                    cosmogenesis_structure::errors::StructureError::InvalidData(e.to_string())
                })?,
            radius_m: 0.0,
            geometry: Geometry::DomainBoundary { half_extent_m },
            source: RecordRef::Background,
        });
        let particles = &envelope.payload.particles;
        for (i, p) in particles.positions_m.iter().enumerate() {
            objects.push(CatalogObject {
                level: ObservationLevel::CosmicWeb,
                position: world_position_of(*p)?,
                radius_m: 0.0,
                geometry: Geometry::Celestial,
                source: RecordRef::Particle { index: i as u64 },
            });
        }
        for h in &halos.payload.halos {
            objects.push(CatalogObject {
                level: ObservationLevel::GalaxyCluster,
                position: world_position_of(h.center_of_mass_m)?,
                radius_m: h.virial_radius_proxy_proper_m.unwrap_or(0.0),
                geometry: Geometry::Celestial,
                source: RecordRef::Halo { id: h.id.get() },
            });
        }
        Ok(Self { objects })
    }

    /// Appends the extended history records (levels 4–8). Planet positions
    /// use the documented orbital-frame anchor: host position +
    /// (`semi_major_axis_m`, 0, 0) — the true anomaly is not part of the
    /// record and is never invented. Star views must reference an existing
    /// synthesis; planets must reference an existing host system.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] on dangling references.
    pub fn extend(&mut self, ext: &ExtendedCatalog) -> Result<(), CoreError> {
        for g in &ext.galaxies {
            self.objects.push(CatalogObject {
                level: ObservationLevel::Galaxy,
                position: world_position_of_arr(g.position_m)?,
                radius_m: g.radius_m,
                geometry: Geometry::Celestial,
                source: RecordRef::Galaxy { id: g.id },
            });
        }
        for s in &ext.stellar_systems {
            self.objects.push(CatalogObject {
                level: ObservationLevel::StellarSystem,
                position: world_position_of_arr(s.position_m)?,
                radius_m: s.radius_m,
                geometry: Geometry::Celestial,
                source: RecordRef::StellarSystem { id: s.id },
            });
        }
        for ps in &ext.planetary_systems {
            if !ext
                .stellar_systems
                .iter()
                .any(|s| s.id == ps.host_system_id)
            {
                return Err(CoreError::OutOfRange {
                    quantity: "planetary system host_system_id",
                    constraint: "must reference an existing host system record",
                    value: ps.host_system_id as f64,
                });
            }
            self.objects.push(CatalogObject {
                level: ObservationLevel::PlanetarySystem,
                position: world_position_of_arr(ps.position_m)?,
                radius_m: ps.radius_m,
                geometry: Geometry::Celestial,
                source: RecordRef::PlanetarySystem { id: ps.id },
            });
        }
        for v in &ext.star_views {
            if !ext.syntheses.iter().any(|s| s.id == v.synthesis_id) {
                return Err(CoreError::OutOfRange {
                    quantity: "star view synthesis_id",
                    constraint: "must reference an existing synthesis record",
                    value: v.synthesis_id as f64,
                });
            }
            self.objects.push(CatalogObject {
                level: ObservationLevel::Star,
                position: world_position_of_arr(v.position_m)?,
                radius_m: v.radius_m,
                geometry: Geometry::Celestial,
                source: RecordRef::StarView {
                    synthesis_id: v.synthesis_id,
                    index: v.index,
                },
            });
        }
        for p in &ext.planets {
            let host = ext
                .stellar_systems
                .iter()
                .find(|s| s.id == p.host_system_id)
                .ok_or(CoreError::OutOfRange {
                    quantity: "planet host_system_id",
                    constraint: "must reference an existing host system record",
                    value: p.host_system_id as f64,
                })?;
            let anchor = [
                host.position_m[0] + p.semi_major_axis_m,
                host.position_m[1],
                host.position_m[2],
            ];
            self.objects.push(CatalogObject {
                level: ObservationLevel::Planet,
                position: world_position_of_arr(anchor)?,
                radius_m: p.radius_m,
                geometry: Geometry::Celestial,
                source: RecordRef::Planet { id: p.id },
            });
        }
        self.objects
            .sort_by(|a, b| a.level.cmp(&b.level).then(a.source.cmp(&b.source)));
        Ok(())
    }

    /// Counts objects per level (diagnostics).
    #[must_use]
    pub fn count_at_level(&self, level: ObservationLevel) -> usize {
        self.objects.iter().filter(|o| o.level == level).count()
    }
}

fn world_position_of(
    p: Vec3,
) -> Result<WorldPosition, cosmogenesis_structure::errors::StructureError> {
    world_position_of_arr(p.to_array())
        .map_err(|e| cosmogenesis_structure::errors::StructureError::InvalidData(e.to_string()))
}

fn world_position_of_arr(p_m: [f64; 3]) -> Result<WorldPosition, CoreError> {
    WorldPosition::from_meters(p_m)
}
