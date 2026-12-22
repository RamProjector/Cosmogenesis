//! Read-only observation export contract (Stage B): the versioned,
//! deterministic data format that represents the observable state of a
//! running or restored universe.
//!
//! This module is pure data: it never mutates simulation state and holds no
//! reference to any renderer. Numerical simulation state stays in the
//! snapshot/operator layers; this is the *observation formatting* layer that
//! both the export pipeline (`cosmogenesis-universe`) and the renderer
//! (`cosmogenesis-viz`) agree on.
//!
//! Scientific-integrity rules encoded here:
//! - every object has a stable `(category, id)` identity and explicit
//!   provenance (`ProvenanceClass`) and resolution (`ResolutionClass`);
//! - a spatial position is accompanied by its `PositionSource`; objects
//!   without a defensible anchor are `PositionSource::Unplaced` and MUST NOT
//!   carry a position (validation refuses the combination);
//! - [`ObservationExportV1::validate`] refuses duplicate identities, dangling
//!   parent references, non-finite property values, malformed digests, and
//!   inconsistent snapshot identity fields.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::errors::StorageError;

/// Current observation-export schema version.
pub const OBSERVATION_EXPORT_SCHEMA_VERSION: u32 = 1;

/// Errors produced while validating or parsing an observation export.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ObservationError {
    /// A validation rule was violated (message names the rule and object).
    #[error("invalid observation export: {0}")]
    Invalid(String),
    /// The document's schema version is not supported.
    #[error("unsupported observation export schema_version {found} (supported: {expected})")]
    UnsupportedSchemaVersion {
        /// Version found in the document.
        found: u32,
        /// Highest supported version.
        expected: u32,
    },
    /// JSON parsing failed.
    #[error("observation export parse error: {0}")]
    Parse(String),
}

impl From<ObservationError> for StorageError {
    fn from(e: ObservationError) -> Self {
        StorageError::InvalidObservation(e.to_string())
    }
}

/// Provenance class of an observation record (directive §9 status values).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProvenanceClass {
    /// Directly calculated by the numerical engine (particle state, forces,
    /// diagnostics computed from the integration).
    DirectlyCalculated,
    /// Produced by a documented physical model over simulation state or
    /// model state (semi-analytic galaxies, Monte-Carlo merger trees).
    ModelDerived,
    /// Statistically synthesized view of computed aggregate state (never new
    /// physics state).
    StatisticallySynthesized,
    /// Explicit representative sampling choice (e.g. the documented `1 M☉`
    /// ZAMS planetary-host sample), not a measurement.
    Estimated,
    /// The property/record source is not available in this export.
    Unavailable,
}

/// Resolution/approximation classification of a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResolutionClass {
    /// Resolved at the particle level of the simulation.
    ParticleResolved,
    /// Computed aggregate derived from resolved state (e.g. FoF halo
    /// catalog), with a documented algorithm.
    DerivedAggregate,
    /// Model object with no particle-level counterpart (unresolved
    /// statistically — e.g. Monte-Carlo tree host halos).
    UnresolvedModel,
    /// Explicit representative sample standing in for an unresolved
    /// population.
    RepresentativeSample,
}

/// Object categories in the observation export. Monte-Carlo host halos and
/// particle-derived FoF halos are distinct categories and are never merged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ObjectCategory {
    /// Snapshot particle.
    Particle,
    /// Friends-of-Friends halo detected in the particle data.
    FofHalo,
    /// Monte-Carlo EPS merger-tree host halo (model object, no particle
    /// counterpart, no position).
    MonteCarloHostHalo,
    /// Semi-analytic galaxy record.
    Galaxy,
    /// One recorded star-formation episode (event-log record).
    StarFormationEpisode,
    /// Sampled stellar host of a planetary system (representative `1 M☉`
    /// ZAMS sample).
    StellarSystem,
    /// Sampled planetary system (orbits/belts scale).
    PlanetarySystem,
    /// Individual calculated planet outcome.
    Planet,
}

/// Stable object identifier: category-scoped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ObjectId {
    /// Object category.
    pub category: ObjectCategory,
    /// Identifier within the category (stable across checkpoint/restore).
    pub id: u64,
}

/// Source of a spatial position (or its absence).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PositionSource {
    /// Position read from the snapshot particle array (canonical SI meters).
    SnapshotParticle,
    /// FoF halo center of mass computed from member particles.
    FofCenterOfMass,
    /// Central-galaxy position following a sampled FoF halo center of mass; approximation, not a resolved baryonic center.
    HaloTrackingApproximation,
    /// Documented orbital-frame anchor of a planet around its host system
    /// (`host + (a, 0, 0)`; the true anomaly is never invented).
    HostOrbitalAnchor,
    /// No defensible spatial anchor exists (see `docs/RESEARCH.md` §1).
    /// The record must carry NO position.
    Unplaced,
}

/// Spatial information of one record.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpatialInfo {
    /// Position source (or [`PositionSource::Unplaced`]).
    pub status: PositionSource,
    /// Position in SI meters when and only when `status` is not `Unplaced`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub position_m: Option<[f64; 3]>,
}

impl SpatialInfo {
    /// An unplaced record (no position).
    #[must_use]
    pub const fn unplaced() -> Self {
        Self {
            status: PositionSource::Unplaced,
            position_m: None,
        }
    }

    /// A placed record (position + source).
    ///
    /// # Errors
    ///
    /// [`ObservationError::Invalid`] when the position is non-finite.
    pub fn placed(status: PositionSource, position_m: [f64; 3]) -> Result<Self, ObservationError> {
        if status == PositionSource::Unplaced {
            return Err(ObservationError::Invalid(
                "placed() requires a non-Unplaced position source".to_owned(),
            ));
        }
        if position_m.iter().any(|v| !v.is_finite()) {
            return Err(ObservationError::Invalid(format!(
                "non-finite position for source {status:?}"
            )));
        }
        Ok(Self {
            status,
            position_m: Some(position_m),
        })
    }
}

/// Causal reference to a recorded history event.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EventRef {
    /// History event identifier (dense `0..n` in the checkpointed history).
    pub event_id: u64,
    /// Event kind (stable snake_case name).
    pub kind: String,
}

/// One observable object record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ObjectRecord {
    /// Stable identity.
    pub id: ObjectId,
    /// Human-readable name (may be empty).
    pub name: String,
    /// Model identity string responsible for this record
    /// (e.g. `monte_carlo_eps_merger_tree`); empty for direct calculations.
    pub model: String,
    /// Provenance class (directive §9).
    pub provenance: ProvenanceClass,
    /// Resolution/approximation class (directive §2/§9).
    pub resolution: ResolutionClass,
    /// Spatial information and its source.
    pub spatial: SpatialInfo,
    /// Parent object identities (host galaxy, host system, merger parents,
    /// source star-formation episode...). Every parent must exist in the
    /// export (validation).
    pub parents: Vec<ObjectId>,
    /// Causal event references (real event ids from the history log).
    pub events: Vec<EventRef>,
    /// Available physical properties (deterministic key order; finite
    /// values only).
    pub properties: BTreeMap<String, f64>,
    /// Text labels (e.g. formation pathway, status notes).
    pub labels: BTreeMap<String, String>,
}

/// Cosmological identity carried by every export (single model source).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CosmologyIdentity {
    /// `H₀` in km s⁻¹ Mpc⁻¹.
    pub h0_km_s_mpc: f64,
    /// Matter density parameter Ω_m.
    pub omega_m: f64,
    /// Dark-energy density parameter Ω_Λ.
    pub omega_lambda: f64,
    /// Curvature density parameter Ω_k.
    pub omega_k: f64,
}

/// Explicit evolution-model identity (the validated `[universe_evolution]`
/// strings; empty strings mean "not configured / not applicable" — the
/// [`Default`] is the identity of a non-coupled snapshot).
#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct ModelIdentity {
    /// Structure-formation model identity.
    pub structure_model: String,
    /// Galaxy-evolution model identity.
    pub galaxy_model: String,
    /// Planetary-formation model identity.
    pub planetary_model: String,
}

/// Versioned, read-only observation export of one universe state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ObservationExportV1 {
    /// Schema version ([`OBSERVATION_EXPORT_SCHEMA_VERSION`]).
    pub schema_version: u32,
    /// Universe/run name (simulation identifier).
    pub simulation_name: String,
    /// Configuration identity: lowercase hex SHA-256 of the canonical config.
    pub config_sha256: String,
    /// Snapshot identity: `payload_sha256` of the exported snapshot.
    pub snapshot_payload_sha256: String,
    /// Simulation step at export.
    pub step: u64,
    /// FLRW scale factor.
    pub scale_factor: f64,
    /// Redshift `z = 1/a - 1` (`None` only if `a` is zero — refused).
    pub redshift: f64,
    /// Cosmic time in seconds (`None` when undefined).
    pub cosmic_time_s: Option<f64>,
    /// Cosmological identity (from the validated configuration).
    pub cosmology: CosmologyIdentity,
    /// Evolution-model identity (from the validated configuration).
    pub model_identity: ModelIdentity,
    /// Object records in deterministic order `(category, id)`.
    pub objects: Vec<ObjectRecord>,
}

impl ObservationExportV1 {
    /// Sorts objects into canonical `(category, id)` order (idempotent).
    pub fn sort_objects(&mut self) {
        self.objects
            .sort_by(|a, b| a.id.cmp(&b.id).then(a.name.cmp(&b.name)));
    }

    /// Object counts by category (deterministic key order).
    #[must_use]
    pub fn counts_by_category(&self) -> BTreeMap<ObjectCategory, usize> {
        let mut counts = BTreeMap::new();
        for o in &self.objects {
            *counts.entry(o.id.category).or_insert(0) += 1;
        }
        counts
    }

    /// Identities that have no spatial anchor (`Unplaced`).
    #[must_use]
    pub fn unplaced(&self) -> Vec<ObjectId> {
        self.objects
            .iter()
            .filter(|o| o.spatial.status == PositionSource::Unplaced)
            .map(|o| o.id)
            .collect()
    }

    /// Validates the export (directive §5 rules).
    ///
    /// # Errors
    ///
    /// [`ObservationError`] on duplicate identities, dangling parent
    /// references, non-finite property values, untrustworthy positions,
    /// malformed digests, or inconsistent identity fields.
    pub fn validate(&self) -> Result<(), ObservationError> {
        let bad = |m: String| Err(ObservationError::Invalid(m));
        if self.schema_version == 0 || self.schema_version > OBSERVATION_EXPORT_SCHEMA_VERSION {
            return Err(ObservationError::UnsupportedSchemaVersion {
                found: self.schema_version,
                expected: OBSERVATION_EXPORT_SCHEMA_VERSION,
            });
        }
        if self.simulation_name.trim().is_empty() {
            return bad("simulation_name must not be empty".to_owned());
        }
        for (field, digest) in [
            ("config_sha256", &self.config_sha256),
            ("snapshot_payload_sha256", &self.snapshot_payload_sha256),
        ] {
            if digest.len() != 64 || !digest.bytes().all(|b| b.is_ascii_hexdigit()) {
                return bad(format!("{field} must be 64 hex characters"));
            }
        }
        if !self.scale_factor.is_finite() || self.scale_factor <= 0.0 {
            return bad(format!(
                "scale_factor must be finite and > 0, got {}",
                self.scale_factor
            ));
        }
        if !self.redshift.is_finite() {
            return bad("redshift must be finite".to_owned());
        }
        for (name, v) in [
            ("cosmology.h0_km_s_mpc", self.cosmology.h0_km_s_mpc),
            ("cosmology.omega_m", self.cosmology.omega_m),
            ("cosmology.omega_lambda", self.cosmology.omega_lambda),
            ("cosmology.omega_k", self.cosmology.omega_k),
        ] {
            if !v.is_finite() {
                return bad(format!("{name} must be finite"));
            }
        }
        let mut seen = std::collections::BTreeSet::new();
        for o in &self.objects {
            if !seen.insert(o.id) {
                return bad(format!(
                    "duplicate object identity {:?}:{}",
                    o.id.category, o.id.id
                ));
            }
        }
        for o in &self.objects {
            let where_ = format!("{:?}:{}", o.id.category, o.id.id);
            // Untrustworthy positions: unplaced records must carry no
            // position; placed records must carry a finite one.
            match (o.spatial.status, o.spatial.position_m) {
                (PositionSource::Unplaced, None) => {}
                (PositionSource::Unplaced, Some(_)) => {
                    return bad(format!(
                        "object {where_}: unplaced record must not carry a position"
                    ));
                }
                (_, None) => {
                    return bad(format!(
                        "object {where_}: placed record ({:?}) must carry a position",
                        o.spatial.status
                    ));
                }
                (_, Some(p)) => {
                    if p.iter().any(|v| !v.is_finite()) {
                        return bad(format!("object {where_}: non-finite position"));
                    }
                }
            }
            for (k, v) in &o.properties {
                if !v.is_finite() {
                    return bad(format!(
                        "object {where_}: property `{k}` is not finite ({v})"
                    ));
                }
            }
            for p in &o.parents {
                if !seen.contains(p) && *p != o.id {
                    // parents must exist in the export (checked below in a
                    // second pass over the full set — `seen` only covers
                    // earlier objects).
                    if !self.objects.iter().any(|q| q.id == *p) {
                        return bad(format!(
                            "object {where_}: dangling parent reference {:?}:{}",
                            p.category, p.id
                        ));
                    }
                }
            }
            if o.id.category == ObjectCategory::Planet
                && o.spatial.status != PositionSource::Unplaced
                && o.spatial.status != PositionSource::HostOrbitalAnchor
            {
                return bad(format!(
                    "object {where_}: planet positions must be Unplaced or HostOrbitalAnchor"
                ));
            }
        }
        Ok(())
    }

    /// Serializes to deterministic pretty JSON.
    ///
    /// # Errors
    ///
    /// [`ObservationError::Parse`] on serialization failure.
    pub fn to_json(&self) -> Result<String, ObservationError> {
        serde_json::to_string_pretty(self).map_err(|e| ObservationError::Parse(e.to_string()))
    }

    /// Parses and version-checks a JSON document.
    ///
    /// # Errors
    ///
    /// [`ObservationError`] on parse failure or unsupported version.
    pub fn from_json(text: &str) -> Result<Self, ObservationError> {
        let doc: Self =
            serde_json::from_str(text).map_err(|e| ObservationError::Parse(e.to_string()))?;
        if doc.schema_version == 0 || doc.schema_version > OBSERVATION_EXPORT_SCHEMA_VERSION {
            return Err(ObservationError::UnsupportedSchemaVersion {
                found: doc.schema_version,
                expected: OBSERVATION_EXPORT_SCHEMA_VERSION,
            });
        }
        Ok(doc)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn digest() -> String {
        "0".repeat(64)
    }

    fn record(id: ObjectId) -> ObjectRecord {
        ObjectRecord {
            id,
            name: String::new(),
            model: String::new(),
            provenance: ProvenanceClass::DirectlyCalculated,
            resolution: ResolutionClass::ParticleResolved,
            spatial: SpatialInfo::unplaced(),
            parents: Vec::new(),
            events: Vec::new(),
            properties: BTreeMap::new(),
            labels: BTreeMap::new(),
        }
    }

    fn export(objects: Vec<ObjectRecord>) -> ObservationExportV1 {
        ObservationExportV1 {
            schema_version: OBSERVATION_EXPORT_SCHEMA_VERSION,
            simulation_name: "t".to_owned(),
            config_sha256: digest(),
            snapshot_payload_sha256: digest(),
            step: 1,
            scale_factor: 0.5,
            redshift: 1.0,
            cosmic_time_s: Some(1.0),
            cosmology: CosmologyIdentity {
                h0_km_s_mpc: 67.4,
                omega_m: 0.3,
                omega_lambda: 0.7,
                omega_k: 0.0,
            },
            model_identity: ModelIdentity::default(),
            objects,
        }
    }

    #[test]
    fn o1_export_validates_deterministic_ordering_and_round_trips() {
        let mut e = export(vec![
            record(ObjectId {
                category: ObjectCategory::Galaxy,
                id: 2,
            }),
            record(ObjectId {
                category: ObjectCategory::Galaxy,
                id: 1,
            }),
        ]);
        e.sort_objects();
        e.validate().unwrap();
        assert_eq!(e.objects[0].id.id, 1);
        assert_eq!(e.objects[1].id.id, 2);
        let text = e.to_json().unwrap();
        let back = ObservationExportV1::from_json(&text).unwrap();
        assert_eq!(back, e);
        // Deterministic serialization.
        assert_eq!(e.to_json().unwrap(), text);
    }

    #[test]
    fn o2_duplicate_identities_are_refused() {
        let id = ObjectId {
            category: ObjectCategory::Galaxy,
            id: 1,
        };
        let e = export(vec![record(id), record(id)]);
        assert!(e.validate().is_err());
    }

    #[test]
    fn o3_dangling_parents_are_refused() {
        let mut g = record(ObjectId {
            category: ObjectCategory::Galaxy,
            id: 1,
        });
        g.parents = vec![ObjectId {
            category: ObjectCategory::MonteCarloHostHalo,
            id: 9,
        }];
        let e = export(vec![g]);
        let err = e.validate().unwrap_err().to_string();
        assert!(err.contains("dangling parent"), "{err}");
    }

    #[test]
    fn o4_nonfinite_properties_are_refused() {
        let mut g = record(ObjectId {
            category: ObjectCategory::Galaxy,
            id: 1,
        });
        g.properties
            .insert("stellar_mass_msun".to_owned(), f64::NAN);
        let e = export(vec![g]);
        assert!(e.validate().is_err());
    }

    #[test]
    fn o5_spatial_status_consistency_is_enforced() {
        // Unplaced with a position: refused.
        let mut g = record(ObjectId {
            category: ObjectCategory::Galaxy,
            id: 1,
        });
        g.spatial.position_m = Some([1.0, 2.0, 3.0]);
        assert!(export(vec![g]).validate().is_err());

        // Placed without a position: refused.
        let mut g = record(ObjectId {
            category: ObjectCategory::Galaxy,
            id: 1,
        });
        g.spatial.status = PositionSource::FofCenterOfMass;
        assert!(export(vec![g]).validate().is_err());

        // Planet with a non-anchor source: refused.
        let mut p = record(ObjectId {
            category: ObjectCategory::Planet,
            id: 1,
        });
        p.spatial = SpatialInfo::placed(PositionSource::SnapshotParticle, [0.0, 0.0, 0.0]).unwrap();
        assert!(export(vec![p]).validate().is_err());

        // Valid placed planet via host anchor: accepted.
        let mut p = record(ObjectId {
            category: ObjectCategory::Planet,
            id: 1,
        });
        p.spatial =
            SpatialInfo::placed(PositionSource::HostOrbitalAnchor, [1.0, 0.0, 0.0]).unwrap();
        export(vec![p]).validate().unwrap();
    }

    #[test]
    fn o6_schema_version_is_checked() {
        let mut e = export(Vec::new());
        e.schema_version = 999;
        let err = ObservationExportV1::from_json(&e.to_json().unwrap()).unwrap_err();
        assert!(matches!(
            err,
            ObservationError::UnsupportedSchemaVersion { .. }
        ));
    }

    #[test]
    fn o7_identity_fields_are_validated() {
        let mut e = export(Vec::new());
        e.config_sha256 = "zz".to_owned();
        assert!(e.validate().is_err());
        let mut e = export(Vec::new());
        e.scale_factor = f64::NAN;
        assert!(e.validate().is_err());
        let mut e = export(Vec::new());
        e.simulation_name = "  ".to_owned();
        assert!(e.validate().is_err());
    }
}
