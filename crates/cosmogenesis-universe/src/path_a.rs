//! Particle-derived central-galaxy evolution over saved FoF lineage samples.
//! This adapter is separate from the statistical EPS operators.
use std::{fs, path::Path};

use cosmogenesis_core::{
    HaloId,
    constants::{JULIAN_YEAR_S, KILOPARSEC_M, NOMINAL_SOLAR_MASS_KG},
};
use cosmogenesis_galaxies::{
    EnrichmentModel, Galaxy, GalaxyParams, HostHalo, evolve::evolve_galaxy,
};
use cosmogenesis_storage::{WriteOutcome, WritePolicy, hash_canonical_json, write_bytes_atomic};
use cosmogenesis_structure::{HaloLineageV1, SnapshotHaloRef};
use serde::{Deserialize, Serialize};

/// Galaxy pathway for this record; intentionally distinct from EPS outputs.
pub const PARTICLE_DERIVED_PATHWAY: &str = "particle_derived_fof_lineage_semianalytic";
/// Reserved category-scoped range base kept below JavaScript's exact-integer limit.
pub const PATH_A_GALAXY_ID_BASE: u64 = 1u64 << 52;

/// One saved galaxy state anchored to an actual sampled FoF host state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ParticleGalaxyState {
    /// Stable Path A galaxy identifier, keyed by its first halo lineage ID.
    pub galaxy_id: u64,
    /// Persistent particle-derived host halo lineage.
    pub host_lineage_id: u64,
    /// Index of the sampled host catalog in the source lineage.
    pub host_catalog_index: usize,
    /// Per-catalog FoF host ID for this sampled state.
    pub host_halo_id: u64,
    /// Discrete simulation step of the saved state.
    pub step: u64,
    /// Cosmological scale factor at the saved state.
    pub scale_factor: f64,
    /// Redshift at the saved state, when defined.
    pub redshift: Option<f64>,
    /// Cosmic time in seconds, when available.
    pub cosmic_time_s: Option<f64>,
    /// Halo COM in the source catalog coordinate convention (comoving in this dataset).
    pub position_m: [f64; 3],
    /// Bulk peculiar velocity as measured by FoF; never replaced by Hubble flow.
    pub velocity_peculiar_m_s: Option<[f64; 3]>,
    /// Actual FoF host mass in kilograms.
    pub host_mass_kg: f64,
    /// Cumulative semi-analytic baryonic inflow (not observed baryon mass).
    pub modeled_accreted_baryons_msun: f64,
    /// Classification of model state; a halo is not itself a confirmed luminous galaxy.
    pub model_state: String,
    /// Semi-analytic outputs. These remain model predictions, not resolved baryons.
    pub stellar_mass_msun: f64,
    /// Semi-analytic modeled cold-gas reservoir.
    pub cold_gas_msun: f64,
    /// Semi-analytic modeled hot-gas reservoir.
    pub hot_gas_msun: f64,
    /// Semi-analytic modeled ejected-gas reservoir.
    pub ejected_gas_msun: f64,
    /// Semi-analytic modeled central black-hole mass.
    pub smbh_mass_msun: f64,
    /// Modeled star-formation rate when updated; otherwise unavailable.
    pub sfr_msun_yr: Option<f64>,
    /// Explicit Path A provenance label.
    pub pathway: String,
    /// Explicit host-center tracking approximation label.
    pub position_provenance: String,
    /// Clarifies sampled states versus continuous physical motion.
    pub motion_interpretation: String,
}

/// Persistent histories of central model records derived from FoF halo lineages.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ParticleGalaxyHistoryV1 {
    /// Serialized galaxy-history schema version.
    pub format_version: u32,
    /// Lineage digest from which these galaxy records were derived.
    pub source_lineage_sha256: String,
    /// Saved galaxy states ordered by step and identity.
    pub states: Vec<ParticleGalaxyState>,
    /// SHA-256 of canonical history JSON with this field empty.
    pub history_sha256: String,
}

/// Converts one sampled comoving position to proper meters using `x_phys = a x_com`.
/// The result is a coordinate conversion only; it does not advance a state or
/// add Hubble velocity to a measured peculiar velocity.
pub fn proper_position_from_comoving(
    position_m: [f64; 3],
    scale_factor: f64,
) -> Result<[f64; 3], String> {
    if !(scale_factor.is_finite() && scale_factor > 0.0)
        || position_m.iter().any(|x| !x.is_finite())
    {
        return Err("comoving position and scale factor must be finite, with a > 0".into());
    }
    Ok(position_m.map(|x| x * scale_factor))
}

/// Derives central SAM records from actual particle-derived halo samples.
/// Only states with positive finite mass, a valid proper virial-radius proxy,
/// and a sampled epoch are eligible as SAM hosts. Halo mergers do not merge
/// galaxy records. No satellite or offset/orbit is synthesized.
pub fn evolve_particle_galaxies(
    lineage: &HaloLineageV1,
    params: &GalaxyParams,
) -> Result<ParticleGalaxyHistoryV1, String> {
    if lineage.format_version != cosmogenesis_structure::HALO_LINEAGE_FORMAT_VERSION {
        return Err("unsupported halo lineage format".into());
    }
    let enrichment = EnrichmentModel::from_imf_yields(1.0e5).map_err(|e| e.to_string())?;
    let mut states = Vec::new();
    let mut ids: Vec<u64> = lineage
        .snapshot_halos
        .iter()
        .map(|h| h.lineage_id)
        .collect();
    ids.sort_unstable();
    ids.dedup();
    for galaxy_id in ids {
        let mut records: Vec<&SnapshotHaloRef> = lineage
            .snapshot_halos
            .iter()
            .filter(|h| h.lineage_id == galaxy_id)
            .collect();
        records.sort_by_key(|h| h.catalog_index);
        let mut galaxy: Option<Galaxy> = None;
        let mut previous_mass_msun: Option<f64> = None;
        let mut previous_time_s: Option<f64> = None;
        for h in records {
            let epoch = lineage
                .catalogs
                .get(h.catalog_index)
                .ok_or("lineage catalog reference out of range")?;
            if !(h.mass_kg.is_finite() && h.mass_kg > 0.0) {
                continue;
            }
            let Some(radius_m) = h
                .virial_radius_proxy_proper_m
                .filter(|r| r.is_finite() && *r > 0.0)
            else {
                continue;
            };
            let mass_msun = h.mass_kg / NOMINAL_SOLAR_MASS_KG;
            let Some(redshift) = epoch.redshift else {
                continue;
            };
            let halo = HostHalo::new(
                HaloId::new(h.halo_id),
                mass_msun,
                redshift,
                radius_m / KILOPARSEC_M,
            )
            .map_err(|e| e.to_string())?;
            let g = galaxy.get_or_insert_with(|| Galaxy::new(galaxy_id, HaloId::new(h.halo_id)));
            g.host_halo_id = HaloId::new(h.halo_id);
            let mut sfr = None;
            if let (Some(pm), Some(pt), Some(t)) =
                (previous_mass_msun, previous_time_s, epoch.cosmic_time_s)
            {
                let dt_yr = (t - pt) / JULIAN_YEAR_S;
                if dt_yr.is_finite() && dt_yr > 0.0 {
                    // Positive host mass growth times the configured cosmic baryon fraction;
                    // mass loss does not fabricate negative gas accretion.
                    let accretion = (mass_msun - pm).max(0.0) * params.baryon_fraction;
                    let result = evolve_galaxy(g, &halo, dt_yr, accretion, &enrichment, params)
                        .map_err(|e| e.to_string())?;
                    sfr = Some(result.sfr_msun_yr);
                }
            }
            let model_state = if g.stellar_mass_msun > 0.0 {
                "modeled_stellar_content"
            } else if g.cold_gas_msun + g.hot_gas_msun + g.ejected_gas_msun > 0.0 {
                "modeled_gas_reservoirs_no_stellar_content"
            } else {
                "initialized_zero_baryon_model"
            };
            states.push(ParticleGalaxyState {
                galaxy_id,host_lineage_id:h.lineage_id,host_catalog_index:h.catalog_index,host_halo_id:h.halo_id,
                step:epoch.step,scale_factor:epoch.scale_factor,redshift:epoch.redshift,cosmic_time_s:epoch.cosmic_time_s,
                position_m:h.center_of_mass_m,velocity_peculiar_m_s:h.bulk_peculiar_velocity_m_s,host_mass_kg:h.mass_kg,
                modeled_accreted_baryons_msun:g.accreted_msun,
                model_state:model_state.to_owned(),
                stellar_mass_msun:g.stellar_mass_msun,cold_gas_msun:g.cold_gas_msun,hot_gas_msun:g.hot_gas_msun,
                ejected_gas_msun:g.ejected_gas_msun,smbh_mass_msun:g.smbh_mass_msun,sfr_msun_yr:sfr,
                pathway:PARTICLE_DERIVED_PATHWAY.to_owned(),
                position_provenance:"host_fof_mass_weighted_com_halo_tracking_approximation".to_owned(),
                motion_interpretation:"recorded sampled host states; peculiar velocity; no interpolated physical updates".to_owned(),
            });
            if let Some(t) = epoch.cosmic_time_s.filter(|t| t.is_finite()) {
                previous_mass_msun = Some(mass_msun);
                previous_time_s = Some(t);
            }
        }
    }
    states.sort_by_key(|s| (s.step, s.galaxy_id));
    let mut history = ParticleGalaxyHistoryV1 {
        format_version: 1,
        source_lineage_sha256: lineage.lineage_sha256.clone(),
        states,
        history_sha256: String::new(),
    };
    history.seal()?;
    Ok(history)
}

impl ParticleGalaxyHistoryV1 {
    /// Computes the canonical content digest after all states are finalized.
    pub fn seal(&mut self) -> Result<(), String> {
        self.history_sha256.clear();
        self.history_sha256 = hash_canonical_json(self, "particle-derived galaxy history")
            .map_err(|e| e.to_string())?;
        Ok(())
    }
    /// Atomically saves this versioned history using the shared storage layer.
    pub fn save_atomic(&self, path: &Path, policy: WritePolicy) -> Result<WriteOutcome, String> {
        let bytes = serde_json::to_vec_pretty(self).map_err(|e| e.to_string())?;
        let backup = write_bytes_atomic(path, &bytes, policy).map_err(|e| e.to_string())?;
        Ok(WriteOutcome {
            path: path.to_path_buf(),
            backup_path: backup,
            bytes_written: bytes.len(),
            payload_sha256: self.history_sha256.clone(),
        })
    }
    /// Loads and verifies a persisted history and its content digest.
    pub fn load(path: &Path) -> Result<Self, String> {
        let bytes = fs::read(path).map_err(|e| e.to_string())?;
        let mut value: Self = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
        if value.format_version != 1 {
            return Err("unsupported particle galaxy history format".into());
        }
        let expected = value.history_sha256.clone();
        value.history_sha256.clear();
        let actual = hash_canonical_json(&value, "particle-derived galaxy history")
            .map_err(|e| e.to_string())?;
        value.history_sha256 = expected.clone();
        if actual != expected {
            return Err("particle galaxy history checksum mismatch".into());
        }
        Ok(value)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmogenesis_structure::{HaloLineageV1, load_halo_catalog};
    use std::path::PathBuf;

    fn actual_lineage() -> HaloLineageV1 {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../runs/structure_resolution/planck16");
        let mut catalogs = Vec::new();
        for z in ["20", "10", "5", "2", "1", "0.5", "0"] {
            let p = root.join(format!("halos_z{z}_b02_min10.json"));
            catalogs.push(load_halo_catalog(&p).unwrap());
        }
        HaloLineageV1::build(&catalogs).unwrap()
    }
    #[test]
    fn particle_derived_galaxies_use_real_hosts_and_saved_sampled_states() {
        let lineage = actual_lineage();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        assert_eq!(history.source_lineage_sha256, lineage.lineage_sha256);
        assert!(!history.states.is_empty());
        assert!(
            history
                .states
                .iter()
                .all(|s| s.pathway == PARTICLE_DERIVED_PATHWAY
                    && s.position_provenance.contains("halo_tracking"))
        );
        assert!(
            history.states.iter().all(|s| lineage
                .snapshot_halos
                .iter()
                .any(|h| h.catalog_index == s.host_catalog_index
                    && h.halo_id == s.host_halo_id
                    && h.center_of_mass_m == s.position_m))
        );
        assert!(
            history
                .states
                .iter()
                .any(|s| s.velocity_peculiar_m_s.is_some())
        );
        for state in &history.states {
            let expected = if state.stellar_mass_msun > 0.0 {
                "modeled_stellar_content"
            } else if state.cold_gas_msun + state.hot_gas_msun + state.ejected_gas_msun > 0.0 {
                "modeled_gas_reservoirs_no_stellar_content"
            } else {
                "initialized_zero_baryon_model"
            };
            assert_eq!(state.model_state, expected);
        }
    }
    #[test]
    fn sampled_position_and_peculiar_velocity_follow_host_records_without_continuous_update() {
        let lineage = actual_lineage();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        let mut groups = std::collections::BTreeMap::<u64, Vec<&ParticleGalaxyState>>::new();
        for state in &history.states {
            groups.entry(state.galaxy_id).or_default().push(state);
        }
        let pair = groups
            .values()
            .find(|v| v.len() > 1)
            .expect("at least one persistent halo across samples");
        let a = pair[0];
        let b = pair[1];
        assert_ne!(
            a.position_m, b.position_m,
            "position must follow the actual sampled host state"
        );
        let ha = lineage
            .snapshot_halos
            .iter()
            .find(|h| h.catalog_index == a.host_catalog_index && h.halo_id == a.host_halo_id)
            .unwrap();
        assert_eq!(a.velocity_peculiar_m_s, ha.bulk_peculiar_velocity_m_s);
        assert!(
            a.motion_interpretation
                .contains("no interpolated physical updates")
        );
        assert_eq!(
            a.galaxy_id, a.host_lineage_id,
            "host mergers do not fabricate a galaxy merger identity"
        );
    }
    #[test]
    fn unavailable_host_radius_or_velocity_remains_unavailable() {
        let mut lineage = actual_lineage();
        let target = lineage.snapshot_halos[0].lineage_id;
        for h in lineage
            .snapshot_halos
            .iter_mut()
            .filter(|h| h.lineage_id == target)
        {
            h.virial_radius_proxy_proper_m = None;
            h.bulk_peculiar_velocity_m_s = None;
        }
        lineage.seal().unwrap();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        assert!(
            history.states.iter().all(|s| s.galaxy_id != target),
            "invalid/unavailable host radius must not fabricate a galaxy"
        );
        let mut lineage = actual_lineage();
        let target = lineage.snapshot_halos[0].lineage_id;
        for h in lineage
            .snapshot_halos
            .iter_mut()
            .filter(|h| h.lineage_id == target)
        {
            h.bulk_peculiar_velocity_m_s = None;
        }
        lineage.seal().unwrap();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        assert!(
            history
                .states
                .iter()
                .filter(|s| s.galaxy_id == target)
                .all(|s| s.velocity_peculiar_m_s.is_none())
        );
    }

    #[test]
    fn positive_zero_and_negative_host_growth_have_explicit_sam_accretion_semantics() {
        fn set_three_epoch_masses(lineage: &mut HaloLineageV1, masses: [f64; 3]) -> u64 {
            let mut groups = std::collections::BTreeMap::<u64, Vec<usize>>::new();
            for (i, h) in lineage.snapshot_halos.iter().enumerate() {
                groups.entry(h.lineage_id).or_default().push(i);
            }
            let (id, mut indices) = groups
                .into_iter()
                .find(|(_, indices)| indices.len() >= 3)
                .expect("sample contains a halo tracked across three epochs");
            indices.sort_by_key(|i| lineage.snapshot_halos[*i].catalog_index);
            for (index, mass) in indices.into_iter().take(3).zip(masses) {
                lineage.snapshot_halos[index].mass_kg = mass;
            }
            lineage.seal().unwrap();
            id
        }
        let base = actual_lineage();
        let mut growing = base.clone();
        let id = set_three_epoch_masses(&mut growing, [1.0e44, 2.0e44, 2.0e44]);
        let growth_history = evolve_particle_galaxies(&growing, &GalaxyParams::default()).unwrap();
        let samples: Vec<_> = growth_history.states.iter().filter(|s| s.galaxy_id == id).collect();
        assert_eq!(samples.len(), 3);
        assert_eq!(samples[0].modeled_accreted_baryons_msun, 0.0);
        assert!(samples[1].modeled_accreted_baryons_msun > 0.0);
        assert_eq!(samples[2].modeled_accreted_baryons_msun, samples[1].modeled_accreted_baryons_msun);

        let mut non_growing = base;
        let id = set_three_epoch_masses(&mut non_growing, [2.0e44, 2.0e44, 1.0e44]);
        let history = evolve_particle_galaxies(&non_growing, &GalaxyParams::default()).unwrap();
        let samples: Vec<_> = history.states.iter().filter(|s| s.galaxy_id == id).collect();
        assert_eq!(samples.len(), 3);
        assert!(samples.iter().all(|s| s.modeled_accreted_baryons_msun == 0.0));
    }

    #[test]
    fn missing_redshift_skips_state_and_missing_time_does_not_invent_evolution() {
        let mut lineage = actual_lineage();
        let target = lineage
            .snapshot_halos
            .iter()
            .find(|h| lineage.snapshot_halos.iter().filter(|x| x.lineage_id == h.lineage_id).count() >= 3)
            .unwrap()
            .lineage_id;
        let indices: Vec<_> = lineage.snapshot_halos.iter().enumerate()
            .filter(|(_, h)| h.lineage_id == target)
            .map(|(i, h)| (i, h.catalog_index)).collect();
        let first_catalog = indices.iter().map(|(_, c)| *c).min().unwrap();
        lineage.catalogs[first_catalog].cosmic_time_s = None;
        let missing_redshift_catalog = indices.iter().map(|(_, c)| *c).max().unwrap();
        lineage.catalogs[missing_redshift_catalog].redshift = None;
        lineage.seal().unwrap();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        let states: Vec<_> = history.states.iter().filter(|s| s.galaxy_id == target).collect();
        assert!(states.iter().all(|s| s.host_catalog_index != missing_redshift_catalog));
        assert_eq!(states.len(), 2);
        assert!(states.iter().all(|s| s.sfr_msun_yr.is_none()));
        assert!(states.iter().all(|s| s.modeled_accreted_baryons_msun == 0.0));
    }

    #[test]
    fn comoving_conversion_is_not_a_physical_update_or_hubble_velocity() {
        assert_eq!(
            proper_position_from_comoving([12.0, 3.0, 0.0], 0.5).unwrap(),
            [6.0, 1.5, 0.0]
        );
        assert!(proper_position_from_comoving([1.0, 0.0, 0.0], 0.0).is_err());
    }
    #[test]
    fn observation_adapter_emits_distinct_inspectable_central_with_real_host_parent() {
        use cosmogenesis_storage::observation::{
            CosmologyIdentity, ModelIdentity, OBSERVATION_EXPORT_SCHEMA_VERSION, ObjectCategory,
            ObjectId, ObjectRecord, ObservationExportV1, PositionSource, ProvenanceClass,
            ResolutionClass, SpatialInfo,
        };
        use std::collections::BTreeMap;
        let lineage = actual_lineage();
        let history = evolve_particle_galaxies(&lineage, &GalaxyParams::default()).unwrap();
        let current = history.states.iter().max_by_key(|s| s.step).unwrap();
        let source = &lineage.catalogs[current.host_catalog_index];
        let host = ObjectId {
            category: ObjectCategory::FofHalo,
            id: current.host_halo_id,
        };
        let objects: Vec<ObjectRecord> = lineage
            .snapshot_halos
            .iter()
            .filter(|h| h.catalog_index == current.host_catalog_index)
            .map(|h| ObjectRecord {
                id: ObjectId {
                    category: ObjectCategory::FofHalo,
                    id: h.halo_id,
                },
                name: format!("fof_{}", h.halo_id),
                model: "friends_of_friends".into(),
                provenance: ProvenanceClass::DirectlyCalculated,
                resolution: ResolutionClass::DerivedAggregate,
                spatial: SpatialInfo::placed(PositionSource::FofCenterOfMass, h.center_of_mass_m)
                    .unwrap(),
                parents: vec![],
                events: vec![],
                properties: BTreeMap::new(),
                labels: BTreeMap::new(),
            })
            .collect();
        let mut export = ObservationExportV1 {
            schema_version: OBSERVATION_EXPORT_SCHEMA_VERSION,
            simulation_name: "fixture".into(),
            config_sha256: "a".repeat(64),
            snapshot_payload_sha256: source.snapshot_payload_sha256.clone(),
            step: source.step,
            scale_factor: source.scale_factor,
            redshift: source.redshift.unwrap_or(0.0),
            cosmic_time_s: source.cosmic_time_s,
            cosmology: CosmologyIdentity {
                h0_km_s_mpc: 67.0,
                omega_m: 0.3,
                omega_lambda: 0.7,
                omega_k: 0.0,
            },
            model_identity: ModelIdentity::default(),
            objects,
        };
        crate::attach_particle_galaxies(&mut export, &lineage, &history).unwrap();
        let galaxy = export
            .objects
            .iter()
            .find(|o| {
                o.id.category == ObjectCategory::Galaxy
                    && o.id.id == current.galaxy_id + PATH_A_GALAXY_ID_BASE
            })
            .unwrap();
        assert_eq!(galaxy.parents, vec![host]);
        assert_eq!(
            galaxy.spatial.status,
            PositionSource::HaloTrackingApproximation
        );
        assert_eq!(galaxy.labels["pathway"], PARTICLE_DERIVED_PATHWAY);
        assert_eq!(galaxy.labels["model_state"], current.model_state);
        assert_eq!(galaxy.labels["galaxy_class"], "central_model_record");
        assert!(
            galaxy.name.contains("central_model_state")
                || galaxy.name.contains("central_galaxy")
        );
        assert!(galaxy.labels["position_provenance"].contains("halo_tracking"));
    }

    #[test]
    fn galaxy_history_save_reload_preserves_sampled_identity_and_provenance() {
        let history =
            evolve_particle_galaxies(&actual_lineage(), &GalaxyParams::default()).unwrap();
        let path = std::env::temp_dir().join(format!(
            "cosmogenesis-path-a-{}-{}.json",
            std::process::id(),
            history.history_sha256
        ));
        history.save_atomic(&path, WritePolicy::Overwrite).unwrap();
        let loaded = ParticleGalaxyHistoryV1::load(&path).unwrap();
        let _ = fs::remove_file(path);
        assert_eq!(loaded, history);
    }
}
