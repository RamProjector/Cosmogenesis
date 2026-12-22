//! Coupler → observation export adapter (Stage B): builds the read-only
//! [`ObservationExportV1`] from real snapshot and operator state.
//!
//! Every record traces to source data: snapshot particles and FoF halos are
//! `DirectlyCalculated`; Monte-Carlo host halos, semi-analytic galaxies and
//! their star-formation episodes are `ModelDerived`; sampled stellar hosts
//! and planetary systems are `Estimated` (documented `1 M☉` ZAMS sampling);
//! individual planet outcomes are `ModelDerived` (the real
//! `form_planetary_system` results).
//!
//! Spatial honesty (see `docs/RESEARCH.md` §1): Monte-Carlo tree hosts,
//! galaxies, sampled systems and their planets carry **no defensible spatial anchor**
//! in the particle volume and are exported as `Unplaced` — never given
//! invented coordinates. The only placed records are particles
//! (`SnapshotParticle`) and FoF halos (`FofCenterOfMass`).

use std::collections::{BTreeMap, HashMap};

use cosmogenesis_engine::EngineError;
use cosmogenesis_engine::events::{EventKind, EventLog};
use cosmogenesis_storage::SnapshotEnvelopeV1;
use cosmogenesis_storage::observation::{
    EventRef, ModelIdentity, ObjectCategory, ObjectId, ObjectRecord, ObservationError,
    ObservationExportV1, PositionSource, ProvenanceClass, ResolutionClass, SpatialInfo,
};
use cosmogenesis_structure::catalog::FofParams;
use cosmogenesis_structure::fof::find_halos_in_snapshot;

use crate::operators::{GalaxyOperatorState, PlanetaryOperatorState, StructureOperatorState};
use crate::{SharedStateSerde, UniverseCoupler};

fn invalid(msg: impl Into<String>) -> EngineError {
    EngineError::InvalidConfig(msg.into())
}

impl UniverseCoupler {
    /// Builds the observation export of the coupler's current state (live
    /// read; the simulation is not mutated).
    ///
    /// # Errors
    ///
    /// Propagates snapshot, FoF, and export-contract errors.
    pub fn observation_export(
        &self,
        identity: &ModelIdentity,
        fof: Option<&FofParams>,
    ) -> Result<ObservationExportV1, EngineError> {
        let envelope = self.sim().to_snapshot(None)?;
        observation_export(&envelope, identity, fof)
    }
}

/// Builds the observation export of one verified snapshot (fresh or
/// restored). `identity` carries the validated evolution-model strings;
/// `fof` optionally requests Friends-of-Friends detection over the particle
/// data (documented parameters; detection is a pure read).
///
/// # Errors
///
/// Refuses malformed operator states and export-contract violations
/// ([`ObservationError`]); propagates FoF and event-log errors.
pub fn observation_export(
    envelope: &SnapshotEnvelopeV1,
    identity: &ModelIdentity,
    fof: Option<&FofParams>,
) -> Result<ObservationExportV1, EngineError> {
    let meta = &envelope.payload.metadata;
    let state = &envelope.payload.state;
    let cosmo = &envelope.payload.cosmology;
    let a = state.scale_factor.get();

    let mut objects: Vec<ObjectRecord> = Vec::new();

    // --- particles (DirectlyCalculated, positions from the snapshot) ------
    let particles = &envelope.payload.particles;
    for (i, pos) in particles.positions_m.iter().enumerate() {
        let mut properties = BTreeMap::new();
        properties.insert("mass_kg".to_owned(), particles.masses_kg[i].as_kg());
        let mut labels = BTreeMap::new();
        labels.insert("kind".to_owned(), format!("{:?}", particles.kinds[i]));
        objects.push(ObjectRecord {
            id: ObjectId {
                category: ObjectCategory::Particle,
                id: i as u64,
            },
            name: format!("particle_{i}"),
            model: String::new(),
            provenance: ProvenanceClass::DirectlyCalculated,
            resolution: ResolutionClass::ParticleResolved,
            spatial: SpatialInfo::placed(PositionSource::SnapshotParticle, pos.to_array())
                .map_err(|e| invalid(e.to_string()))?,
            parents: Vec::new(),
            events: Vec::new(),
            properties,
            labels,
        });
    }

    // --- FoF halos (DirectlyCalculated / DerivedAggregate) ----------------
    if let Some(params) = fof {
        let catalog = find_halos_in_snapshot(envelope, params)
            .map_err(|e| invalid(format!("FoF detection failed: {e}")))?;
        for h in &catalog.payload.halos {
            let mut properties = BTreeMap::new();
            properties.insert("mass_kg".to_owned(), h.mass_kg);
            properties.insert("particle_count".to_owned(), h.particle_count as f64);
            if let Some(v) = h.virial_radius_proxy_proper_m {
                properties.insert("virial_radius_proxy_proper_m".to_owned(), v);
            }
            if let Some(e) = h.total_energy_j {
                properties.insert("total_energy_j".to_owned(), e);
            }
            // Stage D §15: the exact detection criteria travel with every
            // halo record (a FoF group is a group-finding result, not a
            // galaxy-formation claim).
            let mut labels = BTreeMap::new();
            labels.insert(
                "fof_linking_length_b".to_owned(),
                format!("{}", params.linking_length_b),
            );
            labels.insert(
                "fof_min_particles".to_owned(),
                format!("{}", params.min_particles),
            );
            labels.insert(
                "fof_kind".to_owned(),
                "group_finding_not_galaxy_model".to_owned(),
            );
            objects.push(ObjectRecord {
                id: ObjectId {
                    category: ObjectCategory::FofHalo,
                    id: h.id.get(),
                },
                name: format!("fof_halo_{}", h.id.get()),
                model: "friends_of_friends".to_owned(),
                provenance: ProvenanceClass::DirectlyCalculated,
                resolution: ResolutionClass::DerivedAggregate,
                spatial: SpatialInfo::placed(
                    PositionSource::FofCenterOfMass,
                    h.center_of_mass_m.to_array(),
                )
                .map_err(|e| invalid(e.to_string()))?,
                parents: Vec::new(),
                events: Vec::new(),
                properties,
                labels,
            });
        }
    }

    // --- subgrid operator states (model outputs) --------------------------
    let mut coupling: Option<SharedStateSerde> = None;
    for st in &meta.subgrid_states {
        match st.kind.as_str() {
            "structure" => {
                let state: StructureOperatorState = serde_json::from_slice(&st.state)
                    .map_err(|e| invalid(format!("bad structure state: {e}")))?;
                for (index, host) in state.hosts.iter().enumerate() {
                    // Host identity is the 1-based `HaloId` space used by
                    // `GalaxyState.halo_id` (the Vec index is 0-based).
                    let host_id = index as u64 + 1;
                    let mut properties = BTreeMap::new();
                    properties.insert("tree_seed".to_owned(), host.seed as f64);
                    properties.insert("last_mass_msun".to_owned(), host.last_mass_msun);
                    if let Some(z) = host.last_redshift {
                        properties.insert("last_redshift".to_owned(), z);
                    }
                    if let Some(z) = host.collapse_redshift {
                        properties.insert("collapse_redshift".to_owned(), z);
                    }
                    let mut labels = BTreeMap::new();
                    labels.insert(
                        "status".to_owned(),
                        if host.collapse_redshift.is_some() {
                            "collapsed".to_owned()
                        } else {
                            "growing".to_owned()
                        },
                    );
                    labels.insert(
                        "spatial_note".to_owned(),
                        "monte_carlo_eps_tree_host_no_spatial_anchor".to_owned(),
                    );
                    objects.push(ObjectRecord {
                        id: ObjectId {
                            category: ObjectCategory::MonteCarloHostHalo,
                            id: host_id,
                        },
                        name: format!("mc_host_{host_id}"),
                        model: identity.structure_model.clone(),
                        provenance: ProvenanceClass::ModelDerived,
                        resolution: ResolutionClass::UnresolvedModel,
                        spatial: SpatialInfo::unplaced(),
                        parents: Vec::new(),
                        events: Vec::new(),
                        properties,
                        labels,
                    });
                }
            }
            "star_formation" => {
                let state: GalaxyOperatorState = serde_json::from_slice(&st.state)
                    .map_err(|e| invalid(format!("bad star_formation state: {e}")))?;
                for g in &state.galaxies {
                    let mut properties = BTreeMap::new();
                    properties.insert("cold_gas_msun".to_owned(), g.cold_gas_msun);
                    properties.insert("hot_gas_msun".to_owned(), g.hot_gas_msun);
                    properties.insert("ejected_gas_msun".to_owned(), g.ejected_gas_msun);
                    properties.insert("stellar_mass_msun".to_owned(), g.stellar_mass_msun);
                    properties.insert("bulge_mass_msun".to_owned(), g.bulge_mass_msun);
                    properties.insert("smbh_mass_msun".to_owned(), g.smbh_mass_msun);
                    properties.insert("cold_metals_msun".to_owned(), g.cold_metals_msun);
                    properties.insert("hot_metals_msun".to_owned(), g.hot_metals_msun);
                    properties.insert("stellar_metals_msun".to_owned(), g.stellar_metals_msun);
                    properties.insert("ejected_metals_msun".to_owned(), g.ejected_metals_msun);
                    properties.insert("initial_baryon_msun".to_owned(), g.initial_baryon_msun);
                    properties.insert("initial_metals_msun".to_owned(), g.initial_metals_msun);
                    properties.insert("accreted_msun".to_owned(), g.accreted_msun);
                    properties.insert("accreted_metals_msun".to_owned(), g.accreted_metals_msun);
                    properties.insert("new_metals_msun".to_owned(), g.new_metals_msun);
                    let parents = std::iter::once(ObjectId {
                        category: ObjectCategory::MonteCarloHostHalo,
                        id: g.halo_id,
                    })
                    .chain(g.parents.iter().map(|p| ObjectId {
                        category: ObjectCategory::Galaxy,
                        id: *p,
                    }))
                    .collect();
                    let mut labels = BTreeMap::new();
                    labels.insert(
                        "spatial_note".to_owned(),
                        "semi_analytic_galaxy_no_spatial_anchor".to_owned(),
                    );
                    objects.push(ObjectRecord {
                        id: ObjectId {
                            category: ObjectCategory::Galaxy,
                            id: g.galaxy_id,
                        },
                        name: format!("galaxy_{}", g.galaxy_id),
                        model: identity.galaxy_model.clone(),
                        provenance: ProvenanceClass::ModelDerived,
                        resolution: ResolutionClass::UnresolvedModel,
                        spatial: SpatialInfo::unplaced(),
                        parents,
                        events: Vec::new(),
                        properties,
                        labels,
                    });
                }
            }
            "planets" => {
                let state: PlanetaryOperatorState = serde_json::from_slice(&st.state)
                    .map_err(|e| invalid(format!("bad planets state: {e}")))?;
                for sys in &state.sampled {
                    let system_id = sys.sf_ordinal;
                    let mut labels = BTreeMap::new();
                    labels.insert(
                        "sampling".to_owned(),
                        "representative_1_msun_zams_host".to_owned(),
                    );
                    labels.insert(
                        "spatial_note".to_owned(),
                        "sampled_host_no_spatial_anchor".to_owned(),
                    );
                    if sys.n_planets > sys.planets.len() {
                        labels.insert(
                            "individual_outcomes".to_owned(),
                            "unavailable_pre_stage_b_checkpoint".to_owned(),
                        );
                    }
                    let mut properties = BTreeMap::new();
                    properties.insert("n_planets".to_owned(), sys.n_planets as f64);
                    properties.insert("cold_z".to_owned(), sys.cold_z);
                    // The sampled stellar host (representative sample).
                    objects.push(ObjectRecord {
                        id: ObjectId {
                            category: ObjectCategory::StellarSystem,
                            id: system_id,
                        },
                        name: format!("sampled_host_{system_id}"),
                        model: identity.planetary_model.clone(),
                        provenance: ProvenanceClass::Estimated,
                        resolution: ResolutionClass::RepresentativeSample,
                        spatial: SpatialInfo::unplaced(),
                        parents: Vec::new(),
                        events: Vec::new(),
                        properties: properties.clone(),
                        labels: labels.clone(),
                    });
                    // The planetary system itself.
                    objects.push(ObjectRecord {
                        id: ObjectId {
                            category: ObjectCategory::PlanetarySystem,
                            id: system_id,
                        },
                        name: format!("planetary_system_{system_id}"),
                        model: identity.planetary_model.clone(),
                        provenance: ProvenanceClass::ModelDerived,
                        resolution: ResolutionClass::UnresolvedModel,
                        spatial: SpatialInfo::unplaced(),
                        parents: vec![ObjectId {
                            category: ObjectCategory::StellarSystem,
                            id: system_id,
                        }],
                        events: Vec::new(),
                        properties,
                        labels: {
                            let mut l = labels.clone();
                            l.remove("individual_outcomes");
                            l
                        },
                    });
                    // Individual calculated outcomes.
                    for p in &sys.planets {
                        let mut properties = BTreeMap::new();
                        properties.insert("mass_mearth".to_owned(), p.mass_mearth);
                        properties.insert("solid_mearth".to_owned(), p.solid_mearth);
                        properties.insert("gas_mearth".to_owned(), p.gas_mearth);
                        properties.insert("a_au".to_owned(), p.a_au);
                        properties.insert("isolation_mearth".to_owned(), p.isolation_mearth);
                        let mut plabels = BTreeMap::new();
                        plabels.insert("pathway".to_owned(), p.pathway.clone());
                        plabels.insert(
                            "gas_giant_condition".to_owned(),
                            p.gas_giant_condition.to_string(),
                        );
                        plabels.insert(
                            "spatial_note".to_owned(),
                            "host_unplaced_no_orbital_anchor".to_owned(),
                        );
                        objects.push(ObjectRecord {
                            id: ObjectId {
                                category: ObjectCategory::Planet,
                                id: p.planet_id,
                            },
                            name: format!("planet_{}", p.planet_id),
                            model: identity.planetary_model.clone(),
                            provenance: ProvenanceClass::ModelDerived,
                            resolution: ResolutionClass::UnresolvedModel,
                            spatial: SpatialInfo::unplaced(),
                            parents: vec![
                                ObjectId {
                                    category: ObjectCategory::PlanetarySystem,
                                    id: system_id,
                                },
                                ObjectId {
                                    category: ObjectCategory::StellarSystem,
                                    id: system_id,
                                },
                            ],
                            events: Vec::new(),
                            properties,
                            labels: plabels,
                        });
                    }
                }
            }
            "universe_coupling" => {
                coupling = Some(
                    serde_json::from_slice(&st.state)
                        .map_err(|e| invalid(format!("bad universe_coupling state: {e}")))?,
                );
            }
            other => {
                return Err(invalid(format!(
                    "unknown subgrid state kind `{other}` in observation export"
                )));
            }
        }
    }

    // --- star-formation episodes from the real history log ----------------
    if !envelope.payload.events_state.is_empty() {
        let log = EventLog::from_json_bytes(&envelope.payload.events_state)?;
        // Ordinal identity: emission ordinals are the stable episode ids
        // (recorded_ids maps ordinal → history event id).
        let ordinal_by_event: HashMap<u64, u64> = coupling
            .as_ref()
            .map(|c| {
                c.recorded_ids
                    .iter()
                    .map(|(ordinal, id)| (id.get(), *ordinal))
                    .collect()
            })
            .unwrap_or_default();
        for e in log.events() {
            if let EventKind::GalaxyStarFormation {
                galaxy_id,
                formed_mass_msun,
                sfr_msun_yr,
                mean_metallicity_z,
            } = &e.event
            {
                let ordinal = *ordinal_by_event.get(&e.id.get()).ok_or_else(|| {
                    invalid(format!(
                        "star-formation event {} has no emission ordinal (identity would be fabricated)",
                        e.id.get()
                    ))
                })?;
                let mut properties = BTreeMap::new();
                properties.insert("formed_mass_msun".to_owned(), *formed_mass_msun);
                properties.insert("sfr_msun_yr".to_owned(), *sfr_msun_yr);
                properties.insert("cold_z".to_owned(), *mean_metallicity_z);
                objects.push(ObjectRecord {
                    id: ObjectId {
                        category: ObjectCategory::StarFormationEpisode,
                        id: ordinal,
                    },
                    name: format!("sf_episode_{ordinal}"),
                    model: identity.galaxy_model.clone(),
                    provenance: ProvenanceClass::ModelDerived,
                    resolution: ResolutionClass::UnresolvedModel,
                    spatial: SpatialInfo::unplaced(),
                    parents: vec![ObjectId {
                        category: ObjectCategory::Galaxy,
                        id: *galaxy_id,
                    }],
                    events: vec![EventRef {
                        event_id: e.id.get(),
                        kind: "galaxy_star_formation".to_owned(),
                    }],
                    properties,
                    labels: BTreeMap::new(),
                });
            }
        }
    }

    let mut export = ObservationExportV1 {
        schema_version: cosmogenesis_storage::OBSERVATION_EXPORT_SCHEMA_VERSION,
        simulation_name: meta.universe_name.clone(),
        config_sha256: meta.config_sha256.clone(),
        snapshot_payload_sha256: envelope.payload_sha256.clone(),
        step: state.step.get(),
        scale_factor: a,
        redshift: if a > 0.0 { 1.0 / a - 1.0 } else { 0.0 },
        cosmic_time_s: state.cosmic_time.map(|t| t.as_seconds()),
        cosmology: cosmogenesis_storage::CosmologyIdentity {
            h0_km_s_mpc: cosmo.h0().as_km_s_mpc(),
            omega_m: cosmo.omega_m().get(),
            omega_lambda: cosmo.omega_lambda().get(),
            omega_k: cosmo.omega_k().get(),
        },
        model_identity: identity.clone(),
        objects,
    };
    export.sort_objects();
    export.validate().map_err(|e| match e {
        ObservationError::Invalid(m) => invalid(format!("observation export contract: {m}")),
        other => invalid(other.to_string()),
    })?;
    Ok(export)
}

/// Adds only the particle-derived Path A galaxy states belonging to the
/// current snapshot to an existing observation export. Historical states stay
/// in `ParticleGalaxyHistoryV1` for trajectory queries; no interpolation or
/// EPS record is rewritten by this adapter.
pub fn attach_particle_galaxies(
    export: &mut ObservationExportV1,
    lineage: &cosmogenesis_structure::HaloLineageV1,
    history: &crate::ParticleGalaxyHistoryV1,
) -> Result<(), EngineError> {
    if history.source_lineage_sha256 != lineage.lineage_sha256 {
        return Err(invalid(
            "Path A galaxy history does not match supplied lineage digest",
        ));
    }
    let candidates: Vec<usize> = lineage
        .catalogs
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            let exact_digest = c.snapshot_payload_sha256 == export.snapshot_payload_sha256;
            let same_sample_identity = c.config_sha256 == export.config_sha256
                && c.step == export.step
                && c.scale_factor == export.scale_factor;
            (exact_digest || same_sample_identity).then_some(i)
        })
        .collect();
    let [ci] = candidates.as_slice() else {
        return Err(invalid(
            "current snapshot does not uniquely match lineage provenance",
        ));
    };
    let ci = *ci;
    let existing: std::collections::BTreeSet<ObjectId> =
        export.objects.iter().map(|o| o.id).collect();
    for state in history.states.iter().filter(|s| s.host_catalog_index == ci) {
        let host_id = ObjectId {
            category: ObjectCategory::FofHalo,
            id: state.host_halo_id,
        };
        if !existing.contains(&host_id) {
            return Err(invalid(
                "Path A galaxy host is absent from current FoF observation export",
            ));
        }
        let id = state
            .galaxy_id
            .checked_add(crate::PATH_A_GALAXY_ID_BASE)
            .filter(|id| *id <= 9_007_199_254_740_991)
            .ok_or_else(|| {
                invalid("Path A galaxy ID namespace overflow or unsafe browser integer")
            })?;
        let galaxy_id = ObjectId {
            category: ObjectCategory::Galaxy,
            id,
        };
        if existing.contains(&galaxy_id) || export.objects.iter().any(|o| o.id == galaxy_id) {
            return Err(invalid("Path A galaxy ID collision"));
        }
        let mut properties = std::collections::BTreeMap::new();
        properties.insert("host_mass_kg".to_owned(), state.host_mass_kg);
        properties.insert(
            "modeled_accreted_baryons_msun".to_owned(),
            state.modeled_accreted_baryons_msun,
        );
        properties.insert("stellar_mass_msun".to_owned(), state.stellar_mass_msun);
        properties.insert("cold_gas_msun".to_owned(), state.cold_gas_msun);
        properties.insert("hot_gas_msun".to_owned(), state.hot_gas_msun);
        properties.insert("ejected_gas_msun".to_owned(), state.ejected_gas_msun);
        properties.insert("smbh_mass_msun".to_owned(), state.smbh_mass_msun);
        if let Some(v) = state.sfr_msun_yr {
            properties.insert("sfr_msun_yr".to_owned(), v);
        }
        if let Some(v) = state.velocity_peculiar_m_s {
            for (i, x) in v.iter().enumerate() {
                properties.insert(format!("velocity_peculiar_{i}_m_s"), *x);
            }
        }
        let mut labels = std::collections::BTreeMap::new();
        labels.insert("pathway".to_owned(), state.pathway.clone());
        labels.insert(
            "source_catalog_sha256".to_owned(),
            lineage.catalogs[ci].catalog_sha256.clone(),
        );
        labels.insert(
            "source_snapshot_payload_sha256".to_owned(),
            lineage.catalogs[ci].snapshot_payload_sha256.clone(),
        );
        labels.insert("galaxy_class".to_owned(), "central_model_record".to_owned());
        labels.insert("model_state".to_owned(), state.model_state.clone());
        labels.insert(
            "formation_status".to_owned(),
            match state.model_state.as_str() {
                "modeled_stellar_content" => "modeled_stellar_content_present",
                "modeled_gas_reservoirs_no_stellar_content" => "modeled_gas_present_no_stars",
                _ => "initialized_model_no_modeled_baryons",
            }
            .to_owned(),
        );
        labels.insert(
            "position_provenance".to_owned(),
            state.position_provenance.clone(),
        );
        labels.insert(
            "motion_interpretation".to_owned(),
            state.motion_interpretation.clone(),
        );
        labels.insert("simulation_step".to_owned(), state.step.to_string());
        labels.insert("scale_factor".to_owned(), state.scale_factor.to_string());
        if let Some(z) = state.redshift {
            labels.insert("redshift".to_owned(), z.to_string());
        }
        if let Some(t) = state.cosmic_time_s {
            labels.insert("cosmic_time_s".to_owned(), t.to_string());
        }
        export.objects.push(ObjectRecord {
            id: galaxy_id,
            name: format!(
                "path_a_{}_{}",
                if state.model_state == "modeled_stellar_content" {
                    "central_galaxy"
                } else {
                    "central_model_state"
                },
                state.galaxy_id
            ),
            model: state.pathway.clone(),
            provenance: ProvenanceClass::ModelDerived,
            resolution: ResolutionClass::UnresolvedModel,
            spatial: SpatialInfo::placed(
                PositionSource::HaloTrackingApproximation,
                state.position_m,
            )
            .map_err(|e| invalid(e.to_string()))?,
            parents: vec![host_id],
            events: Vec::new(),
            properties,
            labels,
        });
    }
    export.objects.sort_by_key(|o| o.id);
    export.validate().map_err(|e| invalid(e.to_string()))
}
