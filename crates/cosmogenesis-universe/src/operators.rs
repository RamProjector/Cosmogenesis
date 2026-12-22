//! Phase 9 multi-rate operator adapters: the astrophysical causal chain
//! **structure → galaxies → planets** executed inside the engine's unified
//! [`cosmogenesis_engine::operators::OperatorScheduler`]
//! (CORE_REQUIREMENTS D2.8 closure).
//!
//! Causality is carried by real data: merger-tree halo-mass growth feeds
//! [`evolve_galaxy`], whose
//! star formation and cold-gas metallicity feed planetary-system formation
//! ([`from_star`](cosmogenesis_planetary::disk::ProtoplanetaryDisk::from_star)
//! + [`form_planetary_system`]).
//!
//! Every operator is restartable through [`SubgridOperator::export_state`] /
//!   [`import_state`](SubgridOperator::import_state) (deterministic
//!   regeneration of trees from stored seeds).
//!
//! Events are **condition-triggered from real results only** (R1): tree-level
//! halos have no particle-level observables, so the structure operator emits
//! no particle-style events (fabricating velocity dispersions would violate
//! R1) and reports its observable halo growth in shared state instead.

use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

use cosmogenesis_core::EventId;
use cosmogenesis_core::identifiers::HaloId;
use cosmogenesis_core::metadata::ModelKind;
use cosmogenesis_engine::EngineError;
use cosmogenesis_engine::events::{EventKind, ModelLabel, ObjectRef};
use cosmogenesis_engine::operators::{FrameInfo, OperatorKind, SubgridOperator};
use cosmogenesis_galaxies::enrichment::EnrichmentModel;
use cosmogenesis_galaxies::evolve::evolve_galaxy;
use cosmogenesis_galaxies::galaxy::Galaxy;
use cosmogenesis_galaxies::halo::HostHalo;
use cosmogenesis_galaxies::params::GalaxyParams;
use cosmogenesis_planetary::disk::{DiskConfig, ProtoplanetaryDisk};
use cosmogenesis_planetary::formation::{FormationConfig, form_planetary_system};

use cosmogenesis_structure::merger_tree::{MergerTree, MergerTreeConfig, generate_merger_tree};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::SeedableRng;
use serde::{Deserialize, Serialize};

/// Seconds per Julian year (core `GYR_S / 1e9`, consistent with the pinned
/// stellar contracts).
pub const YEAR_S: f64 = 3.155_76e7;

/// Halo-mass growth delivered by the structure operator for one host at one
/// synchronization point.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HaloDelta {
    /// Host slot index (registration order of the operator's hosts).
    pub host_index: u64,
    /// Main-progenitor halo mass at this redshift, solar masses.
    pub total_mass_msun: f64,
    /// Mass grown since the previous synchronization, solar masses.
    pub delta_mass_msun: f64,
    /// Redshift of the synchronization point.
    pub redshift: f64,
}

/// Star formation produced by the galaxy operator at one synchronization.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StarFormationRecord {
    /// Emission ordinal (deterministic event ordering / citation target).
    pub ordinal: u64,
    /// Galaxy in which the stars formed.
    pub galaxy_id: u64,
    /// Stellar mass formed this step, solar masses (before recycling).
    pub formed_msun: f64,
    /// Star-formation rate this step, solar masses per year.
    pub sfr_msun_yr: f64,
    /// Metallicity `Z` of the star-forming cold gas.
    pub cold_z: f64,
}

/// A queued event awaiting recording into the engine
/// [`EventLog`](cosmogenesis_engine::events::EventLog) by the
/// coupler. Citations use emission ordinals; the coupler resolves them to
/// [`EventId`]s in strict ordinal order (a
/// citation always targets an earlier emission).
#[derive(Debug, Clone, PartialEq)]
pub struct PendingEmission {
    /// Emission ordinal (deterministic).
    pub ordinal: u64,
    /// Event payload.
    pub event: EventKind,
    /// Object the event refers to.
    pub object: ObjectRef,
    /// Physical trigger that fired.
    pub trigger: String,
    /// Model responsible.
    pub model: ModelLabel,
    /// Ordinals of causal predecessor emissions.
    pub cites: Vec<u64>,
}

/// Shared coupling state passed between operators (AMUSE-style parallel
/// coupling: each model writes its own attributes under the global clock).
#[derive(Debug, Default)]
pub struct UniverseShared {
    /// Halo growth written by the structure operator, consumed by the galaxy
    /// operator at its own cadence.
    pub halo_deltas: Vec<HaloDelta>,
    /// Star-formation results consumed by the planetary operator.
    pub recent_sf: VecDeque<StarFormationRecord>,
    /// Emissions awaiting recording into the engine event log.
    pub pending: Vec<PendingEmission>,
    /// Next emission ordinal to assign.
    pub next_ordinal: u64,
    /// Cumulative formed stellar mass across all galaxies (observable).
    pub total_formed_msun: f64,
    /// Cumulative returned (enriched) mass across all galaxies (observable).
    pub total_enriched_msun: f64,
    /// Persistent emission-ordinal → recorded [`EventId`] map (citation
    /// resolution spans drain batches and checkpoints). Lives in shared
    /// state so the `universe_coupling` bookkeeping operator can export and
    /// import it through normal engine checkpoints.
    pub recorded_ids: std::collections::BTreeMap<u64, EventId>,
}

impl UniverseShared {
    /// Assigns the next emission ordinal.
    pub fn next_ordinal(&mut self) -> u64 {
        let o = self.next_ordinal;
        self.next_ordinal = self.next_ordinal.saturating_add(1);
        o
    }
}

/// Shared handle type.
pub type Shared = Arc<Mutex<UniverseShared>>;

pub(crate) fn lock_shared(
    shared: &Shared,
) -> Result<std::sync::MutexGuard<'_, UniverseShared>, EngineError> {
    shared
        .lock()
        .map_err(|_| EngineError::InvalidConfig("universe shared state poisoned".to_owned()))
}

/// Bookkeeping operator carrying the shared coupling state so normal engine
/// checkpoints preserve it (serialized as the `universe_coupling` subgrid
/// state). Its physics advance is a no-op; its only job is deterministic
/// state export/import of [`crate::SharedStateSerde`].
#[derive(Debug)]
pub struct CouplingStateOperator {
    shared: Shared,
}

impl CouplingStateOperator {
    /// Builds the operator over the given shared state handle.
    #[must_use]
    pub const fn new(shared: Shared) -> Self {
        Self { shared }
    }
}

impl SubgridOperator for CouplingStateOperator {
    fn kind(&self) -> OperatorKind {
        OperatorKind::UniverseCoupling
    }

    fn sync_interval(&self) -> u64 {
        1
    }

    fn advance(
        &mut self,
        _step: u64,
        _elapsed_s: f64,
        _frame: &FrameInfo,
    ) -> Result<(), EngineError> {
        Ok(())
    }

    fn export_state(&self) -> Option<Vec<u8>> {
        let state = crate::SharedStateSerde::from_shared(&self.shared).ok()?;
        serde_json::to_vec(&state).ok()
    }

    fn import_state(&mut self, state: &[u8]) -> Result<(), EngineError> {
        if state.is_empty() {
            return Err(invalid("universe_coupling state must not be empty"));
        }
        let parsed: crate::SharedStateSerde = serde_json::from_slice(state)
            .map_err(|e| invalid(format!("bad universe_coupling state: {e}")))?;
        parsed.apply_to(&self.shared)
    }
}

fn invalid(msg: impl Into<String>) -> EngineError {
    EngineError::InvalidConfig(msg.into())
}

/// Deterministic construction fingerprint (FNV-1a over f64 bits + ids).
fn fingerprint64(parts: &[f64], ids: &[u64]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut mix = |b: u64| {
        h ^= b;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    };
    for p in parts {
        mix(p.to_bits());
    }
    for i in ids {
        mix(*i);
    }
    h
}

// ---------------------------------------------------------------------------
// Structure operator
// ---------------------------------------------------------------------------

/// Per-host bookkeeping of the structure operator.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StructureHostState {
    /// Seed of this host's Monte Carlo merger tree.
    pub seed: u64,
    /// Redshift at the previous synchronization (`None` before the first
    /// — the value is `Option` so the persisted state round-trips exactly;
    /// a missing value is never defaulted).
    pub last_redshift: Option<f64>,
    /// Main-progenitor mass at the previous synchronization, solar masses.
    pub last_mass_msun: f64,
    /// `Some(z)` once the host crossed the collapse mass threshold.
    pub collapse_redshift: Option<f64>,
}

/// Serializable state of [`HaloStructureOperator`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StructureOperatorState {
    /// Construction fingerprint (refused on mismatch at import).
    pub fingerprint: u64,
    /// Per-host bookkeeping.
    pub hosts: Vec<StructureHostState>,
    /// Number of executed advances.
    pub advances: u64,
}

/// Large-scale-structure adapter: Monte Carlo EPS merger trees grown from the
/// simulation's cosmology, reporting main-progenitor halo-mass growth at each
/// synchronization point.
#[derive(Debug)]
pub struct HaloStructureOperator {
    template: MergerTreeConfig,
    threshold_msun: f64,
    interval: u64,
    shared: Shared,
    trees: Vec<MergerTree>,
    hosts: Vec<StructureHostState>,
    advances: u64,
}

/// Main-progenitor mass assembled at redshift `z_target`: the mass of the
/// first-progenitor chain node with the smallest redshift `>= z_target`
/// (documented step-function interpolation over discrete tree levels;
/// the root mass is returned when `z_target` is below every node).
#[must_use]
pub fn main_progenitor_mass_at_z(tree: &MergerTree, z_target: f64) -> f64 {
    let mut idx = tree.root;
    loop {
        let node = &tree.nodes[idx];
        if node.redshift >= z_target {
            return node.mass_msun;
        }
        match node.progenitors.first() {
            Some(&p) => idx = p,
            None => return node.mass_msun,
        }
    }
}

impl HaloStructureOperator {
    /// Builds the operator: one merger tree per host seed.
    ///
    /// # Errors
    ///
    /// Propagates tree-generation errors.
    pub fn new(
        template: MergerTreeConfig,
        seeds: &[u64],
        threshold_msun: f64,
        interval: u64,
        shared: Shared,
    ) -> Result<Self, EngineError> {
        if interval == 0 {
            return Err(invalid("structure sync_interval must be >= 1"));
        }
        if seeds.is_empty() {
            return Err(invalid("structure operator needs at least one host seed"));
        }
        let mut trees = Vec::with_capacity(seeds.len());
        let mut hosts = Vec::with_capacity(seeds.len());
        for &seed in seeds {
            let mut rng = ChaCha20Rng::seed_from_u64(seed);
            trees.push(generate_merger_tree(&template, &mut rng)?);
            hosts.push(StructureHostState {
                seed,
                last_redshift: None,
                last_mass_msun: 0.0,
                collapse_redshift: None,
            });
        }
        Ok(Self {
            template,
            threshold_msun,
            interval,
            shared,
            trees,
            hosts,
            advances: 0,
        })
    }

    fn fingerprint(&self) -> u64 {
        let t = &self.template;
        fingerprint64(
            &[
                t.host_mass_msun,
                t.host_redshift,
                t.end_redshift,
                t.mass_resolution_msun,
                t.smooth_accretion_frac,
                t.delta_omega,
                t.collapse_threshold,
                t.omega_m,
                t.omega_lambda,
                self.threshold_msun,
                self.interval as f64,
            ],
            &self.hosts.iter().map(|h| h.seed).collect::<Vec<_>>(),
        )
    }

    /// Snapshot of host bookkeeping (observable access for tests/diagnostics).
    #[must_use]
    pub fn host_states(&self) -> &[StructureHostState] {
        &self.hosts
    }
}

impl SubgridOperator for HaloStructureOperator {
    fn kind(&self) -> OperatorKind {
        OperatorKind::Structure
    }

    fn sync_interval(&self) -> u64 {
        self.interval
    }

    fn advance(
        &mut self,
        _step: u64,
        _elapsed_s: f64,
        frame: &FrameInfo,
    ) -> Result<(), EngineError> {
        let z = 1.0 / frame.scale_factor - 1.0;
        let mut deltas = Vec::new();
        for (i, host) in self.hosts.iter_mut().enumerate() {
            let m = main_progenitor_mass_at_z(&self.trees[i], z);
            let dm = if host.last_mass_msun.is_finite() {
                f64::max(0.0, m - host.last_mass_msun)
            } else {
                0.0
            };
            if host.collapse_redshift.is_none() && m >= self.threshold_msun {
                host.collapse_redshift = Some(z);
            }
            host.last_redshift = Some(z);
            host.last_mass_msun = m;
            deltas.push(HaloDelta {
                host_index: i as u64,
                total_mass_msun: m,
                delta_mass_msun: dm,
                redshift: z,
            });
        }
        self.advances = self.advances.saturating_add(1);
        let mut shared = lock_shared(&self.shared)?;
        shared.halo_deltas = deltas;
        Ok(())
    }

    fn export_state(&self) -> Option<Vec<u8>> {
        let state = StructureOperatorState {
            fingerprint: self.fingerprint(),
            hosts: self.hosts.clone(),
            advances: self.advances,
        };
        Some(serde_json::to_vec(&state).unwrap_or_default())
    }

    fn import_state(&mut self, state: &[u8]) -> Result<(), EngineError> {
        let parsed: StructureOperatorState = serde_json::from_slice(state)
            .map_err(|e| invalid(format!("bad structure state: {e}")))?;
        if parsed.fingerprint != self.fingerprint() {
            return Err(invalid("structure state fingerprint mismatch"));
        }
        self.hosts = parsed.hosts;
        self.advances = parsed.advances;
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Galaxy operator
// ---------------------------------------------------------------------------

/// Serializable per-galaxy state (mirrors [`Galaxy`] fields exactly).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GalaxyState {
    /// Galaxy identifier.
    pub galaxy_id: u64,
    /// Host halo identifier.
    pub halo_id: u64,
    /// Cold gas mass, solar masses.
    pub cold_gas_msun: f64,
    /// Hot gas mass, solar masses.
    pub hot_gas_msun: f64,
    /// Ejected gas mass, solar masses.
    pub ejected_gas_msun: f64,
    /// Stellar mass, solar masses.
    pub stellar_mass_msun: f64,
    /// Bulge mass, solar masses.
    pub bulge_mass_msun: f64,
    /// SMBH mass, solar masses.
    pub smbh_mass_msun: f64,
    /// Cold metals, solar masses.
    pub cold_metals_msun: f64,
    /// Hot metals, solar masses.
    pub hot_metals_msun: f64,
    /// Stellar metals, solar masses.
    pub stellar_metals_msun: f64,
    /// Ejected metals, solar masses.
    pub ejected_metals_msun: f64,
    /// Initial baryon mass, solar masses.
    pub initial_baryon_msun: f64,
    /// Initial metal mass, solar masses.
    pub initial_metals_msun: f64,
    /// Cumulative accreted mass, solar masses.
    pub accreted_msun: f64,
    /// Cumulative accreted metals, solar masses.
    pub accreted_metals_msun: f64,
    /// Cumulative newly produced metals, solar masses.
    pub new_metals_msun: f64,
    /// Merger parent galaxy identifiers.
    pub parents: Vec<u64>,
}

/// Serializable state of [`GalaxyOperator`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GalaxyOperatorState {
    /// Construction fingerprint.
    pub fingerprint: u64,
    /// Per-galaxy states.
    pub galaxies: Vec<GalaxyState>,
    /// Advances executed.
    pub advances: u64,
}

/// Semi-analytic galaxy adapter: consumes halo growth, evolves one galaxy per
/// host through the real [`evolve_galaxy`] step, and emits condition-triggered
/// star-formation and enrichment events.
#[derive(Debug)]
pub struct GalaxyOperator {
    interval: u64,
    shared: Shared,
    galaxies: Vec<Galaxy>,
    halos: Vec<(u64, f64)>,
    last_halo_mass_msun: Vec<f64>,
    advances: u64,
    /// Count of `HaloDelta` records skipped because their total mass was
    /// non-positive/non-finite (M0-04: invalid upstream records are skipped
    /// EXPLICITLY and counted — never replaced by a fabricated mass).
    invalid_host_mass_deltas: u64,
}

impl GalaxyOperator {
    /// Builds one galaxy per host slot.
    #[must_use]
    pub fn new(n_hosts: u64, interval: u64, shared: Shared) -> Self {
        let galaxies = (0..n_hosts)
            .map(|i| Galaxy::new(i + 1, HaloId::new(i + 1)))
            .collect();
        let halos = (0..n_hosts).map(|i| (i + 1, 0.0_f64)).collect();
        Self {
            interval,
            shared,
            galaxies,
            halos,
            last_halo_mass_msun: vec![0.0; n_hosts as usize],
            advances: 0,
            invalid_host_mass_deltas: 0,
        }
    }

    /// Count of `HaloDelta` records skipped as invalid (non-positive or
    /// non-finite total halo mass) — M0-04 observability.
    #[must_use]
    pub fn invalid_host_mass_deltas(&self) -> u64 {
        self.invalid_host_mass_deltas
    }

    fn fingerprint(&self) -> u64 {
        fingerprint64(
            &[self.interval as f64],
            &self
                .galaxies
                .iter()
                .map(|g| g.galaxy_id)
                .collect::<Vec<_>>(),
        )
    }

    fn to_state(&self) -> GalaxyOperatorState {
        let galaxies = self
            .galaxies
            .iter()
            .map(|g| GalaxyState {
                galaxy_id: g.galaxy_id,
                halo_id: g.host_halo_id.get(),
                cold_gas_msun: g.cold_gas_msun,
                hot_gas_msun: g.hot_gas_msun,
                ejected_gas_msun: g.ejected_gas_msun,
                stellar_mass_msun: g.stellar_mass_msun,
                bulge_mass_msun: g.bulge_mass_msun,
                smbh_mass_msun: g.smbh_mass_msun,
                cold_metals_msun: g.cold_metals_msun,
                hot_metals_msun: g.hot_metals_msun,
                stellar_metals_msun: g.stellar_metals_msun,
                ejected_metals_msun: g.ejected_metals_msun,
                initial_baryon_msun: g.initial_baryon_msun,
                initial_metals_msun: g.initial_metals_msun,
                accreted_msun: g.accreted_msun,
                accreted_metals_msun: g.accreted_metals_msun,
                new_metals_msun: g.new_metals_msun,
                parents: g.parents.clone(),
            })
            .collect();
        GalaxyOperatorState {
            fingerprint: self.fingerprint(),
            galaxies,
            advances: self.advances,
        }
    }

    fn apply_state(&mut self, s: &GalaxyOperatorState) -> Result<(), EngineError> {
        if s.fingerprint != self.fingerprint() {
            return Err(invalid("galaxy state fingerprint mismatch"));
        }
        if s.galaxies.len() != self.galaxies.len() {
            return Err(invalid("galaxy state count mismatch"));
        }
        for (g, st) in self.galaxies.iter_mut().zip(s.galaxies.iter()) {
            g.cold_gas_msun = st.cold_gas_msun;
            g.hot_gas_msun = st.hot_gas_msun;
            g.ejected_gas_msun = st.ejected_gas_msun;
            g.stellar_mass_msun = st.stellar_mass_msun;
            g.bulge_mass_msun = st.bulge_mass_msun;
            g.smbh_mass_msun = st.smbh_mass_msun;
            g.cold_metals_msun = st.cold_metals_msun;
            g.hot_metals_msun = st.hot_metals_msun;
            g.stellar_metals_msun = st.stellar_metals_msun;
            g.ejected_metals_msun = st.ejected_metals_msun;
            g.initial_baryon_msun = st.initial_baryon_msun;
            g.initial_metals_msun = st.initial_metals_msun;
            g.accreted_msun = st.accreted_msun;
            g.accreted_metals_msun = st.accreted_metals_msun;
            g.new_metals_msun = st.new_metals_msun;
            g.parents.clone_from(&st.parents);
        }
        self.advances = s.advances;
        Ok(())
    }
}

impl SubgridOperator for GalaxyOperator {
    fn kind(&self) -> OperatorKind {
        OperatorKind::StarFormation
    }

    fn sync_interval(&self) -> u64 {
        self.interval
    }

    fn advance(
        &mut self,
        _step: u64,
        elapsed_s: f64,
        frame: &FrameInfo,
    ) -> Result<(), EngineError> {
        let dt_yr = elapsed_s / YEAR_S;
        if dt_yr <= 0.0 {
            return Ok(());
        }
        let mut shared = lock_shared(&self.shared)?;
        let deltas = std::mem::take(&mut shared.halo_deltas);
        let mut emissions = Vec::new();
        for d in deltas {
            let slot = d.host_index as usize;
            if slot >= self.galaxies.len() {
                continue;
            }
            // M0-04: `HaloDelta::total_mass_msun` is a physical halo total; a
            // non-positive or non-finite value is an invalid upstream record.
            // Skip it EXPLICITLY and count it — never silently substitute a
            // fabricated mass (the pre-fix code replaced invalid masses with
            // 1.0e10 M☉). Regression:
            // `m0_regressions::galaxy_invalid_halo_mass_is_never_fabricated`.
            if !(d.total_mass_msun.is_finite() && d.total_mass_msun > 0.0) {
                self.invalid_host_mass_deltas += 1;
                continue;
            }
            let mass = d.total_mass_msun;
            let rvir_kpc = 250.0 * (mass / 1.0e12).powf(1.0 / 3.0);
            let halo = HostHalo::new(HaloId::new(self.halos[slot].0), mass, d.redshift, rvir_kpc)?;
            self.halos[slot].1 = mass;
            self.last_halo_mass_msun[slot] = mass;
            let params = GalaxyParams::default();
            let enrichment = EnrichmentModel::from_imf_yields(1.0e4)?;
            let out = evolve_galaxy(
                &mut self.galaxies[slot],
                &halo,
                dt_yr,
                d.delta_mass_msun,
                &enrichment,
                &params,
            )?;
            shared.total_formed_msun += out.formed_msun;
            shared.total_enriched_msun += out.returned_msun + out.new_metal_mass_msun;
            let cold_z = self.galaxies[slot].cold_metallicity_z();
            if out.triggers.stars_formed {
                let ordinal = shared.next_ordinal();
                shared.recent_sf.push_back(StarFormationRecord {
                    ordinal,
                    galaxy_id: self.galaxies[slot].galaxy_id,
                    formed_msun: out.formed_msun,
                    sfr_msun_yr: out.sfr_msun_yr,
                    cold_z,
                });
                emissions.push(PendingEmission {
                    ordinal,
                    event: EventKind::GalaxyStarFormation {
                        galaxy_id: self.galaxies[slot].galaxy_id,
                        formed_mass_msun: out.formed_msun,
                        sfr_msun_yr: out.sfr_msun_yr,
                        mean_metallicity_z: cold_z,
                    },
                    object: ObjectRef::Galaxy {
                        galaxy_id: self.galaxies[slot].galaxy_id,
                    },
                    trigger: "kennicutt_schmidt_reservoir_satisfied".to_owned(),
                    model: ModelLabel {
                        kind: ModelKind::SemiAnalytic,
                        name: "galaxy_evolve_step".to_owned(),
                    },
                    cites: Vec::new(),
                });
            }
            if out.triggers.enrichment_applied {
                let ordinal = shared.next_ordinal();
                emissions.push(PendingEmission {
                    ordinal,
                    event: EventKind::EnrichmentApplied {
                        returned_mass_kg: (out.returned_msun + out.new_metal_mass_msun)
                            * cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG,
                        new_metallicity_z: cold_z,
                    },
                    object: ObjectRef::Galaxy {
                        galaxy_id: self.galaxies[slot].galaxy_id,
                    },
                    trigger: "stellar_yields_returned_enriched_ejecta".to_owned(),
                    model: ModelLabel {
                        kind: ModelKind::SemiAnalytic,
                        name: "galaxy_evolve_step".to_owned(),
                    },
                    cites: Vec::new(),
                });
            }
            let _ = frame;
        }
        shared.pending.extend(emissions);
        self.advances = self.advances.saturating_add(1);
        Ok(())
    }

    fn export_state(&self) -> Option<Vec<u8>> {
        serde_json::to_vec(&self.to_state()).ok()
    }

    fn import_state(&mut self, state: &[u8]) -> Result<(), EngineError> {
        let parsed: GalaxyOperatorState =
            serde_json::from_slice(state).map_err(|e| invalid(format!("bad galaxy state: {e}")))?;
        self.apply_state(&parsed)
    }
}

// ---------------------------------------------------------------------------
// Planetary operator
// ---------------------------------------------------------------------------

/// One calculated planet outcome preserved from
/// `form_planetary_system`
/// (Stage B: individual formation results are retained in the persistent
/// planetary state, never discarded).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlanetOutcome {
    /// Global planet identifier (deterministic counter, stable across
    /// checkpoint/restore).
    pub planet_id: u64,
    /// Total mass, Earth masses (solid + envelope).
    pub mass_mearth: f64,
    /// Solid (core) mass, Earth masses.
    pub solid_mearth: f64,
    /// Gas-envelope mass, Earth masses (0 for terrestrial/icy).
    pub gas_mearth: f64,
    /// Semimajor axis, AU.
    pub a_au: f64,
    /// Isolation mass that triggered formation, Earth masses.
    pub isolation_mearth: f64,
    /// Formation pathway label (matches `EventKind::PlanetFormed.pathway`).
    pub pathway: String,
    /// `true` when the Hayashi gas-giant condition was satisfied.
    pub gas_giant_condition: bool,
}

/// One sampled planetary system (documented sampling: a representative
/// `1 M☉` ZAMS host per star-formation episode).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SampledSystem {
    /// Ordinal of the star-formation episode sampled.
    pub sf_ordinal: u64,
    /// Cold-gas metallicity `Z` the disk inherited.
    pub cold_z: f64,
    /// Host star age in seconds recorded at disk creation (the third
    /// `ProtoplanetaryDisk::from_star` argument; `0.0` for the documented
    /// ZAMS sampling host). Dimensional regression target of M0-03: this
    /// slot must hold SECONDS, never a luminosity in `L☉`.
    #[serde(default)]
    pub host_age_s: f64,
    /// Number of planets formed.
    pub n_planets: usize,
    /// Individual calculated planet outcomes. Empty for checkpoints written
    /// before Stage B (migration: `n_planets` is preserved and the export
    /// marks individual outcomes as unavailable — never fabricated).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub planets: Vec<PlanetOutcome>,
}

/// Serializable state of [`PlanetaryOperator`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlanetaryOperatorState {
    /// Construction fingerprint.
    pub fingerprint: u64,
    /// Highest star-formation ordinal already consumed.
    pub last_consumed_ordinal: u64,
    /// Planets formed per consumed episode (in order).
    pub sampled: Vec<SampledSystem>,
    /// Running planet identifier counter.
    pub next_planet_id: u64,
}

/// Planetary-system formation adapter: consumes star-formation results and
/// forms sampled planetary systems through the real formation chain
/// (stellar track luminosity → disk → isolation masses), emitting
/// condition-triggered [`EventKind::PlanetFormed`] events that cite their
/// star-formation cause.
#[derive(Debug)]
pub struct PlanetaryOperator {
    interval: u64,
    shared: Shared,
    last_consumed_ordinal: u64,
    sampled: Vec<SampledSystem>,
    next_planet_id: u64,
}

impl PlanetaryOperator {
    /// Builds the operator.
    #[must_use]
    pub fn new(interval: u64, shared: Shared) -> Self {
        Self {
            interval,
            shared,
            last_consumed_ordinal: 0,
            sampled: Vec::new(),
            next_planet_id: 1,
        }
    }

    fn fingerprint(&self) -> u64 {
        fingerprint64(&[self.interval as f64], &[])
    }

    /// Sampled systems formed so far (observable access).
    #[must_use]
    pub fn sampled(&self) -> &[SampledSystem] {
        &self.sampled
    }
}

impl SubgridOperator for PlanetaryOperator {
    fn kind(&self) -> OperatorKind {
        OperatorKind::Planets
    }

    fn sync_interval(&self) -> u64 {
        self.interval
    }

    fn advance(
        &mut self,
        _step: u64,
        _elapsed_s: f64,
        _frame: &FrameInfo,
    ) -> Result<(), EngineError> {
        let mut shared = lock_shared(&self.shared)?;
        let mut emissions = Vec::new();
        let mut formed_systems = Vec::new();
        while let Some(sf) = shared.recent_sf.front() {
            if sf.ordinal <= self.last_consumed_ordinal {
                shared.recent_sf.pop_front();
                continue;
            }
            let sf = *sf;
            shared.recent_sf.pop_front();
            self.last_consumed_ordinal = sf.ordinal;
            if sf.formed_msun <= 0.0 {
                continue;
            }
            // Documented sampling: a representative 1 M☉ ZAMS host whose disk
            // inherits the star-forming cold-gas metallicity (R1: the metals
            // are the real enrichment result; the host mass is an explicit
            // sampling choice, not a fabricated measurement). M0-03: the
            // third `from_star` argument is the stellar age in SECONDS (0 for
            // this zero-age host) — `from_star` derives the luminosity from
            // (mass, Z, age) itself. The pre-fix call passed a luminosity in
            // L☉ into the age slot (dimensional defect; regression:
            // `m0_regressions::planetary_host_age_slot_holds_seconds_not_luminosity`).
            let disk = ProtoplanetaryDisk::from_star(1.0, sf.cold_z, 0.0, DiskConfig::default())?;
            let outcome = form_planetary_system(&disk, &FormationConfig::default())?;
            let mut n = 0;
            let mut preserved = Vec::new();
            for p in &outcome.planets {
                let planet_id = self.next_planet_id;
                self.next_planet_id = self.next_planet_id.saturating_add(1);
                n += 1;
                // Preserve the full calculated outcome (Stage B §4): the
                // observation layer reads these records; nothing is
                // recomputed or invented downstream.
                preserved.push(PlanetOutcome {
                    planet_id,
                    mass_mearth: p.mass_mearth,
                    solid_mearth: p.solid_mearth,
                    gas_mearth: p.gas_mearth,
                    a_au: p.a_au,
                    isolation_mearth: p.isolation_mearth,
                    pathway: p.kind.pathway_label().to_owned(),
                    gas_giant_condition: outcome
                        .triggers
                        .iter()
                        .find(|t| t.planet_id == p.id)
                        .map(|t| t.gas_giant_condition)
                        .unwrap_or(false),
                });
                emissions.push(PendingEmission {
                    ordinal: shared.next_ordinal(),
                    event: EventKind::PlanetFormed {
                        planet_id,
                        mass_mearth: p.mass_mearth,
                        semi_major_axis_au: p.a_au,
                        pathway: p.kind.pathway_label().to_owned(),
                    },
                    object: ObjectRef::Planet { planet_id },
                    trigger: format!("formation_pathway:{}", p.kind.pathway_label()),
                    model: ModelLabel {
                        kind: ModelKind::SemiAnalytic,
                        name: "planetary_formation".to_owned(),
                    },
                    cites: vec![sf.ordinal],
                });
            }
            formed_systems.push(SampledSystem {
                sf_ordinal: sf.ordinal,
                cold_z: sf.cold_z,
                host_age_s: disk.star_age_s,
                n_planets: n,
                planets: preserved,
            });
        }
        self.sampled.extend(formed_systems);
        shared.pending.extend(emissions);
        Ok(())
    }

    fn export_state(&self) -> Option<Vec<u8>> {
        let state = PlanetaryOperatorState {
            fingerprint: self.fingerprint(),
            last_consumed_ordinal: self.last_consumed_ordinal,
            sampled: self.sampled.clone(),
            next_planet_id: self.next_planet_id,
        };
        serde_json::to_vec(&state).ok()
    }

    fn import_state(&mut self, state: &[u8]) -> Result<(), EngineError> {
        let parsed: PlanetaryOperatorState = serde_json::from_slice(state)
            .map_err(|e| invalid(format!("bad planetary state: {e}")))?;
        if parsed.fingerprint != self.fingerprint() {
            return Err(invalid("planetary state fingerprint mismatch"));
        }
        self.last_consumed_ordinal = parsed.last_consumed_ordinal;
        self.sampled = parsed.sampled;
        self.next_planet_id = parsed.next_planet_id;
        Ok(())
    }
}

#[cfg(test)]
mod m0_regressions {
    //! M0-03 defect closure: `ProtoplanetaryDisk::from_star`'s third argument
    //! is the host star age in SECONDS. The pre-fix call site passed a host
    //! luminosity in `L☉` into the age slot (dimensional mismatch).

    use super::*;
    use cosmogenesis_stars::tracks::ms_luminosity_lsun;

    fn frame() -> FrameInfo {
        FrameInfo {
            step: 1,
            scale_factor: 1.0,
            cosmic_time_s: Some(0.0),
        }
    }

    /// Drives one star-formation episode through `PlanetaryOperator::advance`
    /// and asserts the recorded host age is the age passed to `from_star` in
    /// seconds (`0.0` for the documented ZAMS sampling host) — never the
    /// host luminosity in `L☉` (which the defective call stored here).
    #[test]
    fn planetary_host_age_slot_holds_seconds_not_luminosity() {
        let shared: Shared = Arc::new(Mutex::new(UniverseShared::default()));
        let mut op = PlanetaryOperator::new(1, shared.clone());
        {
            let mut s = shared.lock().unwrap();
            s.recent_sf.push_back(StarFormationRecord {
                ordinal: 1,
                galaxy_id: 1,
                formed_msun: 10.0,
                sfr_msun_yr: 1.0,
                cold_z: 0.02,
            });
        }
        op.advance(1, 0.0, &frame()).expect("advance");

        let sampled = op.sampled();
        assert_eq!(sampled.len(), 1, "one sampled system expected");
        let s = &sampled[0];
        // Dimensional regression: the age slot must hold 0.0 s for a ZAMS
        // host. The defective call stored `ms_luminosity_lsun(1, Z, 0) ≈ 1`
        // (a dimensionless L☉ value) here instead.
        assert_eq!(
            s.host_age_s, 0.0,
            "ZAMS sampling host must be recorded at age 0 seconds"
        );
        let l_lsun = ms_luminosity_lsun(1.0, 0.02, 0.0).unwrap();
        assert!(
            l_lsun > 0.1 && l_lsun < 10.0,
            "sanity: ZAMS luminosity is O(1) L_sun (got {l_lsun})"
        );
        assert_ne!(
            s.host_age_s, l_lsun,
            "age slot must not contain the host luminosity"
        );
        // The disk itself must also carry the dimensionally correct age.
        assert_eq!(s.cold_z, 0.02);
    }

    /// M0-04 regression: an invalid (non-positive or non-finite) halo-mass
    /// delta is skipped EXPLICITLY and counted — never replaced by a
    /// fabricated 1.0e10 M☉ host mass (the pre-fix fallback). A zero-halo
    /// control produces no galaxy-host activity at all.
    #[test]
    fn galaxy_invalid_halo_mass_is_never_fabricated() {
        let shared: Shared = Arc::new(Mutex::new(UniverseShared::default()));
        let mut op = GalaxyOperator::new(1, 1, shared.clone());
        {
            let mut s = shared.lock().unwrap();
            s.halo_deltas.push(HaloDelta {
                host_index: 0,
                total_mass_msun: 0.0, // zero-halo control
                delta_mass_msun: 0.0,
                redshift: 1.0,
            });
            s.halo_deltas.push(HaloDelta {
                host_index: 0,
                total_mass_msun: -5.0, // invalid total
                delta_mass_msun: 1.0e9,
                redshift: 1.0,
            });
            for invalid_mass in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                s.halo_deltas.push(HaloDelta {
                    host_index: 0,
                    total_mass_msun: invalid_mass,
                    delta_mass_msun: 1.0e9,
                    redshift: 1.0,
                });
            }
        }
        op.advance(1, YEAR_S * 1.0e6, &frame()).expect("advance");

        // The discriminating invariant: no fabricated host mass is recorded.
        assert_eq!(
            op.last_halo_mass_msun[0], 0.0,
            "invalid halo mass must not become a fabricated host (pre-fix: 1.0e10 M_sun)"
        );
        assert_eq!(op.halos[0].1, 0.0);
        assert_eq!(
            op.invalid_host_mass_deltas(),
            5,
            "zero, negative, NaN, and both infinities are counted as invalid"
        );
        {
            let s = shared.lock().unwrap();
            assert_eq!(
                s.total_formed_msun, 0.0,
                "no galaxy evolution on a fabricated host"
            );
            assert!(
                s.recent_sf.is_empty(),
                "no star formation from a fabricated host"
            );
        }

        // Control: a valid delta still evolves normally.
        {
            let mut s = shared.lock().unwrap();
            s.halo_deltas.push(HaloDelta {
                host_index: 0,
                total_mass_msun: 1.0e12,
                delta_mass_msun: 1.0e11,
                redshift: 1.0,
            });
        }
        op.advance(2, YEAR_S * 1.0e6, &frame()).expect("advance");
        assert_eq!(op.last_halo_mass_msun[0], 1.0e12);
        assert_eq!(op.invalid_host_mass_deltas(), 5);
    }
}
