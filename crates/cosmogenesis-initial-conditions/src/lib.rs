//! Deterministic PRNG and reproducible initial-condition generators for
//! COSMOGENESIS (Phase 2 — Slice 2B).
//!
//! # Implemented Generators
//!
//! - **Stage A (`Demonstration`):** [`lattice::generate_uniform_lattice_perturbed`]
//!   — cell-centered `n_side³` cubic lattice in `[0, L)³` with seeded Gaussian
//!   displacements and optional 1D sinusoidal mode, zero-mean centered and
//!   wrapped into `[0, L)³`, with exact total mass `M_tot = Ω_m ρ_crit,0 L³`.
//!   *Not a calibrated ΛCDM power-spectrum realization.*
//! - **`AnalyticBenchmark` — 1D Zel'dovich pancake:**
//!   [`zeldovich::generate_zeldovich_pancake_1d`] — exact pre-shell-crossing
//!   plane wave for Einstein–de Sitter cosmologies (Zel'dovich 1970).
//! - **`AnalyticBenchmark` / `Demonstration` — explicit particle list:**
//!   [`explicit::generate_explicit_particles`] — unit-converted small-`N`
//!   setups (e.g., two-body Kepler orbits).
//!
//! - **Stage B (`PhysicallyMotivated`):** [`transfer::EisensteinHu98`],
//!   [`transfer::LinearPowerSpectrum`], and
//!   [`zeldovich3d::generate_gaussian_zeldovich_3d`] — `σ_8`-normalized
//!   Eisenstein & Hu (1998) baryonic+CDM transfer function, general-FLRW
//!   linear growth `D(a)` & `f(a)`, Hermitian 3D Gaussian random field, and
//!   first-order 3D Zel'dovich displacements/velocities (`rustfft`).

pub mod errors;
pub mod explicit;
pub mod ic_diagnostics;
pub mod lattice;
pub mod rng;
pub mod transfer;
pub mod zeldovich;
pub mod zeldovich3d;

use std::collections::BTreeMap;

use cosmogenesis_core::{
    CoordinateFrame, CosmicTime, InitialConditionClass, ModelKind, Redshift, ScaleFactor, StepCount,
};
use cosmogenesis_cosmology::{CosmologyError, cosmic_age, scale_factor};
use cosmogenesis_storage::{
    InitialConditionsConfig, SnapshotEnvelopeV1, SnapshotMetadataV1, SnapshotPayloadV1,
    SnapshotStateV1, ValidatedUniverseConfig,
};

pub use errors::InitialConditionError;
pub use explicit::generate_explicit_particles;
pub use ic_diagnostics::{
    IcFieldDiagnosticsV1, IcFieldSummary, IcModeDiagnostic, diagnose_gaussian_zeldovich_3d_field,
};
pub use lattice::{LatticePerturbationParams, generate_uniform_lattice_perturbed};
pub use rng::{CHACHA20_MAX_WORD_POS_EXCLUSIVE, DeterministicRng, mode_keyed_normal_pair};
pub use transfer::{
    EisensteinHu98, LinearPowerSpectrum, TransferModel, TransferValues, tophat_window,
};
pub use zeldovich::{
    ZeldovichPancakeParams, generate_zeldovich_pancake_1d, zeldovich_pancake_displacement_and_xdot,
};
pub use zeldovich3d::{
    GaussianZeldovich3DParams, MIN_ZELDOVICH3D_N_SIDE, PhaseMatching,
    generate_gaussian_zeldovich_3d,
};

/// Verification diagnostics returned alongside a generated initial snapshot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GenerationDiagnostics {
    /// Expected cosmological box mass `Ω_m ρ_crit,0 L³` in `kg` (for lattice ICs).
    pub target_total_mass_kg: Option<f64>,
    /// Actual summed particle mass `Σ m_i` in `kg`.
    pub actual_total_mass_kg: f64,
    /// Post-centering (pre-wrapping) mean displacement vector in meters.
    pub mean_displacement_m: Option<[f64; 3]>,
    /// Maximum Euclidean displacement magnitude in units of `Δq = L / n_side`.
    pub max_displacement_grid: Option<f64>,
    /// RMS Euclidean displacement magnitude in units of `Δq` (Stage B 3D Zel'dovich).
    pub rms_displacement_grid: Option<f64>,
    /// Normalized linear growth factor `D(a_init) / D(1)` (Stage B).
    pub growth_factor_init: Option<f64>,
    /// Linear growth rate `f(a_init) = d ln D / d ln a` (Stage B).
    pub growth_rate_init: Option<f64>,
    /// Eisenstein & Hu (1998) baryon-drag sound horizon `s` in `Mpc` (Stage B).
    pub sound_horizon_mpc: Option<f64>,
}

/// Output of [`generate_initial_conditions`].
#[derive(Debug, Clone)]
pub struct GeneratedInitialConditions {
    /// Sealed, validated version-1 snapshot ready for atomic persistence.
    pub snapshot: SnapshotEnvelopeV1,
    /// Live RNG positioned immediately after initial-condition generation.
    pub rng: DeterministicRng,
    /// Mass-conservation and displacement-centering diagnostics.
    pub diagnostics: GenerationDiagnostics,
}

/// Wraps a finite coordinate `x` into `[0, box_l)`, guarding against the
/// IEEE-754 edge case where `(-tiny).rem_euclid(box_l)` rounds up to `box_l`
/// and normalizing `-0.0` to `+0.0`.
#[inline]
#[must_use]
pub fn wrap_periodic(x: f64, box_l: f64) -> f64 {
    let wrapped = x.rem_euclid(box_l);
    if wrapped >= box_l || wrapped == 0.0 {
        0.0
    } else {
        wrapped
    }
}

/// Generates a sealed, checksum-protected `step = 0` [`SnapshotEnvelopeV1`]
/// from a validated universe configuration.
///
/// - For [`CoordinateFrame::ComovingPeriodic`], `cosmic_time` is computed from
///   `cosmic_age(&config.cosmology, config.a_init)` (`None` for pure de Sitter).
/// - For [`CoordinateFrame::IsolatedCartesian`], `cosmic_time` is set to
///   `Some(CosmicTime::ZERO)` (simulation time relative to `step = 0`).
pub fn generate_initial_conditions(
    config: &ValidatedUniverseConfig,
) -> Result<GeneratedInitialConditions, InitialConditionError> {
    let domain = config.domain.ok_or(InitialConditionError::MissingDomain)?;
    let ic_cfg = config
        .initial_conditions
        .as_ref()
        .ok_or(InitialConditionError::MissingInitialConditions)?;
    let ic_class = config.metadata.initial_condition_class;

    let mut model_kinds = BTreeMap::new();
    model_kinds.insert("cosmology".to_owned(), config.cosmology.model_kind());

    let (particles, rng, diagnostics) = match ic_cfg {
        InitialConditionsConfig::UniformLatticePerturbed {
            n_side,
            seed,
            stream,
            displacement_sigma_grid,
            velocity_sigma_km_s,
            sinusoid_amplitude_grid,
            sinusoid_mode,
            matter_kind,
        } => {
            if ic_class != InitialConditionClass::Demonstration {
                return Err(InitialConditionError::InvalidParameters(format!(
                    "uniform_lattice_perturbed requires initial_condition_class = demonstration (got {ic_class:?})"
                )));
            }
            let box_size_m = domain.box_size_m.ok_or_else(|| {
                InitialConditionError::InvalidParameters(
                    "uniform_lattice_perturbed requires comoving_periodic domain with box_size_mpc"
                        .to_owned(),
                )
            })?;
            let mut rng = DeterministicRng::from_seed_u64(*seed, *stream);
            let params = LatticePerturbationParams {
                n_side: *n_side,
                box_size_m,
                displacement_sigma_grid: *displacement_sigma_grid,
                velocity_sigma_km_s: *velocity_sigma_km_s,
                sinusoid_amplitude_grid: *sinusoid_amplitude_grid,
                sinusoid_mode: *sinusoid_mode,
                matter_kind: *matter_kind,
                velocity_convention: domain.velocity_convention,
            };
            let (particles, diag) = generate_uniform_lattice_perturbed(
                &config.cosmology,
                config.a_init,
                &params,
                &mut rng,
            )?;
            model_kinds.insert("initial_conditions".to_owned(), ModelKind::Demonstration);
            (particles, rng, diag)
        }
        InitialConditionsConfig::ZeldovichPancake1D {
            n_side,
            seed,
            crossing_redshift,
            crossing_scale_factor,
            mode,
            axis,
            matter_kind,
        } => {
            let box_size_m = domain.box_size_m.ok_or_else(|| {
                InitialConditionError::InvalidParameters(
                    "zeldovich_pancake_1d requires comoving_periodic domain with box_size_mpc"
                        .to_owned(),
                )
            })?;
            let a_cross = match (crossing_redshift, crossing_scale_factor) {
                (Some(z), None) => scale_factor::from_redshift(Redshift::new(*z)?)?,
                (None, Some(a)) => ScaleFactor::new(*a)?,
                _ => {
                    return Err(InitialConditionError::InvalidParameters(
                        "specify either crossing_redshift or crossing_scale_factor".to_owned(),
                    ));
                }
            };
            let rng = DeterministicRng::from_seed_u64(*seed, 0);
            let params = ZeldovichPancakeParams {
                n_side: *n_side,
                box_size_m,
                a_cross,
                mode: *mode,
                axis: *axis,
                matter_kind: *matter_kind,
                velocity_convention: domain.velocity_convention,
            };
            let (particles, diag) =
                generate_zeldovich_pancake_1d(&config.cosmology, config.a_init, &params)?;
            model_kinds.insert("initial_conditions".to_owned(), ModelKind::Dynamical);
            (particles, rng, diag)
        }
        InitialConditionsConfig::ExplicitParticles {
            seed,
            mass_unit,
            length_unit,
            velocity_unit,
            particles: specs,
        } => {
            let rng = DeterministicRng::from_seed_u64(*seed, 0);
            let (particles, diag) = generate_explicit_particles(
                specs,
                *mass_unit,
                *length_unit,
                *velocity_unit,
                domain.box_size_m,
            )?;
            model_kinds.insert("initial_conditions".to_owned(), ModelKind::Demonstration);
            (particles, rng, diag)
        }
        InitialConditionsConfig::GaussianZeldovich3D {
            n_side,
            seed,
            stream,
            n_s,
            sigma_8,
            no_wiggle,
            matter_kind,
            phase_matched_rng,
        } => {
            if ic_class != InitialConditionClass::PhysicallyMotivated {
                return Err(InitialConditionError::InvalidParameters(format!(
                    "gaussian_zeldovich_3d requires initial_condition_class = physically_motivated (got {ic_class:?})"
                )));
            }
            let box_size_m = domain.box_size_m.ok_or_else(|| {
                InitialConditionError::InvalidParameters(
                    "gaussian_zeldovich_3d requires comoving_periodic domain with box_size_mpc"
                        .to_owned(),
                )
            })?;
            let mut rng = DeterministicRng::from_seed_u64(*seed, *stream);
            let params = GaussianZeldovich3DParams {
                n_side: *n_side,
                box_size_m,
                n_s: *n_s,
                sigma_8: *sigma_8,
                transfer_model: if *no_wiggle {
                    TransferModel::EisensteinHu98NoWiggle
                } else {
                    TransferModel::EisensteinHu98Bao
                },
                matter_kind: *matter_kind,
                velocity_convention: domain.velocity_convention,
                phase_matching: if *phase_matched_rng {
                    crate::zeldovich3d::PhaseMatching::ModeKeyed
                } else {
                    crate::zeldovich3d::PhaseMatching::Sequential
                },
            };
            let (particles, diag) = generate_gaussian_zeldovich_3d(
                &config.cosmology,
                config.a_init,
                &params,
                &mut rng,
            )?;
            // Eisenstein & Hu (1998) transfer formula + first-order Zel'dovich (1LPT).
            model_kinds.insert("initial_conditions".to_owned(), ModelKind::EmpiricalFit);
            (particles, rng, diag)
        }
    };

    let cosmic_time = match domain.coordinate_frame {
        CoordinateFrame::IsolatedCartesian => Some(CosmicTime::ZERO),
        CoordinateFrame::ComovingPeriodic => match cosmic_age(&config.cosmology, config.a_init) {
            Ok(t) => Some(t),
            Err(CosmologyError::NoFiniteBigBang) => None,
            Err(e) => return Err(InitialConditionError::Cosmology(e)),
        },
    };

    let payload = SnapshotPayloadV1 {
        metadata: SnapshotMetadataV1 {
            subgrid_states: Vec::new(),
            subgrid_pending_s_bits: Vec::new(),
            universe_name: config.metadata.name.clone(),
            config_sha256: config.config_sha256.clone(),
            initial_condition_class: ic_class,
            model_kinds,
            notes: config.metadata.description.clone(),
        },
        cosmology: config.cosmology,
        state: SnapshotStateV1 {
            step: StepCount::new(0),
            cosmic_time,
            scale_factor: config.a_init,
            coordinate_frame: domain.coordinate_frame,
            box_size_m: domain.box_size_m,
            velocity_convention: domain.velocity_convention,
            code_units_si: None,
            softening_breach_active: false,
            softening_breach_steps: 0,
        },
        rng: rng.to_state(),
        particles,
        events_state: Vec::new(),
    };

    let snapshot = SnapshotEnvelopeV1::seal(payload)?;
    Ok(GeneratedInitialConditions {
        snapshot,
        rng,
        diagnostics,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wrap_periodic_handles_negative_tiny_and_boundaries() {
        let l = 10.0;
        assert_eq!(wrap_periodic(0.0, l).to_bits(), 0.0_f64.to_bits());
        assert_eq!(wrap_periodic(-0.0, l).to_bits(), 0.0_f64.to_bits());
        assert_eq!(wrap_periodic(l, l), 0.0);
        assert_eq!(wrap_periodic(-1.0e-300, l), 0.0);
        assert_eq!(wrap_periodic(-1.0e-17, l), 0.0);
        assert!((wrap_periodic(-2.5, l) - 7.5).abs() < 1e-15);
    }
}
