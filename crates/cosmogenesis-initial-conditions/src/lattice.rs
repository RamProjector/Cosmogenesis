//! Stage A (**Demonstration**) initial conditions: uniform cubic lattice with
//! seeded Gaussian displacements and optional deterministic 1D sinusoid.
//!
//! **Scientific caveat:** This generator produces reproducible, zero-mean,
//! mass-conserving perturbed lattices intended for early pipeline testing and
//! small-`N` verification. It is **not** a calibrated ΛCDM initial-condition
//! realization (it has white-noise / shot-noise displacement power rather than
//! an Eisenstein–Hu matter transfer function, which is deferred to Phase 4).

use core::f64::consts::TAU;

use cosmogenesis_core::{
    Mass, MatterKind, ParticleId, ScaleFactor, Vec3, constants::METERS_PER_KILOMETER,
};
use cosmogenesis_cosmology::{CosmologyParams, critical_density};
use cosmogenesis_storage::{MAX_CONFIG_PARTICLES, ParticleSetV1, VelocityConventionV1};

use crate::{DeterministicRng, GenerationDiagnostics, InitialConditionError, wrap_periodic};

/// Parameters for [`generate_uniform_lattice_perturbed`].
#[derive(Debug, Clone, Copy)]
pub struct LatticePerturbationParams {
    /// Particles per cubic box edge (`1 <= n_side`, `n_side³ <= MAX_CONFIG_PARTICLES`).
    pub n_side: u32,
    /// Periodic cubic box side length `L > 0` in comoving meters.
    pub box_size_m: f64,
    /// RMS 1D Gaussian displacement per axis in units of `Δq = L / n_side` (`>= 0`).
    pub displacement_sigma_grid: f64,
    /// RMS 1D Gaussian peculiar velocity dispersion per axis in `km s⁻¹` (`>= 0`).
    pub velocity_sigma_km_s: f64,
    /// Optional 1D sinusoidal displacement amplitude along `x` in units of `Δq` (`>= 0`).
    pub sinusoid_amplitude_grid: f64,
    /// Integer wavenumber `m >= 1` for the sinusoidal mode `k = 2π m / L`.
    pub sinusoid_mode: u32,
    /// Matter kind assigned to every generated particle (not `TestParticle`).
    pub matter_kind: MatterKind,
    /// Output velocity convention (`Peculiar` or `CanonicalComoving`).
    pub velocity_convention: VelocityConventionV1,
}

/// Computes `M_tot = Ω_m ρ_crit,0 L³` and per-particle mass `M_tot / n`.
pub(crate) fn compute_uniform_cosmological_mass(
    cosmology: &CosmologyParams,
    box_size_m: f64,
    n_particles: usize,
) -> Result<(f64, Mass), InitialConditionError> {
    let om = cosmology.omega_m().get();
    if om <= 0.0 {
        return Err(InitialConditionError::InvalidParameters(
            "massive cosmological lattice requires omega_m > 0".to_owned(),
        ));
    }
    if !box_size_m.is_finite() || box_size_m <= 0.0 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "box_size_m must be finite and > 0, got {box_size_m}"
        )));
    }
    let rho_crit_0 = critical_density(cosmology.h0())?.as_kg_m3();
    let volume = box_size_m * box_size_m * box_size_m;
    let total_mass = om * rho_crit_0 * volume;
    let m_part = total_mass / (n_particles as f64);
    if !total_mass.is_finite() || !m_part.is_finite() || m_part <= 0.0 {
        return Err(InitialConditionError::NumericalOverflow {
            context: "lattice particle mass Omega_m * rho_crit,0 * L^3 / N",
        });
    }
    Ok((total_mass, Mass::from_kg(m_part)?))
}

/// Generates a Stage A (`Demonstration`) perturbed cell-centered cubic lattice.
pub fn generate_uniform_lattice_perturbed(
    cosmology: &CosmologyParams,
    a_init: ScaleFactor,
    params: &LatticePerturbationParams,
    rng: &mut DeterministicRng,
) -> Result<(ParticleSetV1, GenerationDiagnostics), InitialConditionError> {
    if params.n_side == 0 {
        return Err(InitialConditionError::InvalidParameters(
            "n_side must be >= 1".to_owned(),
        ));
    }
    if params.matter_kind == MatterKind::TestParticle {
        return Err(InitialConditionError::InvalidParameters(
            "uniform lattice matter_kind cannot be test_particle".to_owned(),
        ));
    }
    if params.velocity_convention == VelocityConventionV1::Proper {
        return Err(InitialConditionError::InvalidParameters(
            "uniform lattice requires peculiar or canonical_comoving velocity convention"
                .to_owned(),
        ));
    }
    if !params.displacement_sigma_grid.is_finite() || params.displacement_sigma_grid < 0.0 {
        return Err(InitialConditionError::InvalidParameters(
            "displacement_sigma_grid must be finite and >= 0".to_owned(),
        ));
    }
    if !params.velocity_sigma_km_s.is_finite() || params.velocity_sigma_km_s < 0.0 {
        return Err(InitialConditionError::InvalidParameters(
            "velocity_sigma_km_s must be finite and >= 0".to_owned(),
        ));
    }
    if !params.sinusoid_amplitude_grid.is_finite() || params.sinusoid_amplitude_grid < 0.0 {
        return Err(InitialConditionError::InvalidParameters(
            "sinusoid_amplitude_grid must be finite and >= 0".to_owned(),
        ));
    }
    if params.sinusoid_mode == 0 {
        return Err(InitialConditionError::InvalidParameters(
            "sinusoid_mode must be >= 1".to_owned(),
        ));
    }
    if params.sinusoid_amplitude_grid > 0.0
        && u64::from(params.n_side) < 2 * u64::from(params.sinusoid_mode) + 1
    {
        return Err(InitialConditionError::InvalidParameters(format!(
            "sinusoid_mode={} requires n_side >= {} to stay strictly below Nyquist (got {})",
            params.sinusoid_mode,
            2 * u64::from(params.sinusoid_mode) + 1,
            params.n_side
        )));
    }

    let n_side = params.n_side as usize;
    let n_total = n_side
        .checked_mul(n_side)
        .and_then(|v| v.checked_mul(n_side))
        .filter(|&v| v <= MAX_CONFIG_PARTICLES)
        .ok_or_else(|| {
            InitialConditionError::InvalidParameters(format!(
                "n_side³ exceeds MAX_CONFIG_PARTICLES ({MAX_CONFIG_PARTICLES})"
            ))
        })?;

    let box_l = params.box_size_m;
    let (target_total_mass_kg, particle_mass) =
        compute_uniform_cosmological_mass(cosmology, box_l, n_total)?;
    let dq = box_l / (n_side as f64);
    let sigma_x = params.displacement_sigma_grid * dq;
    let amp_x = params.sinusoid_amplitude_grid * dq;
    let k_x = TAU * f64::from(params.sinusoid_mode) / box_l;
    let sigma_v_pec = params.velocity_sigma_km_s * METERS_PER_KILOMETER;
    if !sigma_x.is_finite() || !amp_x.is_finite() || !sigma_v_pec.is_finite() {
        return Err(InitialConditionError::NumericalOverflow {
            context: "lattice perturbation amplitude",
        });
    }

    // 1. Sample raw displacements and peculiar velocities in canonical (ix, iy, iz) order.
    //    Consume Box-Muller pairs deterministically with zero cached RNG state.
    let mut grid_pos = Vec::with_capacity(n_total);
    let mut disp = Vec::with_capacity(n_total);
    let mut v_pec = Vec::with_capacity(n_total);
    let mut sum_disp = [0.0_f64; 3];
    let mut sum_vel = [0.0_f64; 3];

    for ix in 0..n_side {
        let qx = (ix as f64 + 0.5) * dq;
        let sin_dx = if amp_x > 0.0 {
            amp_x * (k_x * qx).sin()
        } else {
            0.0
        };
        for iy in 0..n_side {
            let qy = (iy as f64 + 0.5) * dq;
            for iz in 0..n_side {
                let qz = (iz as f64 + 0.5) * dq;
                grid_pos.push([qx, qy, qz]);

                let d = if sigma_x > 0.0 {
                    let (g0, g1) = rng.standard_normal_pair();
                    let (g2, _) = rng.standard_normal_pair();
                    [sigma_x * g0 + sin_dx, sigma_x * g1, sigma_x * g2]
                } else {
                    [sin_dx, 0.0, 0.0]
                };
                for axis in 0..3 {
                    sum_disp[axis] += d[axis];
                }
                disp.push(d);

                let v = if sigma_v_pec > 0.0 {
                    let (g0, g1) = rng.standard_normal_pair();
                    let (g2, _) = rng.standard_normal_pair();
                    [sigma_v_pec * g0, sigma_v_pec * g1, sigma_v_pec * g2]
                } else {
                    [0.0, 0.0, 0.0]
                };
                for axis in 0..3 {
                    sum_vel[axis] += v[axis];
                }
                v_pec.push(v);
            }
        }
    }

    let inv_n = 1.0 / (n_total as f64);
    let mean_disp = [
        sum_disp[0] * inv_n,
        sum_disp[1] * inv_n,
        sum_disp[2] * inv_n,
    ];
    let mean_vel = [sum_vel[0] * inv_n, sum_vel[1] * inv_n, sum_vel[2] * inv_n];

    let vel_scale = match params.velocity_convention {
        VelocityConventionV1::Peculiar => 1.0,
        VelocityConventionV1::CanonicalComoving => a_init.get(),
        VelocityConventionV1::Proper => unreachable!("rejected above"),
    };

    // 2. Subtract mean displacement & mean velocity, wrap into [0, L)^3, build SoA arrays.
    let mut ids = Vec::with_capacity(n_total);
    let mut masses_kg = Vec::with_capacity(n_total);
    let mut positions_m = Vec::with_capacity(n_total);
    let mut velocities_m_s = Vec::with_capacity(n_total);
    let mut kinds = Vec::with_capacity(n_total);
    let mut residual_disp_sum = [0.0_f64; 3];
    let mut max_disp_sq = 0.0_f64;

    for i in 0..n_total {
        let q = grid_pos[i];
        let d = [
            disp[i][0] - mean_disp[0],
            disp[i][1] - mean_disp[1],
            disp[i][2] - mean_disp[2],
        ];
        for axis in 0..3 {
            residual_disp_sum[axis] += d[axis];
        }
        let d_sq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if d_sq > max_disp_sq {
            max_disp_sq = d_sq;
        }

        let pos = Vec3::try_new(
            wrap_periodic(q[0] + d[0], box_l),
            wrap_periodic(q[1] + d[1], box_l),
            wrap_periodic(q[2] + d[2], box_l),
        )?;
        let vel = Vec3::try_new(
            (v_pec[i][0] - mean_vel[0]) * vel_scale,
            (v_pec[i][1] - mean_vel[1]) * vel_scale,
            (v_pec[i][2] - mean_vel[2]) * vel_scale,
        )?;

        ids.push(ParticleId::new(i as u64));
        masses_kg.push(particle_mass);
        positions_m.push(pos);
        velocities_m_s.push(vel);
        kinds.push(params.matter_kind);
    }

    let particles = ParticleSetV1::new(
        ids,
        masses_kg,
        positions_m,
        velocities_m_s,
        kinds,
        Some(box_l),
    )?;
    let actual_total_mass_kg = particles.total_mass_kg();
    let diagnostics = GenerationDiagnostics {
        target_total_mass_kg: Some(target_total_mass_kg),
        actual_total_mass_kg,
        mean_displacement_m: Some([
            residual_disp_sum[0] * inv_n,
            residual_disp_sum[1] * inv_n,
            residual_disp_sum[2] * inv_n,
        ]),
        max_displacement_grid: Some(max_disp_sq.sqrt() / dq),
        rms_displacement_grid: None,
        growth_factor_init: None,
        growth_rate_init: None,
        sound_horizon_mpc: None,
    };

    Ok((particles, diagnostics))
}
