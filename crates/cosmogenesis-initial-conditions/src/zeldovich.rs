//! 1D Zel'dovich pancake plane-wave initial conditions (`AnalyticBenchmark`).
//!
//! Reference: Zel'dovich, Ya. B. (1970), *A&A* **5**, 84–89.
//!
//! On a cell-centered `n_side³` cubic lattice in `[0, L)³` with wavevector
//! `k = 2π mode / L` along `axis` and shell-crossing scale factor `a_cross > a`:
//!
//! ```text
//! x(q, a) = q + (1 / k) (a / a_cross) sin(k q)
//! dx/dt   = (H(a) / k) (a / a_cross) sin(k q)
//! v_pec   = a dx/dt
//! p       = a² dx/dt = a v_pec
//! ```
//!
//! **Scientific scope:** The linear growth factor `D(a) = a` (and logarithmic
//! growth rate `f = d ln D / d ln a = 1`) is exact **only** for a flat
//! matter-only Einstein–de Sitter (EdS) cosmology (`Ω_m = 1`,
//! `Ω_r = Ω_k = Ω_Λ = 0`). Non-EdS cosmologies are rejected explicitly rather
//! than silently applying `D(a) = a`; general-FLRW `D(a)` is deferred to Phase 4.

use core::f64::consts::TAU;

use cosmogenesis_core::{MatterKind, ParticleId, ScaleFactor, Vec3};
use cosmogenesis_cosmology::{CosmologyParams, hubble_rate};
use cosmogenesis_storage::{Axis, MAX_CONFIG_PARTICLES, ParticleSetV1, VelocityConventionV1};

use crate::{
    GenerationDiagnostics, InitialConditionError, lattice::compute_uniform_cosmological_mass,
    wrap_periodic,
};

/// Maximum deviation from `(Ω_r, Ω_m, Ω_k, Ω_Λ) = (0, 1, 0, 0)` accepted for
/// the exact EdS `D(a) = a` pancake formula.
const EDS_TOLERANCE: f64 = 1.0e-12;

/// Parameters for [`generate_zeldovich_pancake_1d`].
#[derive(Debug, Clone, Copy)]
pub struct ZeldovichPancakeParams {
    /// Particles per cubic box edge (`>= 2 * mode + 1`, `n_side³ <= MAX_CONFIG_PARTICLES`).
    pub n_side: u32,
    /// Periodic cubic box side length `L > 0` in comoving meters.
    pub box_size_m: f64,
    /// Scale factor `a_cross > a_init` of first shell crossing.
    pub a_cross: ScaleFactor,
    /// Integer wavenumber `m >= 1` (`k = 2π m / L`).
    pub mode: u32,
    /// Perturbation axis (`X`, `Y`, or `Z`).
    pub axis: Axis,
    /// Matter kind assigned to every generated particle (not `TestParticle`).
    pub matter_kind: MatterKind,
    /// Output velocity convention (`Peculiar` or `CanonicalComoving`).
    pub velocity_convention: VelocityConventionV1,
}

/// Evaluates the exact 1D EdS Zel'dovich pancake displacement `Δx = x - q` (in
/// meters) and comoving coordinate velocity `dx/dt` (in `m s⁻¹`) for Lagrangian
/// coordinate `q` prior to shell crossing (`0 < a < a_cross`).
#[inline]
#[must_use]
pub fn zeldovich_pancake_displacement_and_xdot(
    q_m: f64,
    k_inv_m: f64,
    a: f64,
    a_cross: f64,
    h_inv_s: f64,
) -> (f64, f64) {
    let disp = (a / (k_inv_m * a_cross)) * (k_inv_m * q_m).sin();
    let xdot = h_inv_s * disp;
    (disp, xdot)
}

/// Generates an analytic 1D EdS Zel'dovich pancake on an `n_side³` lattice.
pub fn generate_zeldovich_pancake_1d(
    cosmology: &CosmologyParams,
    a_init: ScaleFactor,
    params: &ZeldovichPancakeParams,
) -> Result<(ParticleSetV1, GenerationDiagnostics), InitialConditionError> {
    let is_eds = (cosmology.omega_m().get() - 1.0).abs() <= EDS_TOLERANCE
        && cosmology.omega_r().get().abs() <= EDS_TOLERANCE
        && cosmology.omega_k().get().abs() <= EDS_TOLERANCE
        && cosmology.omega_lambda().get().abs() <= EDS_TOLERANCE;
    if !is_eds {
        return Err(InitialConditionError::InvalidParameters(format!(
            "zeldovich_pancake_1d requires an Einstein-de Sitter cosmology (Omega_m=1, Omega_r=Omega_k=Omega_Lambda=0 within {EDS_TOLERANCE:.0e}) because D(a)=a; got Omega_m={}, Omega_r={}, Omega_k={}, Omega_Lambda={} (general-FLRW growth factor D(a) is deferred to Phase 4)",
            cosmology.omega_m().get(),
            cosmology.omega_r().get(),
            cosmology.omega_k().get(),
            cosmology.omega_lambda().get()
        )));
    }

    if params.a_cross.get() <= a_init.get() {
        return Err(InitialConditionError::InvalidParameters(format!(
            "zeldovich_pancake_1d requires a_cross ({}) > a_init ({}) (pre-shell-crossing)",
            params.a_cross, a_init
        )));
    }
    if params.mode == 0 {
        return Err(InitialConditionError::InvalidParameters(
            "mode must be >= 1".to_owned(),
        ));
    }
    if u64::from(params.n_side) < 2 * u64::from(params.mode) + 1 {
        return Err(InitialConditionError::InvalidParameters(format!(
            "mode={} requires n_side >= {} to stay strictly below Nyquist (got {})",
            params.mode,
            2 * u64::from(params.mode) + 1,
            params.n_side
        )));
    }
    if params.matter_kind == MatterKind::TestParticle {
        return Err(InitialConditionError::InvalidParameters(
            "zeldovich_pancake_1d matter_kind cannot be test_particle".to_owned(),
        ));
    }
    if params.velocity_convention == VelocityConventionV1::Proper {
        return Err(InitialConditionError::InvalidParameters(
            "zeldovich_pancake_1d requires peculiar or canonical_comoving velocity convention"
                .to_owned(),
        ));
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
    let k = TAU * f64::from(params.mode) / box_l;
    let a = a_init.get();
    let h_a = hubble_rate(cosmology, a_init)?.as_inv_seconds();
    let vel_factor = match params.velocity_convention {
        VelocityConventionV1::Peculiar => a,
        VelocityConventionV1::CanonicalComoving => a * a,
        VelocityConventionV1::Proper => unreachable!("rejected above"),
    };
    let axis_idx = params.axis.index();

    let mut ids = Vec::with_capacity(n_total);
    let mut masses_kg = Vec::with_capacity(n_total);
    let mut positions_m = Vec::with_capacity(n_total);
    let mut velocities_m_s = Vec::with_capacity(n_total);
    let mut kinds = Vec::with_capacity(n_total);
    let mut disp_sum = [0.0_f64; 3];
    let mut max_abs_disp = 0.0_f64;

    let mut id_counter = 0u64;
    for ix in 0..n_side {
        let qx = (ix as f64 + 0.5) * dq;
        for iy in 0..n_side {
            let qy = (iy as f64 + 0.5) * dq;
            for iz in 0..n_side {
                let qz = (iz as f64 + 0.5) * dq;
                let mut q = [qx, qy, qz];
                let (disp, xdot) = zeldovich_pancake_displacement_and_xdot(
                    q[axis_idx],
                    k,
                    a,
                    params.a_cross.get(),
                    h_a,
                );
                q[axis_idx] = wrap_periodic(q[axis_idx] + disp, box_l);
                disp_sum[axis_idx] += disp;
                max_abs_disp = max_abs_disp.max(disp.abs());

                let mut v = [0.0_f64; 3];
                v[axis_idx] = vel_factor * xdot;

                ids.push(ParticleId::new(id_counter));
                id_counter += 1;
                masses_kg.push(particle_mass);
                positions_m.push(Vec3::from_array(q)?);
                velocities_m_s.push(Vec3::from_array(v)?);
                kinds.push(params.matter_kind);
            }
        }
    }

    let inv_n = 1.0 / (n_total as f64);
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
            disp_sum[0] * inv_n,
            disp_sum[1] * inv_n,
            disp_sum[2] * inv_n,
        ]),
        max_displacement_grid: Some(max_abs_disp / dq),
        rms_displacement_grid: None,
        growth_factor_init: None,
        growth_rate_init: None,
        sound_horizon_mpc: None,
    };

    Ok((particles, diagnostics))
}
