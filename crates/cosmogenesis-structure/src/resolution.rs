//! Mass, spatial, and force resolution accounting (Stage D §16 / Part III §4–§6).
//!
//! # What this module does — and does not — claim
//!
//! * It derives the particle mass independently from `Ωm`, `H₀`, `G`, the
//!   box volume, and the particle count (using the implementation's own
//!   constants) and cross-checks it against a snapshot's measured total
//!   mass.
//! * It reports **membership mass floors** (`n_min × m_p`): the mass of a
//!   group with exactly `n_min` particles. These are *catalog-inclusion
//!   floors*, NOT "validated halo resolution": a membership threshold is
//!   not evidence that a detected halo has converged mass or structure.
//!   Empirical convergence must be assessed by threshold / softening /
//!   resolution sensitivity studies (see `reports/science/structure_resolution_analysis.md`).
//! * It reports spatial sampling (`Δ = L / N_side`, `k_fund`, particle
//!   `k_Nyquist`) derived from the **particle distribution**, separately
//!   from any FFT **measurement-grid** Nyquist frequency used by an
//!   analysis estimator.
//! * It records the configured force softening and its ratio to the mean
//!   particle spacing. A small `ε/Δ` does not mean pair forces are never
//!   softened; close-pair breaches are tracked separately in the engine
//!   diagnostics.

use cosmogenesis_core::constants::{
    GRAVITATIONAL_CONSTANT_SI, MEGAPARSEC_M, NOMINAL_SOLAR_MASS_KG,
};

/// Minimum-membership thresholds evaluated by [`report`] (Stage D §15).
pub const EVALUATED_MEMBERSHIP_THRESHOLDS: [u64; 4] = [10, 20, 32, 50];

/// Typed error for invalid experiment configurations or inputs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ResolutionError {
    /// A required floating input is NaN or infinite.
    NonFinite(&'static str),
    /// A required floating input is ≤ 0 (or outside its physical domain).
    NonPositive(&'static str),
    /// `n_particles` is zero.
    ZeroParticles,
    /// `n_side` is zero.
    ZeroSide,
    /// `n_particles != n_side³` (checked integer arithmetic).
    ParticleSideMismatch {
        /// Declared particle count.
        n_particles: u64,
        /// Declared particles per side.
        n_side: u64,
        /// `n_side³` computed with checked arithmetic.
        n_side_cubed: Option<u64>,
    },
    /// A halo-mass input is NaN or infinite.
    InvalidMass(&'static str),
}

impl std::fmt::Display for ResolutionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NonFinite(name) => write!(f, "{name} must be finite"),
            Self::NonPositive(name) => write!(f, "{name} must be positive"),
            Self::ZeroParticles => write!(f, "n_particles must be positive"),
            Self::ZeroSide => write!(f, "n_side must be positive"),
            Self::ParticleSideMismatch {
                n_particles,
                n_side,
                n_side_cubed,
            } => write!(
                f,
                "n_particles ({n_particles}) must equal n_side^3 ({n_side}^3 = {:?})",
                n_side_cubed
            ),
            Self::InvalidMass(name) => write!(f, "{name} must be finite and positive"),
        }
    }
}

impl std::error::Error for ResolutionError {}

/// Membership mass floor for one evaluated threshold.
///
/// This is the mass of a group with exactly `min_particles` particles:
/// the *minimum catalog-inclusion mass* under that membership rule. It is
/// not a claim of converged ("trustworthy") halo physics at that mass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MembershipMassFloor {
    /// Minimum particle membership `n_min`.
    pub min_particles: u64,
    /// `n_min × m_p`, kg.
    pub mass_floor_kg: f64,
    /// `n_min × m_p`, solar masses.
    pub mass_floor_msun: f64,
}

/// Resolution report for one configured experiment.
///
/// Mass resolution and spatial/force resolution are kept in separate
/// field groups and are derived independently of any analysis FFT grid.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolutionReport {
    // ---- inputs (echoed for provenance) ----
    /// `Ωm` used.
    pub omega_m: f64,
    /// `H₀` in km/s/Mpc.
    pub h0_km_s_mpc: f64,
    /// Comoving box side length, meters.
    pub box_size_m: f64,
    /// Total matter tracers.
    pub n_particles: u64,
    /// Particles per box edge.
    pub n_side: u64,
    /// Configured Plummer-equivalent softening, meters (0 when unset).
    pub softening_m: f64,
    /// FFT measurement-grid side length used by the analysis estimator
    /// (0 when none was configured; kept strictly separate from `n_side`).
    pub measurement_grid_n: u32,

    // ---- mass resolution (independent of spatial sampling) ----
    /// `Ωm ρ_crit(0) V / N`, kg.
    pub particle_mass_kg: f64,
    /// `Ωm ρ_crit(0) V / N`, solar masses.
    pub particle_mass_msun: f64,
    /// Critical density of the configured cosmology at a = 1, kg/m³.
    pub critical_density_kg_m3: f64,
    /// Membership mass floors for [`EVALUATED_MEMBERSHIP_THRESHOLDS`].
    pub membership_floors: Vec<MembershipMassFloor>,

    // ---- spatial / force resolution (from the particle distribution) ----
    /// Mean comoving interparticle spacing `Δ = L / N_side`, meters.
    pub mean_spacing_m: f64,
    /// `softening_m / mean_spacing_m`.
    pub softening_over_spacing: f64,
    /// `k_fund = 2π/L`, Mpc⁻¹.
    pub k_fundamental_mpc_inv: f64,
    /// Particle Nyquist `k_Nyq = π/Δ`, Mpc⁻¹.
    pub particle_nyquist_mpc_inv: f64,
    /// Particle Nyquist wavelength `2Δ`, Mpc.
    pub particle_nyquist_wavelength_mpc: f64,
    /// `k_Nyq_particle / k_fund` = `N_side / 2`.
    pub nyquist_to_fundamental_ratio: f64,
    /// Measurement-grid Nyquist `π N_grid / L`, Mpc⁻¹ (None when no grid
    /// was configured). Never conflated with the particle Nyquist.
    pub measurement_grid_nyquist_mpc_inv: Option<f64>,

    // ---- σ8 normalization-window accounting ----
    /// σ8 target smoothing radius `8 h⁻¹ Mpc`, Mpc.
    pub sigma8_radius_mpc: f64,
    /// `R / L`: how many box lengths fit in the smoothing radius. This is
    /// NOT a mode count (the previous `sigma8_window_modes` name was
    /// misleading and has been replaced).
    pub sigma8_radius_over_box: f64,
    /// Count of box Fourier modes with `|k| ≤ π/R` (the window's first
    /// zero-crossing band): the independent modes that carry most of the
    /// windowed variance on this lattice.
    pub sigma8_window_band_modes: u64,
}

impl ResolutionReport {
    /// The total particle mass `N × m_p`, kg — the value a snapshot's
    /// `total_mass_kg` must reproduce.
    #[must_use]
    pub fn total_mass_kg(&self) -> f64 {
        self.n_particles as f64 * self.particle_mass_kg
    }

    /// Cross-checks a snapshot's measured total mass against `N × m_p`.
    ///
    /// # Errors
    /// Returns [`ResolutionError::InvalidMass`] for a non-finite measured
    /// mass, or [`ResolutionError::NonPositive`] on a negative one; the
    /// returned `Ok` value is the signed relative difference
    /// `(measured − N m_p) / (N m_p)`.
    pub fn cross_check_total_mass(
        &self,
        measured_total_mass_kg: f64,
    ) -> Result<f64, ResolutionError> {
        if !measured_total_mass_kg.is_finite() {
            return Err(ResolutionError::InvalidMass("measured_total_mass_kg"));
        }
        if measured_total_mass_kg < 0.0 {
            return Err(ResolutionError::NonPositive("measured_total_mass_kg"));
        }
        let expected = self.total_mass_kg();
        Ok((measured_total_mass_kg - expected) / expected)
    }

    /// The membership floor for an evaluated threshold `n_min`.
    #[must_use]
    pub fn membership_floor(&self, min_particles: u64) -> Option<MembershipMassFloor> {
        self.membership_floors
            .iter()
            .copied()
            .find(|f| f.min_particles == min_particles)
    }

    /// Which evaluated membership thresholds a halo of `mass_msun` can
    /// actually satisfy, i.e. every `n_min` with `n_min × m_p ≤ mass`
    /// (a halo of that mass contains at least `n_min` particles).
    ///
    /// Returns thresholds in ascending order; empty when the mass is below
    /// every evaluated floor. This answers "which thresholds detect this
    /// mass", not "is this halo converged" — convergence needs the
    /// sensitivity studies documented in the science report.
    ///
    /// # Errors
    /// [`ResolutionError::InvalidMass`] for NaN, infinite, or negative mass.
    pub fn thresholds_satisfied(&self, mass_msun: f64) -> Result<Vec<u64>, ResolutionError> {
        if !mass_msun.is_finite() {
            return Err(ResolutionError::InvalidMass("mass_msun"));
        }
        if mass_msun < 0.0 {
            return Err(ResolutionError::InvalidMass("mass_msun"));
        }
        let mass_kg = mass_msun * NOMINAL_SOLAR_MASS_KG;
        Ok(self
            .membership_floors
            .iter()
            .filter(|f| f.mass_floor_kg <= mass_kg)
            .map(|f| f.min_particles)
            .collect())
    }
}

fn finite_positive(name: &'static str, v: f64) -> Result<f64, ResolutionError> {
    if !v.is_finite() {
        return Err(ResolutionError::NonFinite(name));
    }
    if v <= 0.0 {
        return Err(ResolutionError::NonPositive(name));
    }
    Ok(v)
}

/// Computes the resolution report from explicit experiment parameters.
///
/// # Errors
/// * [`ResolutionError::NonFinite`] / [`ResolutionError::NonPositive`] for
///   `omega_m`, `h0_km_s_mpc`, `box_size_m`.
/// * [`ResolutionError::ZeroParticles`] / [`ResolutionError::ZeroSide`].
/// * [`ResolutionError::ParticleSideMismatch`] unless
///   `n_particles == n_side³` (checked integer arithmetic).
/// * [`ResolutionError::NonFinite`] for a NaN/infinite `softening_m`;
///   negative softening is rejected as [`ResolutionError::NonPositive`].
#[allow(clippy::too_many_arguments)]
pub fn report(
    omega_m: f64,
    h0_km_s_mpc: f64,
    box_size_m: f64,
    n_particles: u64,
    n_side: u64,
    softening_m: f64,
    measurement_grid_n: u32,
) -> Result<ResolutionReport, ResolutionError> {
    let omega_m = finite_positive("omega_m", omega_m)?;
    if omega_m > 10.0 {
        return Err(ResolutionError::NonPositive(
            "omega_m (physical domain (0, 10])",
        ));
    }
    let h0_km_s_mpc = finite_positive("h0_km_s_mpc", h0_km_s_mpc)?;
    let box_size_m = finite_positive("box_size_m", box_size_m)?;
    if n_particles == 0 {
        return Err(ResolutionError::ZeroParticles);
    }
    if n_side == 0 {
        return Err(ResolutionError::ZeroSide);
    }
    let n_side_cubed = n_side.checked_pow(3);
    if n_side_cubed != Some(n_particles) {
        return Err(ResolutionError::ParticleSideMismatch {
            n_particles,
            n_side,
            n_side_cubed,
        });
    }
    if !softening_m.is_finite() {
        return Err(ResolutionError::NonFinite("softening_m"));
    }
    if softening_m < 0.0 {
        return Err(ResolutionError::NonPositive("softening_m"));
    }

    // Particle mass: Ωm ρ_crit(0) V / N with the implementation constants.
    let h0_s = h0_km_s_mpc * 1.0e3 / MEGAPARSEC_M; // s⁻¹
    let rho_crit = 3.0 * h0_s * h0_s / (8.0 * std::f64::consts::PI * GRAVITATIONAL_CONSTANT_SI);
    let volume = box_size_m * box_size_m * box_size_m;
    let particle_mass_kg = omega_m * rho_crit * volume / n_particles as f64;

    // Spatial sampling — from the PARTICLE distribution (n_side), never
    // from an analysis FFT grid.
    let spacing = box_size_m / n_side as f64;
    let box_mpc = box_size_m / MEGAPARSEC_M;
    let spacing_mpc = spacing / MEGAPARSEC_M;
    let k_fund = 2.0 * std::f64::consts::PI / box_mpc;
    let k_nyq = std::f64::consts::PI / spacing_mpc;
    let measurement_grid_nyquist_mpc_inv = if measurement_grid_n == 0 {
        None
    } else {
        Some(std::f64::consts::PI * measurement_grid_n as f64 / box_mpc)
    };

    // σ8 window accounting.
    let sigma8_radius_mpc = 8.0 / (h0_km_s_mpc / 100.0); // 8 h⁻¹ Mpc
    let k_window = std::f64::consts::PI / sigma8_radius_mpc; // first W zero-crossing band
    let h_max = k_window * box_mpc / (2.0 * std::f64::consts::PI); // |h| in lattice units
    let mut band = 0_u64;
    let hi = h_max.ceil() as i64;
    for hx in -hi..=hi {
        for hy in -hi..=hi {
            for hz in -hi..=hi {
                let r2 = (hx * hx + hy * hy + hz * hz) as f64;
                if r2 <= h_max * h_max {
                    band += 1;
                }
            }
        }
    }

    let membership_floors = EVALUATED_MEMBERSHIP_THRESHOLDS
        .iter()
        .map(|n| MembershipMassFloor {
            min_particles: *n,
            mass_floor_kg: *n as f64 * particle_mass_kg,
            mass_floor_msun: *n as f64 * particle_mass_kg / NOMINAL_SOLAR_MASS_KG,
        })
        .collect();

    Ok(ResolutionReport {
        omega_m,
        h0_km_s_mpc,
        box_size_m,
        n_particles,
        n_side,
        softening_m,
        measurement_grid_n,
        particle_mass_kg,
        particle_mass_msun: particle_mass_kg / NOMINAL_SOLAR_MASS_KG,
        critical_density_kg_m3: rho_crit,
        membership_floors,
        mean_spacing_m: spacing,
        softening_over_spacing: if spacing > 0.0 {
            softening_m / spacing
        } else {
            0.0
        },
        k_fundamental_mpc_inv: k_fund,
        particle_nyquist_mpc_inv: k_nyq,
        particle_nyquist_wavelength_mpc: 2.0 * spacing_mpc,
        nyquist_to_fundamental_ratio: k_nyq / k_fund,
        measurement_grid_nyquist_mpc_inv,
        sigma8_radius_mpc,
        sigma8_radius_over_box: sigma8_radius_mpc / box_mpc,
        sigma8_window_band_modes: band,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The audited 100 Mpc reference table (Stage D Part III §3), computed
    /// from first principles and pinned exactly.
    fn planck_box(n_particles: u64, n_side: u64) -> ResolutionReport {
        let l = 100.0 * MEGAPARSEC_M;
        report(
            0.315,
            67.4,
            l,
            n_particles,
            n_side,
            0.05 * l / n_side as f64,
            0,
        )
        .expect("valid")
    }

    #[test]
    fn audited_table_16() {
        let r = planck_box(4096, 16);
        assert_eq!(r.n_particles, 4096);
        assert_eq!(r.n_side, 16);
        assert!((r.mean_spacing_m / MEGAPARSEC_M - 6.25).abs() < 1.0e-12);
        assert!((r.k_fundamental_mpc_inv - 0.062832).abs() < 1.0e-5);
        assert!(
            (r.particle_nyquist_mpc_inv - 0.502655).abs() < 1.0e-5,
            "{}",
            r.particle_nyquist_mpc_inv
        );
        assert!((r.particle_nyquist_wavelength_mpc - 12.5).abs() < 1.0e-12);
        assert!((r.nyquist_to_fundamental_ratio - 8.0).abs() < 1.0e-12);
        assert!((r.softening_m / MEGAPARSEC_M - 0.3125).abs() < 1.0e-12);
        assert!((r.softening_over_spacing - 0.05).abs() < 1.0e-12);
    }

    #[test]
    fn audited_table_32() {
        let r = planck_box(32768, 32);
        assert!((r.mean_spacing_m / MEGAPARSEC_M - 3.125).abs() < 1.0e-12);
        assert!((r.k_fundamental_mpc_inv - 0.062832).abs() < 1.0e-5);
        assert!(
            (r.particle_nyquist_mpc_inv - 1.005310).abs() < 1.0e-5,
            "{}",
            r.particle_nyquist_mpc_inv
        );
        assert!((r.particle_nyquist_wavelength_mpc - 6.25).abs() < 1.0e-12);
        assert!((r.nyquist_to_fundamental_ratio - 16.0).abs() < 1.0e-12);
        assert!((r.softening_m / MEGAPARSEC_M - 0.15625).abs() < 1.0e-12);
    }

    #[test]
    fn particle_mass_from_constants_cross_checks_run_total() {
        let r = planck_box(4096, 16);
        // Independent arithmetic: Ωm·ρ_crit·V/N in solar masses ≈ 9.70e12.
        assert!(
            (r.particle_mass_msun - 9.6959e12).abs() / 9.6959e12 < 1.0e-3,
            "{}",
            r.particle_mass_msun
        );
        // The measured run total mass must reproduce N·m_p.
        let measured = 7.896_898_635_652e46_f64;
        let rel = r.cross_check_total_mass(measured).expect("finite");
        assert!(rel.abs() < 1.0e-12, "relative mass difference {rel:e}");
    }

    #[test]
    fn invalid_configuration_is_typed_error() {
        let l = 100.0 * MEGAPARSEC_M;
        assert_eq!(
            report(f64::NAN, 67.4, l, 4096, 16, 0.0, 0).unwrap_err(),
            ResolutionError::NonFinite("omega_m")
        );
        assert_eq!(
            report(0.315, -1.0, l, 4096, 16, 0.0, 0).unwrap_err(),
            ResolutionError::NonPositive("h0_km_s_mpc")
        );
        assert_eq!(
            report(0.315, 67.4, 0.0, 4096, 16, 0.0, 0).unwrap_err(),
            ResolutionError::NonPositive("box_size_m")
        );
        assert_eq!(
            report(0.315, 67.4, l, 0, 16, 0.0, 0).unwrap_err(),
            ResolutionError::ZeroParticles
        );
        assert_eq!(
            report(0.315, 67.4, l, 4096, 0, 0.0, 0).unwrap_err(),
            ResolutionError::ZeroSide
        );
        // N_side^3 mismatch is caught with checked arithmetic — never
        // silently replaced by anything.
        assert!(matches!(
            report(0.315, 67.4, l, 4095, 16, 0.0, 0).unwrap_err(),
            ResolutionError::ParticleSideMismatch { .. }
        ));
        assert!(matches!(
            report(0.315, 67.4, l, u64::MAX, u32::MAX as u64, 0.0, 0).unwrap_err(),
            ResolutionError::ParticleSideMismatch {
                n_side_cubed: None,
                ..
            }
        ));
        assert_eq!(
            report(0.315, 67.4, l, 4096, 16, f64::INFINITY, 0).unwrap_err(),
            ResolutionError::NonFinite("softening_m")
        );
        assert_eq!(
            report(0.315, 67.4, l, 4096, 16, -1.0, 0).unwrap_err(),
            ResolutionError::NonPositive("softening_m")
        );
    }

    #[test]
    fn threshold_semantics_cover_boundaries() {
        let r = planck_box(4096, 16); // m_p ≈ 9.6959e12 Msun; floors 10/20/32/50
        let mp = r.particle_mass_msun;
        // Below the 10-particle floor: nothing is satisfied.
        assert_eq!(r.thresholds_satisfied(9.0 * mp).unwrap(), Vec::<u64>::new());
        // Exactly on the 10-particle floor: boundary inclusive.
        assert_eq!(r.thresholds_satisfied(10.0 * mp).unwrap(), vec![10]);
        // Between the 10- and 20-particle floors.
        assert_eq!(r.thresholds_satisfied(15.0 * mp).unwrap(), vec![10]);
        // Exactly on the 20-particle floor.
        assert_eq!(r.thresholds_satisfied(20.0 * mp).unwrap(), vec![10, 20]);
        // Above the 50-particle floor: every evaluated threshold.
        assert_eq!(
            r.thresholds_satisfied(60.0 * mp).unwrap(),
            vec![10, 20, 32, 50]
        );
        // Invalid mass inputs are typed errors, not empty answers.
        assert_eq!(
            r.thresholds_satisfied(f64::NAN).unwrap_err(),
            ResolutionError::InvalidMass("mass_msun")
        );
        assert_eq!(
            r.thresholds_satisfied(f64::INFINITY).unwrap_err(),
            ResolutionError::InvalidMass("mass_msun")
        );
        assert_eq!(
            r.thresholds_satisfied(-1.0).unwrap_err(),
            ResolutionError::InvalidMass("mass_msun")
        );
    }

    #[test]
    fn sigma8_window_accounting_is_a_real_mode_count() {
        let r = planck_box(4096, 16);
        // R = 8/0.674 ≈ 11.87 Mpc in a 100 Mpc box: R/L is NOT a mode count.
        assert!((r.sigma8_radius_mpc - 11.8694).abs() < 1.0e-2);
        assert!((r.sigma8_radius_over_box - 0.118694).abs() < 1.0e-4);
        // Literal lattice-mode count inside |k| ≤ π/R:
        // |h| ≤ 4.213 → 312 modes incl. h=0? (0 counted; Δ(0)=0 physically)
        assert!(
            r.sigma8_window_band_modes > 280 && r.sigma8_window_band_modes < 340,
            "{}",
            r.sigma8_window_band_modes
        );
        // Particle vs measurement-grid Nyquist stay distinct.
        let rg = planck_box_with_grid(4096, 16, 64);
        assert!(rg.particle_nyquist_mpc_inv < rg.measurement_grid_nyquist_mpc_inv.unwrap());
    }

    fn planck_box_with_grid(n_particles: u64, n_side: u64, grid: u32) -> ResolutionReport {
        let l = 100.0 * MEGAPARSEC_M;
        report(
            0.315,
            67.4,
            l,
            n_particles,
            n_side,
            0.05 * l / n_side as f64,
            grid,
        )
        .expect("valid")
    }
}
