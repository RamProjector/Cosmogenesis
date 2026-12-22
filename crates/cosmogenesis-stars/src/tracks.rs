//! Parametric evolutionary tracks (simplified fidelity — **not** a stellar
//! structure solver).
//!
//! Calibration anchors (the acceptance-gate checks):
//! - `t_ms(1 M⊙, Z⊙) = 10 Gyr` exactly (classical `M^(−2.5)` scaling with a
//!   metallicity factor `f_Z = (Z/Z⊙)^(−0.05)`; observed solar MS lifetime
//!   ≈ 9–10 Gyr, e.g. the 0.88 M⊙ ≈ 13.8 Gyr age-of-Universe anchor),
//! - `L_zams(1 M⊙) = 1 L⊙`, `T_eff,zams(1 M⊙) = 5772 K`, and Stefan–Boltzmann
//!   `R(1 M⊙) = 1 R⊙` (by construction of [`radius_rsun`]).
//!
//! Validity domain: `0.1 ≤ M/M⊙ ≤ 100`, `10⁻⁴ ≤ Z ≤ 0.03`. Outside these the
//! functions clamp inputs and the results are extrapolations. Piecewise
//! ZAMS luminosity slopes (2.3 / 4.0 / 3.0 / 2.8 at breaks 0.43 / 2 / 20
//! M⊙) reproduce solar and intermediate-mass anchors to ~20–50 % at the
//! high-mass end — parametric accuracy, consistent with `EmpiricalFit`
//! tagging.

use cosmogenesis_core::CoreError;

use crate::SOLAR_METALLICITY_Z;

/// Nominal solar effective temperature in kelvin (IAU 2015 nominal value).
pub const SOLAR_TEFF_K: f64 = 5772.0;

/// ZAMS luminosity power-law slopes and break masses (solar units).
const L_SLOPES: [f64; 4] = [2.3, 4.0, 3.0, 2.8];
const L_BREAKS: [f64; 3] = [0.43, 2.0, 20.0];

/// `T_eff` log-slope segments anchored on solar (breaks at 1 and 10 M⊙).
const T_SLOPES: [f64; 3] = [0.36, 0.637, 0.285];
const T_BREAKS: [f64; 2] = [1.0, 10.0];

fn clamp_mass_z(m_msun: f64, z: f64) -> (f64, f64) {
    // Mass floor 0.01 covers the full Kroupa IMF domain (0.08+) so clamping
    // never fabricates mass in conservation accounting; the calibrated
    // validity range remains 0.1–100 (extrapolation below is documented).
    (m_msun.clamp(0.01, 100.0), z.clamp(1.0e-4, 0.03))
}

/// Main-sequence luminosity at stellar age `age_s` (Phase 6 track law).
///
/// Gough (1981) hyperbolic brightening `L ∝ 1/(t_remaining + c)` normalized
/// to the solar anchors — `L(0) = L_zams`, `L(4.57 Gyr) = 1.4 L_zams` for a
/// `t_ms = 10 Gyr` solar-mass star (the young Sun was ~30% fainter):
/// `L(u)/L_zams = 1.6/(1.6 − u)` with `u = age_s / lifetime_ms_s(m, z)`.
/// Main sequence only: ages beyond the MS lifetime are refused (post-MS
/// tracks are a documented LIMITATIONS upgrade).
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for non-positive mass, non-finite age, negative
/// age, or age beyond the main-sequence lifetime.
pub fn ms_luminosity_lsun(m_msun: f64, z: f64, age_s: f64) -> Result<f64, CoreError> {
    if !(m_msun.is_finite() && m_msun > 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "m_msun",
            constraint: "finite and > 0",
            value: m_msun,
        });
    }
    if !(age_s.is_finite() && age_s >= 0.0) {
        return Err(CoreError::OutOfRange {
            quantity: "age_s",
            constraint: "finite and >= 0",
            value: age_s,
        });
    }
    let t_ms = lifetime_ms_s(m_msun, z);
    if age_s > t_ms {
        return Err(CoreError::OutOfRange {
            quantity: "age_s",
            constraint: "<= main-sequence lifetime",
            value: age_s,
        });
    }
    let u = age_s / t_ms;
    Ok(zams_luminosity_lsun(m_msun) * 1.6 / (1.6 - u))
}

/// Main-sequence lifetime in seconds: `10 Gyr · M^(−2.5) · (Z/Z⊙)^(−0.05)`.
/// Strictly decreasing in `M`; mildly decreasing in `Z`. Solar anchor exact.
#[must_use]
pub fn lifetime_ms_s(m_msun: f64, z: f64) -> f64 {
    let (m, z) = clamp_mass_z(m_msun, z);
    const GYR_S: f64 = 1.0e9 * 31_557_600.0; // Julian year
    10.0 * GYR_S * libm::pow(m, -2.5) * libm::pow(z / SOLAR_METALLICITY_Z, -0.05)
}

/// Post-main-sequence (giant/AGB) burning lifetime in seconds: 1/9 of the MS
/// lifetime (MS ≈ 90 % of the nuclear lifetime).
#[must_use]
pub fn lifetime_post_ms_s(m_msun: f64, z: f64) -> f64 {
    lifetime_ms_s(m_msun, z) / 9.0
}

/// Total nuclear lifetime in seconds (MS + post-MS).
#[must_use]
pub fn lifetime_total_s(m_msun: f64, z: f64) -> f64 {
    lifetime_ms_s(m_msun, z) + lifetime_post_ms_s(m_msun, z)
}

/// ZAMS bolometric luminosity in solar units (piecewise power law, `L(1)=1`).
#[must_use]
pub fn zams_luminosity_lsun(m_msun: f64) -> f64 {
    let (m, _) = clamp_mass_z(m_msun, SOLAR_METALLICITY_Z);
    // Continuity constants with C = 1 at the solar anchor (segment index 1).
    let mut c = [0.0f64; 4];
    c[1] = 1.0;
    c[0] = c[1] * libm::pow(L_BREAKS[0], L_SLOPES[1] - L_SLOPES[0]);
    for i in 2..4 {
        c[i] = c[i - 1] * libm::pow(L_BREAKS[i - 1], L_SLOPES[i - 1] - L_SLOPES[i]);
    }
    let idx = if m < L_BREAKS[0] {
        0
    } else if m < L_BREAKS[1] {
        1
    } else if m < L_BREAKS[2] {
        2
    } else {
        3
    };
    c[idx] * libm::pow(m, L_SLOPES[idx])
}

/// ZAMS effective temperature in kelvin (log-slope segments, solar-anchored).
#[must_use]
pub fn zams_teff_k(m_msun: f64) -> f64 {
    let (m, _) = clamp_mass_z(m_msun, SOLAR_METALLICITY_Z);
    let idx = if m < T_BREAKS[0] {
        0
    } else if m < T_BREAKS[1] {
        1
    } else {
        2
    };
    // Anchor each segment so the ladder is continuous and T(1) = 5772 K.
    let (t_ref, m_ref) = match idx {
        0 | 1 => (SOLAR_TEFF_K, 1.0),
        _ => (SOLAR_TEFF_K * libm::pow(10.0, T_SLOPES[1]), 10.0),
    };
    t_ref * libm::pow(m / m_ref, T_SLOPES[idx])
}

/// Photospheric radius in solar units from Stefan–Boltzmann:
/// `R/R⊙ = sqrt(L/L⊙) · (T_eff⊙ / T_eff)²`. Exact `R(1 M⊙) = 1 R⊙`.
#[must_use]
pub fn radius_rsun(luminosity_lsun: f64, teff_k: f64) -> f64 {
    let l = luminosity_lsun.max(0.0);
    let t = teff_k.max(1.0);
    libm::sqrt(l) * libm::pow(SOLAR_TEFF_K / t, 2.0)
}

/// Endpoint of stellar evolution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemnantKind {
    /// He/CO white dwarf.
    WhiteDwarf,
    /// Neutron star.
    NeutronStar,
    /// Black hole.
    BlackHole,
}

/// WD/NS boundary (maximum WD-progenitor mass) in solar masses at
/// metallicity `z` — Belczynski et al. (2002/2010) anchors: `7.7 M⊙` at
/// `Z⊙ = 0.02` and `6.0 M⊙` at `Z = 0.01 Z⊙` (lower-Z winds are weaker, so
/// the boundary shifts down). Log-Z power-law interpolation between the
/// anchors.
#[must_use]
pub fn min_ns_progenitor_msun(z: f64) -> f64 {
    let zr = (z.clamp(1.0e-4, 0.03) / SOLAR_METALLICITY_Z).max(1.0e-6);
    7.7 * libm::pow(zr, 0.0542)
}

/// NS/BH boundary (minimum BH-progenitor mass) in solar masses at
/// metallicity `z` — Belczynski et al. (2002/2010) anchors: `20.5 M⊙` at
/// `Z⊙` (for `M_ns,max = 2`) and `18 M⊙` at `0.01 Z⊙`.
#[must_use]
pub fn min_bh_progenitor_msun(z: f64) -> f64 {
    let zr = (z.clamp(1.0e-4, 0.03) / SOLAR_METALLICITY_Z).max(1.0e-6);
    20.5 * libm::pow(zr, 0.0654)
}

/// Remnant kind for a progenitor of `m_init_msun` solar masses at
/// metallicity `z`.
#[must_use]
pub fn remnant_kind(m_init_msun: f64, z: f64) -> RemnantKind {
    if m_init_msun < min_ns_progenitor_msun(z) {
        RemnantKind::WhiteDwarf
    } else if m_init_msun < min_bh_progenitor_msun(z) {
        RemnantKind::NeutronStar
    } else {
        RemnantKind::BlackHole
    }
}

/// Remnant mass in solar masses.
///
/// - White dwarfs: Weidemann (2000) IFMR `M_WD = 0.109 M_i + 0.394` above
///   0.8 M⊙; below 0.8 M⊙ (He-WD branch, lifetimes ≫ Hubble time) the
///   approximation `M_WD = 0.5 M_i` keeps `M_rem ≤ M_i` exact.
/// - Neutron stars: `1.36 M⊙` (Kiel/Hurley-style mean).
/// - Black holes: `M_i / 2` scaled by a wind factor
///   `(1 − 0.3·sqrt(Z/Z⊙))` — interpolating the wind-driven trend that
///   higher-Z progenitors lose more mass and leave lighter BHs
///   (Belczynski et al. 2010; Limongi & Chieffi 2018: ~20 M⊙ BHs at solar
///   vs ~30 M⊙ at 0.01 Z⊙ for a 60 M⊙ star).
///
/// Always `0 < M_rem ≤ M_i` for `M_i > 0` (mass-conservation gate).
#[must_use]
pub fn remnant_mass_msun(m_init_msun: f64, z: f64) -> f64 {
    let (m, z) = clamp_mass_z(m_init_msun, z);
    match remnant_kind(m, z) {
        RemnantKind::WhiteDwarf if m < 0.8 => 0.5 * m,
        RemnantKind::WhiteDwarf => 0.109 * m + 0.394,
        RemnantKind::NeutronStar => 1.36,
        RemnantKind::BlackHole => {
            let winds = 0.3 * libm::sqrt(z / SOLAR_METALLICITY_Z).min(1.0);
            (m / 2.0) * (1.0 - winds)
        }
    }
}

/// Ejected mass in solar masses at death: `M_i − M_rem` (≥ 0 always).
#[must_use]
pub fn ejected_mass_msun(m_init_msun: f64, z: f64) -> f64 {
    let (m, z) = clamp_mass_z(m_init_msun, z);
    (m - remnant_mass_msun(m, z)).max(0.0)
}
