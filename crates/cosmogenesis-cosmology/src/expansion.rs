//! FLRW cosmic time, elapsed time, lookback time, line-of-sight comoving
//! distance, and inverse scale factor `a(t)`.
//!
//! # Numerical Methods
//!
//! - **Quadrature:** Deterministic best-first adaptive 7-point Gauss / 15-point
//!   Kronrod (G7–K15) quadrature (QUADPACK `dqk15` weights; Piessens et al.
//!   1983), subdividing the subinterval with the largest error estimate until
//!   the global error bound meets `REL_TOL = 1e-13`, then summing subintervals
//!   in sorted left-to-right order.
//! - **Coordinate transforms:**
//!   - `cosmic_age(a)` uses `a = x²` (`da = 2 x dx`) from `x = 0` to eliminate
//!     the `a^{-1/2}` derivative singularity at `a = 0` for matter-dominated
//!     models, splitting at `a_eq = Ω_r / Ω_m` when `0 < a_eq < a`.
//!   - `elapsed_time(a_1, a_2)` and `comoving_distance_between(a_1, a_2)`
//!     integrate in `u = ln a` using overflow-safe branching at `a = 1`.
//! - **Root finding (`a(t)`):** Strictly bracketed Brent's method in `u = ln a`
//!   to relative tolerance `1e-13`.

use std::{cmp::Ordering, collections::BinaryHeap};

use cosmogenesis_core::{
    ComovingLength, CosmicTime, Redshift, ScaleFactor, TimeDelta, constants::SPEED_OF_LIGHT_M_S,
};

use crate::{
    CosmologyError, CosmologyParams,
    friedmann::{
        friedmann_poly, has_finite_big_bang_asymptote, is_e_squared_positive,
        matter_radiation_equality, validate_expansion_interval,
    },
    scale_factor,
};

/// Target relative accuracy for adaptive G7–K15 cosmological integrals.
const QUAD_REL_TOL: f64 = 1.0e-13;
/// Maximum number of subintervals allowed in a single adaptive quadrature call.
const QUAD_MAX_SUBDIVISIONS: usize = 4_096;
/// Maximum iterations for Brent root-finding.
const BRENT_MAX_ITERS: usize = 128;
/// Relative tolerance for Brent root-finding on `u = ln a`.
const BRENT_XTOL: f64 = 1.0e-13;

// QUADPACK G7–K15 symmetric nodes on [0, 1] (rounded to nearest IEEE-754 f64).
// Indices 1, 3, 5, 7 are the embedded 7-point Gauss–Legendre nodes.
const XGK: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_5,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_48,
    0.0,
];

const WGK: [f64; 8] = [
    0.022_935_322_010_529_224,
    0.063_092_092_629_978_56,
    0.104_790_010_322_250_19,
    0.140_653_259_715_525_92,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_42,
    0.204_432_940_075_298_9,
    0.209_482_141_084_727_82,
];

const WG: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_7,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

/// Evaluates the dimensionless time integrand `1 / E(a)` at `a = exp(u)`
/// without overflowing `a⁴` or `a⁻⁴` across `a ∈ [1e-150, 1e150]`.
#[inline]
fn inv_e_at_ln_a(params: &CosmologyParams, u: f64) -> Option<f64> {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    let val = if u <= 0.0 {
        let a = u.exp();
        let a2 = a * a;
        let p = friedmann_poly(params, a);
        if p <= 0.0 {
            return None;
        }
        a2 / p.sqrt()
    } else {
        let inv_a = (-u).exp();
        let inv_a2 = inv_a * inv_a;
        let e2 = (if or != 0.0 { or * inv_a2 * inv_a2 } else { 0.0 })
            + (if om != 0.0 { om * inv_a2 * inv_a } else { 0.0 })
            + (if ok != 0.0 { ok * inv_a2 } else { 0.0 })
            + ol;
        if e2 <= 0.0 {
            return None;
        }
        1.0 / e2.sqrt()
    };
    (val.is_finite() && val > 0.0).then_some(val)
}

/// Evaluates the dimensionless line-of-sight comoving distance integrand
/// `1 / (a E(a))` at `a = exp(u)` without overflow.
#[inline]
fn inv_a_e_at_ln_a(params: &CosmologyParams, u: f64) -> Option<f64> {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    let val = if u <= 0.0 {
        let a = u.exp();
        let p = friedmann_poly(params, a);
        if p <= 0.0 {
            return None;
        }
        a / p.sqrt()
    } else {
        let inv_a = (-u).exp();
        let inv_a2 = inv_a * inv_a;
        let e2 = (if or != 0.0 { or * inv_a2 * inv_a2 } else { 0.0 })
            + (if om != 0.0 { om * inv_a2 * inv_a } else { 0.0 })
            + (if ok != 0.0 { ok * inv_a2 } else { 0.0 })
            + ol;
        if e2 <= 0.0 {
            return None;
        }
        inv_a / e2.sqrt()
    };
    val.is_finite().then_some(val)
}

/// Overflow-safe evaluation of `1 / (a² E(a))` at `u = ln a`.
fn inv_a2_e_at_ln_a(params: &CosmologyParams, u: f64) -> Option<f64> {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    let val = if u <= 0.0 {
        let a = u.exp();
        let p = friedmann_poly(params, a);
        if p <= 0.0 {
            return None;
        }
        p.sqrt().recip()
    } else {
        let inv_a = (-u).exp();
        let inv_a2 = inv_a * inv_a;
        let e2 = (if or != 0.0 { or * inv_a2 * inv_a2 } else { 0.0 })
            + (if om != 0.0 { om * inv_a2 * inv_a } else { 0.0 })
            + (if ok != 0.0 { ok * inv_a2 } else { 0.0 })
            + ol;
        if e2 <= 0.0 {
            return None;
        }
        inv_a2 / e2.sqrt()
    };
    val.is_finite().then_some(val)
}

/// Computes the signed canonical comoving KDK drift factor
/// `D(a_start, a_end) = ∫_{t_start}^{t_end} dt / a² = (1 / H_0) ∫_{a_start}^{a_end} da / (a³ E(a))`
/// in seconds (Quinn et al. 1997; Springel 2005).
///
/// Positive when `a_end > a_start`, negative when `a_end < a_start`, and zero
/// when equal. For canonical momentum per unit mass `p = a² ẋ`, a drift update
/// shifts comoving position by `Δx = p · D(a_start, a_end)`.
pub fn comoving_drift_factor(
    params: &CosmologyParams,
    a_start: ScaleFactor,
    a_end: ScaleFactor,
) -> Result<TimeDelta, CosmologyError> {
    let s = a_start.get();
    let e = a_end.get();
    if s == e {
        return Ok(TimeDelta::ZERO);
    }
    let (lo, hi, sign) = if s < e { (s, e, 1.0) } else { (e, s, -1.0) };
    validate_expansion_interval(params, lo, hi)?;

    let dimless = integrate_ln_a_with_breakpoints(params, lo, hi, "comoving_drift_factor", |u| {
        inv_a2_e_at_ln_a(params, u).ok_or(CosmologyError::InvalidExpansionRegime {
            a_min: lo,
            a_max: hi,
            witness: u.exp(),
        })
    })?;

    let secs = sign * dimless / params.h0().as_inv_seconds();
    if !secs.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "comoving_drift_factor in seconds",
        });
    }
    Ok(TimeDelta::from_seconds(secs)?)
}

/// Computes the signed canonical comoving KDK kick factor (equivalently the
/// conformal time interval `Δη`)
/// `K(a_start, a_end) = ∫_{t_start}^{t_end} dt / a = (1 / H_0) ∫_{a_start}^{a_end} da / (a² E(a))`
/// in seconds (Quinn et al. 1997; Springel 2005).
///
/// Positive when `a_end > a_start`, negative when `a_end < a_start`, and zero
/// when equal. For static comoving acceleration `g_com = -∇_x φ_com`, a kick
/// update shifts canonical momentum `p = a² ẋ` by `Δp = g_com · K(a_start, a_end)`.
pub fn comoving_kick_factor(
    params: &CosmologyParams,
    a_start: ScaleFactor,
    a_end: ScaleFactor,
) -> Result<TimeDelta, CosmologyError> {
    let s = a_start.get();
    let e = a_end.get();
    if s == e {
        return Ok(TimeDelta::ZERO);
    }
    let (lo, hi, sign) = if s < e { (s, e, 1.0) } else { (e, s, -1.0) };
    validate_expansion_interval(params, lo, hi)?;

    let dimless = integrate_ln_a_with_breakpoints(params, lo, hi, "comoving_kick_factor", |u| {
        inv_a_e_at_ln_a(params, u).ok_or(CosmologyError::InvalidExpansionRegime {
            a_min: lo,
            a_max: hi,
            witness: u.exp(),
        })
    })?;

    let secs = sign * dimless / params.h0().as_inv_seconds();
    if !secs.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "comoving_kick_factor in seconds",
        });
    }
    Ok(TimeDelta::from_seconds(secs)?)
}

/// Computes the signed elapsed cosmic time `Δt = ∫_{a_start}^{a_end} da / (a H(a))`.
///
/// Positive when `a_end > a_start`, negative when `a_end < a_start`, and zero
/// when `a_start == a_end`. Works for all monotonically expanding intervals,
/// including pure de Sitter (`Ω_Λ = 1`).
pub fn elapsed_time(
    params: &CosmologyParams,
    a_start: ScaleFactor,
    a_end: ScaleFactor,
) -> Result<TimeDelta, CosmologyError> {
    let s = a_start.get();
    let e = a_end.get();
    if s == e {
        return Ok(TimeDelta::ZERO);
    }
    let (lo, hi, sign) = if s < e { (s, e, 1.0) } else { (e, s, -1.0) };
    validate_expansion_interval(params, lo, hi)?;

    let dimless = integrate_ln_a_with_breakpoints(params, lo, hi, "elapsed_time", |u| {
        inv_e_at_ln_a(params, u).ok_or(CosmologyError::InvalidExpansionRegime {
            a_min: lo,
            a_max: hi,
            witness: u.exp(),
        })
    })?;

    let dt_s = sign * dimless / params.h0().as_inv_seconds();
    if !dt_s.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "elapsed_time in seconds",
        });
    }
    Ok(TimeDelta::from_seconds(dt_s)?)
}

/// Computes the cosmic age `t(a) = ∫_0^a da' / (a' H(a'))` from the Big Bang
/// (`a = 0`) to scale factor `a`.
///
/// Rejects cosmologies without a finite-time Big Bang (e.g., pure de Sitter)
/// with [`CosmologyError::NoFiniteBigBang`], and rejects intervals crossing a
/// turnaround or bounce with [`CosmologyError::InvalidExpansionRegime`].
pub fn cosmic_age(params: &CosmologyParams, a: ScaleFactor) -> Result<CosmicTime, CosmologyError> {
    let av = a.get();
    validate_expansion_interval(params, 0.0, av)?;
    if !has_finite_big_bang_asymptote(params) {
        return Err(CosmologyError::NoFiniteBigBang);
    }

    // Integrate from 0 to a_split using x = sqrt(a) to keep the integrand
    // smooth at x = 0, and integrate [a_split, av] in u = ln(a) to handle wide
    // multi-decade spans (e.g. tiny Omega_r or large a > 1) cleanly.
    let mut a_split = av.min(1.0);
    if let Some(a_eq) = matter_radiation_equality(params)? {
        if a_eq.get() < a_split {
            a_split = a_eq.get();
        }
    }

    let dimless_early = integrate_age_from_zero_sqrt(params, a_split)?;
    let dimless_late = if av > a_split {
        integrate_ln_a_with_breakpoints(params, a_split, av, "cosmic_age", |u| {
            inv_e_at_ln_a(params, u).ok_or(CosmologyError::InvalidExpansionRegime {
                a_min: a_split,
                a_max: av,
                witness: u.exp(),
            })
        })?
    } else {
        0.0
    };

    let t_s = (dimless_early + dimless_late) / params.h0().as_inv_seconds();
    if !t_s.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "cosmic_age in seconds",
        });
    }
    Ok(CosmicTime::non_negative(t_s)?)
}

/// Integrates `H_0 t(a_end)` on `[0, a_end]` (with `0 < a_end ≤ 1`) via
/// `a = x²`, `da = 2 x dx`, factoring out powers of `x` so the integrand is
/// analytic at `x = 0` in all three Big-Bang asymptotes.
fn integrate_age_from_zero_sqrt(
    params: &CosmologyParams,
    a_end: f64,
) -> Result<f64, CosmologyError> {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();
    let x_max = a_end.sqrt();

    if or > 0.0 {
        adaptive_gk15(0.0, x_max, QUAD_REL_TOL, "cosmic_age (radiation)", |x| {
            let x2 = x * x;
            let x4 = x2 * x2;
            let denom = or + om * x2 + ok * x4 + ol * x4 * x4;
            if denom <= 0.0 {
                return Err(CosmologyError::InvalidExpansionRegime {
                    a_min: 0.0,
                    a_max: a_end,
                    witness: x2,
                });
            }
            Ok(2.0 * x2 * x / denom.sqrt())
        })
    } else if om > 0.0 {
        adaptive_gk15(0.0, x_max, QUAD_REL_TOL, "cosmic_age (matter)", |x| {
            let x2 = x * x;
            let x4 = x2 * x2;
            let denom = om + ok * x2 + ol * x4 * x2;
            if denom <= 0.0 {
                return Err(CosmologyError::InvalidExpansionRegime {
                    a_min: 0.0,
                    a_max: a_end,
                    witness: x2,
                });
            }
            Ok(2.0 * x2 / denom.sqrt())
        })
    } else if ok > 0.0 {
        adaptive_gk15(0.0, x_max, QUAD_REL_TOL, "cosmic_age (curvature)", |x| {
            let x2 = x * x;
            let x4 = x2 * x2;
            let denom = ok + ol * x4;
            if denom <= 0.0 {
                return Err(CosmologyError::InvalidExpansionRegime {
                    a_min: 0.0,
                    a_max: a_end,
                    witness: x2,
                });
            }
            Ok(2.0 * x / denom.sqrt())
        })
    } else {
        Err(CosmologyError::NoFiniteBigBang)
    }
}

/// Computes the lookback time from today (`a_0 = 1`) to redshift `z`.
///
/// Positive for past epochs (`z > 0`), zero at `z = 0`, and negative for
/// future epochs (`-1 < z < 0`).
pub fn lookback_time(params: &CosmologyParams, z: Redshift) -> Result<TimeDelta, CosmologyError> {
    let a = scale_factor::from_redshift(z)?;
    elapsed_time(params, a, ScaleFactor::PRESENT)
}

/// Computes the signed line-of-sight comoving distance (Hogg 1999) between two
/// scale factors: `χ(a_start, a_end) = (c / H_0) ∫_{a_start}^{a_end} da / (a² E(a))`.
pub fn comoving_distance_between(
    params: &CosmologyParams,
    a_start: ScaleFactor,
    a_end: ScaleFactor,
) -> Result<ComovingLength, CosmologyError> {
    let s = a_start.get();
    let e = a_end.get();
    if s == e {
        return Ok(ComovingLength::ZERO);
    }
    let (lo, hi, sign) = if s < e { (s, e, 1.0) } else { (e, s, -1.0) };
    validate_expansion_interval(params, lo, hi)?;

    let dimless = integrate_ln_a_with_breakpoints(params, lo, hi, "comoving_distance", |u| {
        inv_a_e_at_ln_a(params, u).ok_or(CosmologyError::InvalidExpansionRegime {
            a_min: lo,
            a_max: hi,
            witness: u.exp(),
        })
    })?;

    let d_h = SPEED_OF_LIGHT_M_S / params.h0().as_inv_seconds();
    let chi_m = sign * d_h * dimless;
    if !chi_m.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "comoving_distance in meters",
        });
    }
    Ok(ComovingLength::from_meters(chi_m)?)
}

/// Computes the line-of-sight comoving distance `χ(z)` from today (`a_0 = 1`)
/// to redshift `z` (positive for `z > 0`, negative for `-1 < z < 0`).
pub fn comoving_distance(
    params: &CosmologyParams,
    z: Redshift,
) -> Result<ComovingLength, CosmologyError> {
    let a = scale_factor::from_redshift(z)?;
    comoving_distance_between(params, a, ScaleFactor::PRESENT)
}

/// Inverts `t(a) = target_time` for `a > 0` on the expanding branch using
/// bracketed Brent's method in `u = ln a`.
///
/// Rejects `target_time < 0`, `target_time == 0`
/// ([`CosmologyError::SingularityAtZeroTime`]), cosmologies without a finite
/// Big Bang ([`CosmologyError::NoFiniteBigBang`]), and target times beyond a
/// recollapsing universe's turnaround.
pub fn scale_factor_at_time(
    params: &CosmologyParams,
    target_time: CosmicTime,
) -> Result<ScaleFactor, CosmologyError> {
    let target_s = target_time.as_seconds();
    if target_s < 0.0 {
        return Err(CosmologyError::TimeInversionOutOfRange {
            target_s,
            reason: "cosmic age must be strictly positive (t > 0)",
        });
    }
    if target_s == 0.0 {
        return Err(CosmologyError::SingularityAtZeroTime);
    }
    if !has_finite_big_bang_asymptote(params) {
        return Err(CosmologyError::NoFiniteBigBang);
    }
    validate_expansion_interval(params, 0.0, 1.0)?;

    let t_now = cosmic_age(params, ScaleFactor::PRESENT)?.as_seconds();
    if t_now == target_s {
        return Ok(ScaleFactor::PRESENT);
    }

    let (u_lo, f_lo, u_hi, f_hi) = if target_s < t_now {
        let mut a_hi = 1.0_f64;
        let mut f_hi = t_now - target_s;
        let mut a_lo = 0.5_f64;
        let mut steps = 0;
        loop {
            steps += 1;
            if a_lo < 1.0e-150 || steps > 600 {
                return Err(CosmologyError::TimeInversionOutOfRange {
                    target_s,
                    reason: "target time is smaller than the representable lower bracket a = 1e-150",
                });
            }
            let t_lo = cosmic_age(params, ScaleFactor::new(a_lo)?)?.as_seconds();
            let f_lo = t_lo - target_s;
            if f_lo == 0.0 {
                return Ok(ScaleFactor::new(a_lo)?);
            }
            if f_lo < 0.0 {
                break (a_lo.ln(), f_lo, a_hi.ln(), f_hi);
            }
            a_hi = a_lo;
            f_hi = f_lo;
            a_lo *= 0.25;
        }
    } else {
        let mut a_lo = 1.0_f64;
        let mut t_lo = t_now;
        let mut a_hi = 2.0_f64;
        let mut steps = 0;
        loop {
            steps += 1;
            if a_hi > 1.0e150 || steps > 600 {
                return Err(CosmologyError::TimeInversionOutOfRange {
                    target_s,
                    reason: "target time exceeds the representable upper bracket a = 1e150",
                });
            }
            if let Err(err) = validate_expansion_interval(params, a_lo, a_hi) {
                let bad = match err {
                    CosmologyError::InvalidExpansionRegime { witness, .. } if witness > a_lo => {
                        witness
                    }
                    _ => a_hi,
                };
                return invert_before_turnaround(params, a_lo, t_lo, bad, target_s);
            }
            let t_hi = cosmic_age(params, ScaleFactor::new(a_hi)?)?.as_seconds();
            let f_hi = t_hi - target_s;
            if f_hi == 0.0 {
                return Ok(ScaleFactor::new(a_hi)?);
            }
            if f_hi > 0.0 {
                break (a_lo.ln(), t_lo - target_s, a_hi.ln(), f_hi);
            }
            a_lo = a_hi;
            t_lo = t_hi;
            a_hi *= 2.0;
        }
    };

    let u_root = brent_root(
        u_lo,
        f_lo,
        u_hi,
        f_hi,
        BRENT_XTOL,
        target_s * QUAD_REL_TOL * 4.0,
        "scale_factor_at_time",
        |u| {
            let a = ScaleFactor::new(u.exp())?;
            Ok(cosmic_age(params, a)?.as_seconds() - target_s)
        },
    )?;

    Ok(ScaleFactor::new(u_root.exp())?)
}

/// Locates the turnaround root `a_turn ∈ (a_lo, a_bad]` via bisection on
/// `E(a)² > 0`, integrates across the integrable `(a_turn - a)^{-1/2}`
/// singularity using the polynomial-factored substitution `a = a_turn (1 - z²)`,
/// and either returns the unique expanding-branch `a ∈ (a_lo, a_turn)` matching `target_s` or rejects
/// `target_s >= t(a_turn)` cleanly.
fn invert_before_turnaround(
    params: &CosmologyParams,
    a_lo: f64,
    t_lo: f64,
    a_bad: f64,
    target_s: f64,
) -> Result<ScaleFactor, CosmologyError> {
    let mut lo = a_lo;
    let mut hi = a_bad;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if is_e_squared_positive(params, mid)
            && validate_expansion_interval(params, a_lo, mid).is_ok()
        {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let a_turn = hi;
    let inv_at = 1.0 / a_turn;
    let inv_at2 = inv_at * inv_at;
    let inv_at3 = inv_at2 * inv_at;
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();
    // Exact factored quotient P(a_turn (1 - s)) = a_turn^4 * s * R(s)
    // using P(a_turn) = 0, avoiding catastrophic cancellation as s -> 0.
    let r0 = -(4.0 * ol + 2.0 * ok * inv_at2 + om * inv_at3);
    let r1 = 6.0 * ol + ok * inv_at2;
    let r2 = -4.0 * ol;
    let r3 = ol;
    if !r0.is_finite() || r0 <= 0.0 {
        return Err(CosmologyError::TimeInversionOutOfRange {
            target_s,
            reason: "target time reaches or exceeds a turnaround/loitering epoch",
        });
    }

    let z_max = (1.0 - a_lo * inv_at).max(0.0).sqrt();
    let h0_s = params.h0().as_inv_seconds();

    let elapsed_to_z = |z_end: f64| -> Result<f64, CosmologyError> {
        // Substitution a = a_turn (1 - z^2), da = -2 a_turn z dz:
        // ∫_{a_lo}^a da' / (a' E(a')) = ∫_{z_end}^{z_max} 2 (1 - z^2) / sqrt(R(z^2)) dz.
        let dimless = adaptive_gk15(z_end, z_max, QUAD_REL_TOL, "elapsed_near_turnaround", |z| {
            let s = z * z;
            let r = r0 + s * (r1 + s * (r2 + s * r3));
            if r <= 0.0 {
                return Err(CosmologyError::InvalidExpansionRegime {
                    a_min: a_lo,
                    a_max: a_turn,
                    witness: a_turn * (1.0 - s),
                });
            }
            Ok(2.0 * (1.0 - s) / r.sqrt())
        })?;
        Ok(dimless / h0_s)
    };

    let t_turn = t_lo + elapsed_to_z(0.0)?;
    if target_s >= t_turn {
        return Err(CosmologyError::TimeInversionOutOfRange {
            target_s,
            reason: "target time reaches or exceeds a turnaround/recollapse epoch",
        });
    }

    // f(z) = t(a_turn (1 - z^2)) - target_s: f(0) > 0, f(z_max) < 0.
    let z_root = brent_root(
        0.0,
        t_turn - target_s,
        z_max,
        t_lo - target_s,
        BRENT_XTOL * z_max.max(1.0),
        target_s.abs() * QUAD_REL_TOL * 4.0,
        "invert_before_turnaround",
        |z| Ok(t_lo + elapsed_to_z(z)? - target_s),
    )?;
    let a_root = (a_turn * (1.0 - z_root * z_root)).clamp(a_lo, lo);
    Ok(ScaleFactor::new(a_root)?)
}

/// Finds `a_end > 0` such that `elapsed_time(a_start, a_end) = dt`.
///
/// Works for both positive and negative `dt` and for pure de Sitter universes
/// (where `cosmic_age` is undefined).
pub fn scale_factor_after_elapsed(
    params: &CosmologyParams,
    a_start: ScaleFactor,
    dt: TimeDelta,
) -> Result<ScaleFactor, CosmologyError> {
    let dt_s = dt.as_seconds();
    if dt_s == 0.0 {
        return Ok(a_start);
    }
    let a0 = a_start.get();
    let _ = crate::friedmann::dimensionless_hubble(params, a_start)?;

    let u0 = a0.ln();
    let (u_lo, f_lo, u_hi, f_hi) = if dt_s > 0.0 {
        let mut u_lo = u0;
        let mut f_lo = -dt_s;
        let mut step = 0.5_f64;
        let mut iter = 0;
        loop {
            iter += 1;
            let u_hi = u_lo + step;
            let a_hi = u_hi.exp();
            if !a_hi.is_finite() || a_hi > 1.0e150 || iter > 400 {
                return Err(CosmologyError::TimeInversionOutOfRange {
                    target_s: dt_s,
                    reason: "elapsed time exceeds upper scale-factor bracket a = 1e150",
                });
            }
            if let Err(err) = validate_expansion_interval(params, u_lo.exp(), a_hi) {
                let a_lo = u_lo.exp();
                let bad = match err {
                    CosmologyError::InvalidExpansionRegime { witness, .. } if witness > a_lo => {
                        witness
                    }
                    _ => a_hi,
                };
                return invert_before_turnaround(params, a_lo, f_lo + dt_s, bad, dt_s);
            }
            let e_s = elapsed_time(params, a_start, ScaleFactor::new(a_hi)?)?.as_seconds();
            let f_hi = e_s - dt_s;
            if f_hi == 0.0 {
                return Ok(ScaleFactor::new(a_hi)?);
            }
            if f_hi > 0.0 {
                break (u_lo, f_lo, u_hi, f_hi);
            }
            u_lo = u_hi;
            f_lo = f_hi;
            step = (step * 2.0).min(16.0);
        }
    } else {
        let mut u_hi = u0;
        let mut f_hi = -dt_s; // > 0 since dt_s < 0
        let mut step = 0.5_f64;
        let mut iter = 0;
        loop {
            iter += 1;
            let u_lo = u_hi - step;
            let a_lo = u_lo.exp();
            if a_lo < 1.0e-150 || iter > 400 {
                return Err(CosmologyError::TimeInversionOutOfRange {
                    target_s: dt_s,
                    reason: "backward elapsed time passes Big Bang or lower bracket a = 1e-150",
                });
            }
            if validate_expansion_interval(params, a_lo, u_hi.exp()).is_err() {
                return Err(CosmologyError::TimeInversionOutOfRange {
                    target_s: dt_s,
                    reason: "backward elapsed time hits a bounce epoch",
                });
            }
            let e_s = elapsed_time(params, a_start, ScaleFactor::new(a_lo)?)?.as_seconds();
            let f_lo = e_s - dt_s;
            if f_lo == 0.0 {
                return Ok(ScaleFactor::new(a_lo)?);
            }
            if f_lo < 0.0 {
                break (u_lo, f_lo, u_hi, f_hi);
            }
            u_hi = u_lo;
            f_hi = f_lo;
            step = (step * 2.0).min(16.0);
        }
    };

    let u_root = brent_root(
        u_lo,
        f_lo,
        u_hi,
        f_hi,
        BRENT_XTOL,
        dt_s.abs() * QUAD_REL_TOL * 4.0,
        "scale_factor_after_elapsed",
        |u| {
            let a = ScaleFactor::new(u.exp())?;
            Ok(elapsed_time(params, a_start, a)?.as_seconds() - dt_s)
        },
    )?;

    Ok(ScaleFactor::new(u_root.exp())?)
}

/// Integrates a function of `u = ln a` on `[ln lo, ln hi]`, placing explicit
/// split points at `a = 1` (branch switch) and `a_eq` (when inside `(lo, hi)`).
fn integrate_ln_a_with_breakpoints<F>(
    params: &CosmologyParams,
    lo: f64,
    hi: f64,
    label: &'static str,
    f: F,
) -> Result<f64, CosmologyError>
where
    F: Fn(f64) -> Result<f64, CosmologyError>,
{
    let mut knots = vec![lo.ln(), hi.ln()];
    if lo < 1.0 && 1.0 < hi {
        knots.push(0.0);
    }
    if let Some(a_eq) = matter_radiation_equality(params)? {
        let ae = a_eq.get();
        if lo < ae && ae < hi {
            knots.push(ae.ln());
        }
    }
    knots.sort_by(f64::total_cmp);
    knots.dedup();

    let mut total = 0.0;
    for pair in knots.windows(2) {
        total += adaptive_gk15(pair[0], pair[1], QUAD_REL_TOL, label, &f)?;
    }
    Ok(total)
}

#[derive(Debug, Clone, Copy)]
struct SubInterval {
    lo: f64,
    hi: f64,
    value: f64,
    error: f64,
    id: usize,
}

impl PartialEq for SubInterval {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

impl Eq for SubInterval {}

impl PartialOrd for SubInterval {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SubInterval {
    fn cmp(&self, other: &Self) -> Ordering {
        self.error
            .total_cmp(&other.error)
            .then_with(|| other.id.cmp(&self.id))
    }
}

fn eval_gk15<F>(lo: f64, hi: f64, id: usize, f: &F) -> Result<SubInterval, CosmologyError>
where
    F: Fn(f64) -> Result<f64, CosmologyError>,
{
    let center = 0.5 * (lo + hi);
    let half_len = 0.5 * (hi - lo);
    let f_center = f(center)?;
    let mut res_g = WG[3] * f_center;
    let mut res_k = WGK[7] * f_center;

    for i in 0..7 {
        let abscissa = half_len * XGK[i];
        let f_sum = f(center - abscissa)? + f(center + abscissa)?;
        res_k += WGK[i] * f_sum;
        if i % 2 == 1 {
            res_g += WG[i / 2] * f_sum;
        }
    }

    let value = res_k * half_len;
    let error = (value - res_g * half_len).abs();
    if !value.is_finite() || !error.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "G7-K15 panel evaluation",
        });
    }
    Ok(SubInterval {
        lo,
        hi,
        value,
        error,
        id,
    })
}

fn adaptive_gk15<F>(
    lo: f64,
    hi: f64,
    rel_tol: f64,
    label: &'static str,
    f: F,
) -> Result<f64, CosmologyError>
where
    F: Fn(f64) -> Result<f64, CosmologyError>,
{
    if lo == hi {
        return Ok(0.0);
    }

    let initial = eval_gk15(lo, hi, 0, &f)?;
    let mut total_val = initial.value;
    let mut total_err = initial.error;
    let mut next_id = 1_usize;

    let mut heap = BinaryHeap::new();
    let mut unsplittable: Vec<SubInterval> = Vec::new();
    heap.push(initial);

    let mut subdivisions = 1_usize;
    loop {
        let abs_tol = (rel_tol * total_val.abs()).max(f64::MIN_POSITIVE * 64.0);
        if total_err <= abs_tol {
            break;
        }
        let Some(worst) = heap.pop() else {
            return Err(CosmologyError::QuadratureDidNotConverge {
                integral: label,
                estimated_error: total_err,
                tolerance: abs_tol,
                subdivisions,
            });
        };
        let mid = 0.5 * (worst.lo + worst.hi);
        if mid <= worst.lo || mid >= worst.hi {
            unsplittable.push(worst);
            continue;
        }
        if subdivisions >= QUAD_MAX_SUBDIVISIONS {
            return Err(CosmologyError::QuadratureDidNotConverge {
                integral: label,
                estimated_error: total_err,
                tolerance: abs_tol,
                subdivisions,
            });
        }

        let left = eval_gk15(worst.lo, mid, next_id, &f)?;
        next_id += 1;
        let right = eval_gk15(mid, worst.hi, next_id, &f)?;
        next_id += 1;

        total_val += (left.value + right.value) - worst.value;
        total_err += (left.error + right.error) - worst.error;
        total_err = total_err.max(0.0);

        heap.push(left);
        heap.push(right);
        subdivisions += 1;
    }

    // Sum subintervals in deterministic left-to-right order.
    let mut panels: Vec<SubInterval> = heap.into_vec();
    panels.extend(unsplittable);
    panels.sort_by(|a, b| a.lo.total_cmp(&b.lo));
    let mut sum = 0.0;
    for panel in panels {
        sum += panel.value;
    }
    Ok(sum)
}

/// Strictly bracketed Brent's method finding `x ∈ [a0, b0]` with `f(x) = 0`.
#[allow(clippy::too_many_arguments)]
fn brent_root<F>(
    mut a: f64,
    mut fa: f64,
    mut b: f64,
    mut fb: f64,
    xtol: f64,
    ftol: f64,
    problem: &'static str,
    f: F,
) -> Result<f64, CosmologyError>
where
    F: Fn(f64) -> Result<f64, CosmologyError>,
{
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..BRENT_MAX_ITERS {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + 0.5 * xtol;
        let m = 0.5 * (c - b);
        if m.abs() <= tol || fb.abs() <= ftol {
            return Ok(b);
        }

        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if (a - c).abs() == 0.0 {
                (2.0 * m * s, 1.0 - s)
            } else {
                let q0 = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * m * q0 * (q0 - r) - (b - a) * (r - 1.0)),
                    (q0 - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            let cond1 = 2.0 * p < 3.0 * m * q - (tol * q).abs();
            let cond2 = p < (0.5 * e * q).abs();
            if cond1 && cond2 {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        } else {
            d = m;
            e = m;
        }

        a = b;
        fa = fb;
        if d.abs() > tol {
            b += d;
        } else {
            b += tol.copysign(m);
        }
        fb = f(b)?;
    }

    Err(CosmologyError::RootFinderDidNotConverge {
        problem,
        max_iterations: BRENT_MAX_ITERS,
    })
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::HubbleRate;

    use super::*;

    #[test]
    fn gk15_integrates_even_monomials_to_machine_precision() {
        for deg in (0..=22).step_by(2) {
            let exact = 2.0 / f64::from(deg + 1);
            let panel = eval_gk15(-1.0, 1.0, 0, &|x| Ok(x.powi(deg))).unwrap();
            assert!(
                (panel.value - exact).abs() <= 1e-14 * exact,
                "deg={deg}: got {}, expected {exact}",
                panel.value
            );
        }
    }

    #[test]
    fn de_sitter_rejects_cosmic_age_but_computes_elapsed_time() {
        let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
        let ds = CosmologyParams::de_sitter(h0).unwrap();
        assert!(matches!(
            cosmic_age(&ds, ScaleFactor::PRESENT),
            Err(CosmologyError::NoFiniteBigBang)
        ));
        let a1 = ScaleFactor::new(0.25).unwrap();
        let a2 = ScaleFactor::new(4.0).unwrap();
        let dt = elapsed_time(&ds, a1, a2).unwrap().as_seconds();
        let expected = (4.0_f64 / 0.25).ln() / h0.as_inv_seconds();
        assert!((dt - expected).abs() <= 1e-13 * expected);
    }

    #[test]
    fn zero_time_is_rejected_as_singularity() {
        let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
        let eds = CosmologyParams::einstein_de_sitter(h0).unwrap();
        assert!(matches!(
            scale_factor_at_time(&eds, CosmicTime::ZERO),
            Err(CosmologyError::SingularityAtZeroTime)
        ));
    }
}
