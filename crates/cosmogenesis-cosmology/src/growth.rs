//! Sub-horizon linear matter growth factor `D(a)` and growth rate
//! `f(a) = d ln D / d ln a` for general FLRW cosmologies `(Ω_m, Ω_r, Ω_k, Ω_Λ)`
//! (Phase 4 — Slice 4B).
//!
//! # Governing Equation
//!
//! For pressureless, sub-horizon matter perturbations `δ_m` in an FLRW
//! background with smooth (unclustered) radiation and cosmological constant
//! `Λ` (Peebles 1980; Heath 1977):
//!
//! ```text
//! D''(x) + [2 + d ln E / dx] D'(x) - (3/2) Ω_m(a) D(x) = 0,   x = ln a,
//! ```
//!
//! where `c_1(a) = 2 + d ln E / dx = ½ [Ω_m(a) + 2 Ω_k(a) + 4 Ω_Λ(a)]`.
//!
//! Writing `f(x) = d ln D / dx = D'(x) / D(x)` converts the second-order ODE
//! into the strictly scale-invariant, overflow-free first-order Riccati system:
//!
//! ```text
//! f'(x)      = (3/2) Ω_m(a) - c_1(a) f(x) - f(x)²,
//! (ln D)'(x) = f(x).
//! ```
//!
//! Integration begins deep in radiation domination (when `Ω_r > 0`) on the
//! exact Mészáros (1974) growing mode `D(y) = 1 + (3/2) y`,
//! `f(y) = 1.5 y / (1 + 1.5 y)` with `y = a / a_eq`, or deep in matter
//! domination (when `Ω_r = 0`) on the exact Einstein–de Sitter mode `f = 1`,
//! and advances deterministically via classical RK4 with step `Δx ≤ 0.002`.
//!
//! # Validity & Limitations
//!
//! - Scale-independent (`k`-independent) sub-horizon growth; neglects
//!   massive-neutrino free-streaming, baryon pressure/Jeans suppression,
//!   radiation clustering near the horizon, and dark-energy perturbations.
//! - Requires `Ω_m > 0` and strictly positive `E(a)²` over the integration
//!   interval (no turnaround or bounce crossings).

use cosmogenesis_core::ScaleFactor;

use crate::{CosmologyError, CosmologyParams, validate_expansion_interval};

/// Maximum `|Δln a|` step for deterministic RK4 integration of `(f, ln D)`.
/// Gives global relative error `≲ 1e-11` across `a ∈ [1e-8, 10]`.
const MAX_RK4_DLN_A: f64 = 0.002;

/// Linear matter growth state at a single epoch `a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearGrowth {
    /// Target scale factor `a`.
    pub scale_factor: ScaleFactor,
    /// Normalized linear growth factor `D(a) / D(1.0)` (so `d_norm = 1` at `a = 1`).
    pub d_norm: f64,
    /// Dimensionless logarithmic growth rate `f(a) = d ln D / d ln a`.
    pub growth_rate: f64,
}

#[inline]
fn growth_rhs(x: f64, f: f64, om: f64, or: f64, ok: f64, ol: f64) -> Result<f64, CosmologyError> {
    // Multiply by a^4 to avoid overflow at tiny a (e.g. a = 1e-12).
    let a = x.exp();
    let a2 = a * a;
    let a4 = a2 * a2;
    let t_r = or;
    let t_m = om * a;
    let t_k = ok * a2;
    let t_l = ol * a4;
    let denom = t_r + t_m + t_k + t_l;
    if !denom.is_finite() || denom <= 0.0 {
        return Err(CosmologyError::InvalidGrowthDomain(format!(
            "E(a)^2 is non-positive or non-finite at a = {a:.6e}"
        )));
    }
    let inv = denom.recip();
    let om_a = t_m * inv;
    let ok_a = t_k * inv;
    let ol_a = t_l * inv;
    let c1 = 0.5 * (om_a + 2.0 * ok_a + 4.0 * ol_a);
    let df = 1.5 * om_a - c1 * f - f * f;
    if !df.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "linear growth Riccati RHS",
        });
    }
    Ok(df)
}

#[allow(clippy::too_many_arguments)]
fn integrate_segment(
    x0: f64,
    x1: f64,
    mut f: f64,
    mut ln_d: f64,
    om: f64,
    or: f64,
    ok: f64,
    ol: f64,
) -> Result<(f64, f64), CosmologyError> {
    if x1 <= x0 {
        return Ok((f, ln_d));
    }
    let span = x1 - x0;
    let n_steps = ((span / MAX_RK4_DLN_A).ceil() as usize).max(1);
    let h = span / (n_steps as f64);
    let half_h = 0.5 * h;
    for s in 0..n_steps {
        let x = x0 + (s as f64) * h;
        let k1_f = growth_rhs(x, f, om, or, ok, ol)?;
        let k1_d = f;

        let f2 = f + half_h * k1_f;
        let k2_f = growth_rhs(x + half_h, f2, om, or, ok, ol)?;
        let k2_d = f2;

        let f3 = f + half_h * k2_f;
        let k3_f = growth_rhs(x + half_h, f3, om, or, ok, ol)?;
        let k3_d = f3;

        let f4 = f + h * k3_f;
        let k4_f = growth_rhs(x + h, f4, om, or, ok, ol)?;
        let k4_d = f4;

        f += (h / 6.0) * (k1_f + 2.0 * k2_f + 2.0 * k3_f + k4_f);
        ln_d += (h / 6.0) * (k1_d + 2.0 * k2_d + 2.0 * k3_d + k4_d);
    }
    if !f.is_finite() || !ln_d.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "linear growth RK4 state",
        });
    }
    Ok((f, ln_d))
}

fn initial_growth_state(
    params: &CosmologyParams,
    a_min: f64,
) -> Result<(f64, f64), CosmologyError> {
    let om = params.omega_m().get();
    let or = params.omega_r().get();
    if om <= 0.0 {
        return Err(CosmologyError::InvalidGrowthDomain(
            "linear matter growth requires omega_m > 0".to_owned(),
        ));
    }
    let (a0, f0) = if or > 0.0 {
        let a_eq = or / om;
        let a0 = (1.0e-5 * a_eq).min(1.0e-3 * a_min).clamp(1.0e-18, 1.0e-7);
        let y0 = a0 / a_eq;
        // Exact Mészáros (1974) growing mode D(y) = 1 + 1.5 y.
        let f0 = (1.5 * y0) / (1.0 + 1.5 * y0);
        (a0, f0)
    } else {
        // Matter-dominated early universe: D(a) = a, f = 1.
        let a0 = (1.0e-5 * a_min).clamp(1.0e-18, 1.0e-7);
        (a0, 1.0)
    };
    Ok((a0, f0))
}

/// Evaluates the normalized linear growth factor `D(a) / D(1)` and growth rate
/// `f(a) = d ln D / d ln a` at `a`.
pub fn linear_growth(
    params: &CosmologyParams,
    a: ScaleFactor,
) -> Result<LinearGrowth, CosmologyError> {
    let av = a.get();
    let a_min = av.min(1.0);
    let a_max = av.max(1.0);
    let (a0, f0) = initial_growth_state(params, a_min)?;

    validate_expansion_interval(params, a0, a_max)?;

    let om = params.omega_m().get();
    let or = params.omega_r().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    let x0 = a0.ln();
    let xa = av.ln();
    let x1 = 0.0_f64; // ln(1.0)

    let (fa, ln_da, ln_d1) = if av <= 1.0 {
        let (fa, ln_da) = integrate_segment(x0, xa, f0, 0.0, om, or, ok, ol)?;
        let (_, ln_d1) = integrate_segment(xa, x1, fa, ln_da, om, or, ok, ol)?;
        (fa, ln_da, ln_d1)
    } else {
        let (f1, ln_d1) = integrate_segment(x0, x1, f0, 0.0, om, or, ok, ol)?;
        let (fa, ln_da) = integrate_segment(x1, xa, f1, ln_d1, om, or, ok, ol)?;
        (fa, ln_da, ln_d1)
    };

    let d_norm = (ln_da - ln_d1).exp();
    if !d_norm.is_finite() || d_norm <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "normalized linear growth factor D(a)/D(1)",
        });
    }
    Ok(LinearGrowth {
        scale_factor: a,
        d_norm,
        growth_rate: fa,
    })
}

/// Evaluates the normalized linear growth factor `D(a) / D(1)`.
pub fn linear_growth_factor(
    params: &CosmologyParams,
    a: ScaleFactor,
) -> Result<f64, CosmologyError> {
    Ok(linear_growth(params, a)?.d_norm)
}

/// Evaluates the dimensionless logarithmic linear growth rate `f(a) = d ln D / d ln a`
/// at `a` (does not require integrating to `a = 1`, so closed models with turnaround
/// `a_turn < 1` are supported for `a < a_turn`).
pub fn linear_growth_rate(params: &CosmologyParams, a: ScaleFactor) -> Result<f64, CosmologyError> {
    let av = a.get();
    let (a0, f0) = initial_growth_state(params, av)?;
    validate_expansion_interval(params, a0, av)?;
    let (fa, _) = integrate_segment(
        a0.ln(),
        av.ln(),
        f0,
        0.0,
        params.omega_m().get(),
        params.omega_r().get(),
        params.omega_k().get(),
        params.omega_lambda().get(),
    )?;
    Ok(fa)
}

/// Evaluates the growth-factor ratio `D(a_to) / D(a_from)` directly between
/// two arbitrary epochs (without requiring `a = 1` to precede turnaround).
pub fn linear_growth_ratio(
    params: &CosmologyParams,
    a_from: ScaleFactor,
    a_to: ScaleFactor,
) -> Result<f64, CosmologyError> {
    let af = a_from.get();
    let at = a_to.get();
    let a_min = af.min(at);
    let a_max = af.max(at);
    let (a0, f0) = initial_growth_state(params, a_min)?;
    validate_expansion_interval(params, a0, a_max)?;

    let om = params.omega_m().get();
    let or = params.omega_r().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    let (f_min, ln_d_min) = integrate_segment(a0.ln(), a_min.ln(), f0, 0.0, om, or, ok, ol)?;
    let (_, ln_d_max) = integrate_segment(a_min.ln(), a_max.ln(), f_min, ln_d_min, om, or, ok, ol)?;
    let diff = if at >= af {
        ln_d_max - ln_d_min
    } else {
        ln_d_min - ln_d_max
    };
    let ratio = diff.exp();
    if !ratio.is_finite() || ratio <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "linear growth ratio D(a_to)/D(a_from)",
        });
    }
    Ok(ratio)
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::{DensityParameter, HubbleRate};

    use super::*;
    use crate::DEFAULT_CLOSURE_TOLERANCE;

    fn h70() -> HubbleRate {
        HubbleRate::from_km_s_mpc(70.0).unwrap()
    }

    #[test]
    fn eds_growth_is_exact_d_equals_a_and_f_equals_one() {
        let eds = CosmologyParams::einstein_de_sitter(h70()).unwrap();
        for &av in &[1.0e-4, 0.01, 0.2, 0.5, 1.0, 2.0] {
            let g = linear_growth(&eds, ScaleFactor::new(av).unwrap()).unwrap();
            assert!(
                (g.d_norm - av).abs() / av < 1.0e-12,
                "a={av} d={}",
                g.d_norm
            );
            assert!(
                (g.growth_rate - 1.0).abs() < 1.0e-14,
                "a={av} f={}",
                g.growth_rate
            );
        }
    }

    #[test]
    fn meszaros_radiation_plus_matter_matches_exact_analytic_solution() {
        // Ω_m = 0.25, Ω_r = 0.75 -> a_eq = 3.0; exact D(y) = 1 + 1.5 y, f(y) = 1.5 y / (1 + 1.5 y).
        let p = CosmologyParams::new(
            h70(),
            DensityParameter::new(0.75).unwrap(),
            DensityParameter::new(0.25).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            DEFAULT_CLOSURE_TOLERANCE,
        )
        .unwrap();
        let a_eq = 3.0;
        let d1_exact = 1.0 + 1.5 * (1.0 / a_eq);
        for &av in &[1.0e-3, 0.1, 0.5, 1.0, 3.0, 10.0] {
            let y = av / a_eq;
            let d_exact = (1.0 + 1.5 * y) / d1_exact;
            let f_exact = (1.5 * y) / (1.0 + 1.5 * y);
            let g = linear_growth(&p, ScaleFactor::new(av).unwrap()).unwrap();
            assert!(
                (g.d_norm - d_exact).abs() / d_exact < 1.0e-10,
                "a={av} got={} exact={d_exact}",
                g.d_norm
            );
            assert!(
                (g.growth_rate - f_exact).abs() < 1.0e-10,
                "a={av} got={} exact={f_exact}",
                g.growth_rate
            );
        }
    }

    #[test]
    fn flat_lambda_cdm_matches_heath_integral_and_rejects_zero_matter() {
        let om = 0.315;
        let ol = 0.685;
        let p = CosmologyParams::new(
            HubbleRate::from_km_s_mpc(67.4).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            DensityParameter::new(om).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            DensityParameter::new(ol).unwrap(),
            DEFAULT_CLOSURE_TOLERANCE,
        )
        .unwrap();

        // Heath (1977) integral: D(a) ∝ E(a) ∫_0^a da' / (a' E(a'))^3.
        // Substitute a' = a * u^2 -> da' / (a' E)^3 = 2 a^(5/2) u^4 / (om + ol a^3 u^6)^(3/2) du,
        // which is C^∞ at u = 0 so composite Simpson converges at O(du^4) to ~1e-14.
        let heath_raw = |a: f64| -> f64 {
            let n = 4000usize;
            let du = 1.0 / (n as f64);
            let mut sum = 0.0;
            for i in 0..=n {
                let u = (i as f64) * du;
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                let u2 = u * u;
                let u4 = u2 * u2;
                let u6 = u4 * u2;
                let val = u4 * (om + ol * a.powi(3) * u6).powf(-1.5);
                sum += w * val;
            }
            let integral = 2.0 * a.powf(2.5) * sum * du / 3.0;
            let e_a = (om / a.powi(3) + ol).sqrt();
            e_a * integral
        };
        let h1 = heath_raw(1.0);
        for &av in &[0.02, 0.1, 0.25, 0.5, 0.8, 1.0, 1.5] {
            let d_ref = heath_raw(av) / h1;
            let g = linear_growth(&p, ScaleFactor::new(av).unwrap()).unwrap();
            assert!(
                (g.d_norm - d_ref).abs() / d_ref < 1.0e-10,
                "a={av} got={} heath={d_ref}",
                g.d_norm
            );
        }
        // Planck-like f(z=0) ≈ Ω_m^0.55 ≈ 0.529.
        let g0 = linear_growth(&p, ScaleFactor::PRESENT).unwrap();
        assert!(
            (g0.growth_rate - 0.5289).abs() < 2.0e-3,
            "f0={}",
            g0.growth_rate
        );

        // Zero-matter de Sitter is rejected explicitly.
        let ds = CosmologyParams::de_sitter(h70()).unwrap();
        assert!(matches!(
            linear_growth(&ds, ScaleFactor::PRESENT),
            Err(CosmologyError::InvalidGrowthDomain(_))
        ));
    }

    /// Smooth C^∞ Heath (1977) integral valid for any Ω_r = 0 FLRW `(Ω_m, Ω_k, Ω_Λ)`
    /// via `a' = a u²` -> `da' / (a' E)^3 = 2 a^(5/2) u^4 / (Ω_m + Ω_k a u² + Ω_Λ a³ u^6)^(3/2) du`.
    fn heath_zero_rad(a: f64, om: f64, ok: f64, ol: f64) -> f64 {
        let n = 4000usize;
        let du = 1.0 / (n as f64);
        let mut sum = 0.0;
        for i in 0..=n {
            let u = (i as f64) * du;
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let u2 = u * u;
            let u4 = u2 * u2;
            let u6 = u4 * u2;
            let val = u4 * (om + ok * a * u2 + ol * a.powi(3) * u6).powf(-1.5);
            sum += w * val;
        }
        let integral = 2.0 * a.powf(2.5) * sum * du / 3.0;
        let e_a = (om / a.powi(3) + ok / a.powi(2) + ol).sqrt();
        e_a * integral
    }

    #[test]
    fn open_closed_curvature_turnaround_and_planck_three_component() {
        // 1. Open matter-only FLRW: Ω_m = 0.3, Ω_k = 0.7, Ω_Λ = 0, Ω_r = 0.
        let open = CosmologyParams::new(
            h70(),
            DensityParameter::non_negative(0.0).unwrap(),
            DensityParameter::non_negative(0.3).unwrap(),
            DensityParameter::new(0.7).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            1.0e-12,
        )
        .unwrap();
        let h1_open = heath_zero_rad(1.0, 0.3, 0.7, 0.0);
        for &av in &[0.05, 0.25, 0.5, 1.0, 2.0] {
            let d_ref = heath_zero_rad(av, 0.3, 0.7, 0.0) / h1_open;
            let g = linear_growth(&open, ScaleFactor::new(av).unwrap()).unwrap();
            assert!(
                (g.d_norm - d_ref).abs() / d_ref < 1.0e-10,
                "open a={av} got={} ref={d_ref}",
                g.d_norm
            );
        }

        // 2. Closed matter-only FLRW: Ω_m = 1.5, Ω_k = -0.5, Ω_Λ = 0 (a_turn = 3.0).
        let closed = CosmologyParams::new(
            h70(),
            DensityParameter::non_negative(0.0).unwrap(),
            DensityParameter::non_negative(1.5).unwrap(),
            DensityParameter::new(-0.5).unwrap(),
            DensityParameter::new(0.0).unwrap(),
            1.0e-12,
        )
        .unwrap();
        let h1_cl = heath_zero_rad(1.0, 1.5, -0.5, 0.0);
        for &av in &[0.05, 0.5, 1.0, 1.5, 2.2] {
            let d_ref = heath_zero_rad(av, 1.5, -0.5, 0.0) / h1_cl;
            let g = linear_growth(&closed, ScaleFactor::new(av).unwrap()).unwrap();
            assert!(
                (g.d_norm - d_ref).abs() / d_ref < 1.0e-10,
                "closed a={av} got={} ref={d_ref}",
                g.d_norm
            );
            // Closed matter-only grows faster than EdS: f > 1 for a > 0.
            assert!(g.growth_rate > 1.0, "closed a={av} f={}", g.growth_rate);
        }
        // Past turnaround (a >= 3.0) must return an error.
        assert!(linear_growth(&closed, ScaleFactor::new(3.05).unwrap()).is_err());

        // 3. Full 3-component Planck-like (Ω_r + Ω_m + Ω_Λ) and convenience wrappers.
        let planck = CosmologyParams::planck_2018_flat_reference().unwrap();
        let mut prev_d = 0.0_f64;
        for &av in &[1.0e-4, 1.0e-3, 1.0e-2, 0.1, 0.5, 1.0, 2.0] {
            let sf = ScaleFactor::new(av).unwrap();
            let g = linear_growth(&planck, sf).unwrap();
            assert!(g.d_norm > prev_d);
            assert!(g.growth_rate > 0.0 && g.growth_rate < 1.0);
            assert_eq!(linear_growth_factor(&planck, sf).unwrap(), g.d_norm);
            let fr = linear_growth_rate(&planck, sf).unwrap();
            assert!((fr - g.growth_rate).abs() < 1.0e-12);
            prev_d = g.d_norm;
        }
        // At z = 50 (a = 1/51), ratio D(0.5)/D(0.02) matches individual d_norm ratio.
        let a1 = ScaleFactor::new(0.02).unwrap();
        let a2 = ScaleFactor::new(0.5).unwrap();
        let ratio = linear_growth_ratio(&planck, a1, a2).unwrap();
        let g1 = linear_growth(&planck, a1).unwrap();
        let g2 = linear_growth(&planck, a2).unwrap();
        assert!((ratio - g2.d_norm / g1.d_norm).abs() / ratio < 1.0e-12);
        // Reversed ratio equals reciprocal.
        let rev = linear_growth_ratio(&planck, a2, a1).unwrap();
        assert!((rev * ratio - 1.0).abs() < 1.0e-12);
    }
}
