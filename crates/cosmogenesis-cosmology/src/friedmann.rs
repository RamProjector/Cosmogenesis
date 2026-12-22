//! Friedmann equation, critical density, evolving density parameters,
//! deceleration parameter, equality epochs, and expansion-regime validation.
//!
//! Governing background equation (with `a_0 = 1` and `w_Λ = -1`):
//!
//! `H(a)² = H_0² E(a)² = H_0² [Ω_r / a⁴ + Ω_m / a³ + Ω_k / a² + Ω_Λ]`.

use core::f64::consts::PI;

use cosmogenesis_core::{
    HubbleRate, MassDensity, ScaleFactor, constants::GRAVITATIONAL_CONSTANT_SI,
};

use crate::{CosmologyError, CosmologyParams};

/// Relative density parameters `Ω_i(a) = ρ_i(a) / ρ_crit(a)` evaluated at a
/// given scale factor `a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DensityParametersAtEpoch {
    /// Radiation fraction `Ω_r(a)`.
    pub omega_r: f64,
    /// Matter fraction `Ω_m(a)`.
    pub omega_m: f64,
    /// Spatial curvature contribution `Ω_k(a)`.
    pub omega_k: f64,
    /// Dark energy fraction `Ω_Λ(a)`.
    pub omega_lambda: f64,
}

impl DensityParametersAtEpoch {
    /// Sum `Ω_r(a) + Ω_m(a) + Ω_k(a) + Ω_Λ(a)` (identically `1.0` up to
    /// floating-point roundoff for any epoch where `E(a)² > 0`).
    #[inline]
    #[must_use]
    pub fn sum(self) -> f64 {
        self.omega_r + self.omega_m + self.omega_k + self.omega_lambda
    }

    /// Returns the component contributing the largest positive `Ω_i(a)` at
    /// this epoch.
    #[must_use]
    pub fn dominant(self) -> DominantComponent {
        let candidates = [
            (DominantComponent::Radiation, self.omega_r),
            (DominantComponent::Matter, self.omega_m),
            (DominantComponent::Curvature, self.omega_k),
            (DominantComponent::DarkEnergy, self.omega_lambda),
        ];
        let mut best = candidates[0];
        for item in candidates.into_iter().skip(1) {
            if item.1 > best.1 {
                best = item;
            }
        }
        best.0
    }
}

/// Component with the largest `Ω_i(a)` contribution at a given epoch.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DominantComponent {
    /// Radiation (`Ω_r / a⁴`).
    Radiation,
    /// Non-relativistic matter (`Ω_m / a³`).
    Matter,
    /// Spatial curvature (`Ω_k / a²`).
    Curvature,
    /// Cosmological constant / dark energy (`Ω_Λ`).
    DarkEnergy,
}

impl core::fmt::Display for DominantComponent {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Radiation => write!(f, "radiation"),
            Self::Matter => write!(f, "matter"),
            Self::Curvature => write!(f, "curvature"),
            Self::DarkEnergy => write!(f, "dark_energy"),
        }
    }
}

/// Evaluates the scaled Friedmann polynomial
/// `P(a) = a⁴ E(a)² = Ω_r + Ω_m a + Ω_k a² + Ω_Λ a⁴`.
///
/// Well-behaved for `a ∈ [0, 1]` without dividing by tiny `a`.
#[inline]
pub(crate) fn friedmann_poly(params: &CosmologyParams, a: f64) -> f64 {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();
    let a2 = a * a;
    or + a * (om + a * (ok + ol * a2))
}

/// Evaluates the dimensionless squared Hubble factor
/// `E(a)² = Ω_r / a⁴ + Ω_m / a³ + Ω_k / a² + Ω_Λ`.
///
/// May return zero or a negative value in turnaround/forbidden regimes; use
/// [`dimensionless_hubble`] to enforce `E(a)² > 0`.
pub fn e_squared(params: &CosmologyParams, a: ScaleFactor) -> Result<f64, CosmologyError> {
    let av = a.get();
    let inv_a = 1.0 / av;
    if !inv_a.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "1 / a in e_squared",
        });
    }
    let inv_a2 = inv_a * inv_a;
    let inv_a3 = inv_a2 * inv_a;
    let inv_a4 = inv_a2 * inv_a2;

    let mut total = params.omega_lambda().get();
    let or = params.omega_r().get();
    if or != 0.0 {
        total += or * inv_a4;
    }
    let om = params.omega_m().get();
    if om != 0.0 {
        total += om * inv_a3;
    }
    let ok = params.omega_k().get();
    if ok != 0.0 {
        total += ok * inv_a2;
    }

    if !total.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "E(a)² in friedmann::e_squared",
        });
    }
    Ok(total)
}

/// Evaluates `E(a) = H(a) / H_0 = sqrt(E(a)²)`, rejecting `E(a)² ≤ 0`.
pub fn dimensionless_hubble(
    params: &CosmologyParams,
    a: ScaleFactor,
) -> Result<f64, CosmologyError> {
    let e2 = e_squared(params, a)?;
    if e2 <= 0.0 {
        return Err(CosmologyError::NonPositiveExpansionSquared { a, e_squared: e2 });
    }
    Ok(e2.sqrt())
}

/// Evaluates the Hubble expansion rate `H(a) = H_0 E(a)` (expanding branch,
/// `H(a) > 0`).
pub fn hubble_rate(params: &CosmologyParams, a: ScaleFactor) -> Result<HubbleRate, CosmologyError> {
    let e = dimensionless_hubble(params, a)?;
    let h = params.h0().as_inv_seconds() * e;
    if !h.is_finite() || h <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "H(a) = H_0 * E(a)",
        });
    }
    Ok(HubbleRate::positive_inv_seconds(h)?)
}

/// Computes the critical mass density `ρ_crit = 3 H² / (8 π G)` in `kg m⁻³`.
pub fn critical_density(h: HubbleRate) -> Result<MassDensity, CosmologyError> {
    let hv = h.as_inv_seconds();
    let rho = 3.0 * hv * hv / (8.0 * PI * GRAVITATIONAL_CONSTANT_SI);
    if !rho.is_finite() {
        return Err(CosmologyError::NumericalOverflow {
            context: "critical density 3 H² / (8 π G)",
        });
    }
    Ok(MassDensity::from_kg_m3(rho)?)
}

/// Computes the evolving dimensionless density parameters `Ω_i(a)` at scale
/// factor `a`.
///
/// Uses overflow-safe scaling for both `a ≤ 1` (via `P(a) = a⁴ E(a)²`) and
/// `a > 1` (via `E(a)²`).
pub fn density_parameters_at(
    params: &CosmologyParams,
    a: ScaleFactor,
) -> Result<DensityParametersAtEpoch, CosmologyError> {
    let av = a.get();
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    if av <= 1.0 {
        let a2 = av * av;
        let a4 = a2 * a2;
        let p = or + av * (om + av * (ok + ol * a2));
        if p <= 0.0 {
            let e2 = p / a4;
            return Err(CosmologyError::NonPositiveExpansionSquared {
                a,
                e_squared: if e2.is_finite() { e2 } else { -f64::INFINITY },
            });
        }
        Ok(DensityParametersAtEpoch {
            omega_r: or / p,
            omega_m: (om * av) / p,
            omega_k: (ok * a2) / p,
            omega_lambda: (ol * a4) / p,
        })
    } else {
        let inv_a = 1.0 / av;
        let inv_a2 = inv_a * inv_a;
        let inv_a3 = inv_a2 * inv_a;
        let inv_a4 = inv_a2 * inv_a2;
        let e2 = (if or != 0.0 { or * inv_a4 } else { 0.0 })
            + (if om != 0.0 { om * inv_a3 } else { 0.0 })
            + (if ok != 0.0 { ok * inv_a2 } else { 0.0 })
            + ol;
        if !e2.is_finite() {
            return Err(CosmologyError::NumericalOverflow {
                context: "E(a)² in density_parameters_at",
            });
        }
        if e2 <= 0.0 {
            return Err(CosmologyError::NonPositiveExpansionSquared { a, e_squared: e2 });
        }
        Ok(DensityParametersAtEpoch {
            omega_r: if or != 0.0 { (or * inv_a4) / e2 } else { 0.0 },
            omega_m: if om != 0.0 { (om * inv_a3) / e2 } else { 0.0 },
            omega_k: if ok != 0.0 { (ok * inv_a2) / e2 } else { 0.0 },
            omega_lambda: ol / e2,
        })
    }
}

/// Computes the deceleration parameter `q(a) = -ä a / ȧ² = Ω_r(a) + ½ Ω_m(a) - Ω_Λ(a)`.
pub fn deceleration_parameter(
    params: &CosmologyParams,
    a: ScaleFactor,
) -> Result<f64, CosmologyError> {
    let omegas = density_parameters_at(params, a)?;
    Ok(omegas.omega_r + 0.5 * omegas.omega_m - omegas.omega_lambda)
}

/// Scale factor of matter–radiation equality `a_eq = Ω_r / Ω_m`, or `None` if
/// either `Ω_r == 0` or `Ω_m == 0`.
pub fn matter_radiation_equality(
    params: &CosmologyParams,
) -> Result<Option<ScaleFactor>, CosmologyError> {
    let or = params.omega_r().get();
    let om = params.omega_m().get();
    if or == 0.0 || om == 0.0 {
        return Ok(None);
    }
    let a_eq = or / om;
    if !a_eq.is_finite() || a_eq <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "matter-radiation equality a_eq = Ω_r / Ω_m",
        });
    }
    Ok(Some(ScaleFactor::new(a_eq)?))
}

/// Scale factor of matter–dark-energy equality `a_mΛ = (Ω_m / Ω_Λ)^(1/3)`, or
/// `None` if either `Ω_m == 0` or `Ω_Λ ≤ 0`.
pub fn matter_lambda_equality(
    params: &CosmologyParams,
) -> Result<Option<ScaleFactor>, CosmologyError> {
    let om = params.omega_m().get();
    let ol = params.omega_lambda().get();
    if om == 0.0 || ol <= 0.0 {
        return Ok(None);
    }
    let ratio = om / ol;
    let a_ml = ratio.cbrt();
    if !a_ml.is_finite() || a_ml <= 0.0 {
        return Err(CosmologyError::NumericalOverflow {
            context: "matter-lambda equality (Ω_m / Ω_Λ)^(1/3)",
        });
    }
    Ok(Some(ScaleFactor::new(a_ml)?))
}

/// Returns `true` if the cosmology has a finite-time Big Bang at `a → 0⁺`
/// (i.e., `Ω_r > 0`, `Ω_m > 0`, or `Ω_k > 0`).
#[inline]
pub(crate) fn has_finite_big_bang_asymptote(params: &CosmologyParams) -> bool {
    params.omega_r().get() > 0.0 || params.omega_m().get() > 0.0 || params.omega_k().get() > 0.0
}

/// Evaluates `sign(P(a))` safely at large or small positive `a` without
/// overflowing `a⁴`.
#[inline]
pub(crate) fn is_e_squared_positive(params: &CosmologyParams, a: f64) -> bool {
    if a <= 0.0 {
        return false;
    }
    if a <= 1.0 {
        friedmann_poly(params, a) > 0.0
    } else {
        let inv_a = 1.0 / a;
        let inv_a2 = inv_a * inv_a;
        let or = params.omega_r().get();
        let om = params.omega_m().get();
        let ok = params.omega_k().get();
        let ol = params.omega_lambda().get();
        let val = (if or != 0.0 { or * inv_a2 * inv_a2 } else { 0.0 })
            + (if om != 0.0 { om * inv_a2 * inv_a } else { 0.0 })
            + (if ok != 0.0 { ok * inv_a2 } else { 0.0 })
            + ol;
        val > 0.0
    }
}

/// Verifies analytically that `E(a)² > 0` everywhere on `(a_min, a_max]` (and
/// at `a_min` whenever `a_min > 0`).
///
/// Uses the exact real roots of the depressed cubic derivative
/// `P'(a) = 4 Ω_Λ a³ + 2 Ω_k a + Ω_m = 0` of `P(a) = a⁴ E(a)²` whenever
/// `Ω_k < 0` or `Ω_Λ < 0`, avoiding sampling blind spots for bouncing or
/// loitering universes.
pub fn validate_expansion_interval(
    params: &CosmologyParams,
    a_min: f64,
    a_max: f64,
) -> Result<(), CosmologyError> {
    if !a_min.is_finite() || !a_max.is_finite() || a_min < 0.0 || a_max <= 0.0 || a_min > a_max {
        return Err(CosmologyError::NumericalOverflow {
            context: "invalid interval bounds in validate_expansion_interval",
        });
    }

    let or = params.omega_r().get();
    let om = params.omega_m().get();
    let ok = params.omega_k().get();
    let ol = params.omega_lambda().get();

    // Fast path: all coefficients non-negative and ΣΩ ≈ 1 > 0.
    if ok >= 0.0 && ol >= 0.0 {
        return Ok(());
    }

    // Check right endpoint a_max.
    if !is_e_squared_positive(params, a_max) {
        return Err(CosmologyError::InvalidExpansionRegime {
            a_min,
            a_max,
            witness: a_max,
        });
    }

    // Check left endpoint (or a -> 0+ leading asymptote when a_min == 0).
    if a_min > 0.0 {
        if !is_e_squared_positive(params, a_min) {
            return Err(CosmologyError::InvalidExpansionRegime {
                a_min,
                a_max,
                witness: a_min,
            });
        }
    } else if or == 0.0 && om == 0.0 && (ok < 0.0 || (ok == 0.0 && ol < 0.0)) {
        return Err(CosmologyError::InvalidExpansionRegime {
            a_min,
            a_max,
            witness: 0.0,
        });
    }

    // Check all interior positive critical points of P(a) = ol a^4 + ok a^2 + om a + or.
    for root in positive_critical_points(om, ok, ol) {
        if root > a_min && root < a_max && !is_e_squared_positive(params, root) {
            return Err(CosmologyError::InvalidExpansionRegime {
                a_min,
                a_max,
                witness: root,
            });
        }
    }

    Ok(())
}

/// Returns the strictly positive real roots of `4 ol a³ + 2 ok a + om = 0`.
pub(crate) fn positive_critical_points(om: f64, ok: f64, ol: f64) -> Vec<f64> {
    let mut roots = Vec::with_capacity(3);
    if ol == 0.0 {
        if ok != 0.0 {
            let a = -om / (2.0 * ok);
            if a.is_finite() && a > 0.0 {
                roots.push(a);
            }
        }
        return roots;
    }

    // Depressed cubic: a^3 + p a + q = 0
    let p = ok / (2.0 * ol);
    let q = om / (4.0 * ol);
    if !p.is_finite() || !q.is_finite() {
        return roots;
    }

    let half_q = 0.5 * q;
    let third_p = p / 3.0;
    let disc = half_q * half_q + third_p * third_p * third_p;

    if disc > 0.0 {
        let sqrt_d = disc.sqrt();
        let u = (-half_q + sqrt_d).cbrt();
        let v = (-half_q - sqrt_d).cbrt();
        let r = u + v;
        if r.is_finite() && r > 0.0 {
            roots.push(r);
        }
    } else if p == 0.0 {
        let r = (-q).cbrt();
        if r.is_finite() && r > 0.0 {
            roots.push(r);
        }
    } else {
        // Three real roots (including repeated root when disc == 0 and p < 0).
        let neg_third_p = (-third_p).max(0.0);
        let radius = 2.0 * neg_third_p.sqrt();
        let denom = neg_third_p * neg_third_p.sqrt();
        if denom > 0.0 {
            let cos_arg = (-half_q / denom).clamp(-1.0, 1.0);
            let phi = cos_arg.acos();
            for k in 0..3 {
                let r = radius * ((phi - 2.0 * PI * f64::from(k)) / 3.0).cos();
                if r.is_finite() && r > 0.0 {
                    roots.push(r);
                }
            }
        }
    }

    // One guarded Newton refinement step on each root for full f64 accuracy.
    for r in &mut roots {
        let f = 4.0 * ol * (*r) * (*r) * (*r) + 2.0 * ok * (*r) + om;
        let fp = 12.0 * ol * (*r) * (*r) + 2.0 * ok;
        if fp.is_finite() && fp.abs() > 0.0 {
            let candidate = *r - f / fp;
            if candidate.is_finite() && candidate > 0.0 {
                *r = candidate;
            }
        }
    }

    roots.sort_by(f64::total_cmp);
    roots
}

#[cfg(test)]
mod tests {
    use cosmogenesis_core::DensityParameter;

    use super::*;
    use crate::DEFAULT_CLOSURE_TOLERANCE;

    #[test]
    fn detects_bounce_and_recollapse_regimes() {
        let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();

        // Closed bouncing universe: Ω_m = 0.01, Ω_Λ = 2.0, Ω_k = -1.01
        let bounce = CosmologyParams::new(
            h0,
            DensityParameter::ZERO,
            DensityParameter::non_negative(0.01).unwrap(),
            DensityParameter::new(-1.01).unwrap(),
            DensityParameter::new(2.0).unwrap(),
            DEFAULT_CLOSURE_TOLERANCE,
        )
        .unwrap();
        assert!(matches!(
            validate_expansion_interval(&bounce, 0.0, 1.0),
            Err(CosmologyError::InvalidExpansionRegime { .. })
        ));

        // Closed matter-only universe: Ω_m = 2, Ω_k = -1 -> turnaround at a = 2
        let closed = CosmologyParams::new(
            h0,
            DensityParameter::ZERO,
            DensityParameter::non_negative(2.0).unwrap(),
            DensityParameter::new(-1.0).unwrap(),
            DensityParameter::ZERO,
            DEFAULT_CLOSURE_TOLERANCE,
        )
        .unwrap();
        assert!(validate_expansion_interval(&closed, 0.0, 1.9).is_ok());
        assert!(validate_expansion_interval(&closed, 0.0, 2.1).is_err());
    }

    #[test]
    fn deceleration_parameter_in_pure_models() {
        let h0 = HubbleRate::positive_km_s_mpc(70.0).unwrap();
        let a = ScaleFactor::PRESENT;
        let rad = CosmologyParams::radiation_only(h0).unwrap();
        let eds = CosmologyParams::einstein_de_sitter(h0).unwrap();
        let ds = CosmologyParams::de_sitter(h0).unwrap();
        let milne = CosmologyParams::milne(h0).unwrap();
        assert!((deceleration_parameter(&rad, a).unwrap() - 1.0).abs() < 1e-15);
        assert!((deceleration_parameter(&eds, a).unwrap() - 0.5).abs() < 1e-15);
        assert!((deceleration_parameter(&ds, a).unwrap() + 1.0).abs() < 1e-15);
        assert!(deceleration_parameter(&milne, a).unwrap().abs() < 1e-15);
    }
}
