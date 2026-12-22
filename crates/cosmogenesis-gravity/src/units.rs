//! Internal `O(1)` mechanical code-unit scaling for gravitational solvers.
//!
//! Direct `O(N²)` summation squares particle separations and masses. In SI units
//! this risks premature overflow/underflow for extreme astrophysical scales, and
//! [`CodeUnits`] maps all quantities into well-conditioned internal `f64` units
//! defined by three strictly positive normal scale factors `(L, M, T)`:
//!
//! - `r_si = r_code * L` (`m`)
//! - `m_si = m_code * M` (`kg`)
//! - `t_si = t_code * T` (`s`)
//! - `v_si = v_code * (L / T)` (`m s⁻¹`)
//! - `a_si = a_code * (L / T²)` (`m s⁻²`)
//! - `Φ_si = Φ_code * (L / T)²` (`m² s⁻² = J kg⁻¹`)
//! - `E_si = E_code * M (L / T)²` (`J`)
//! - `G_code = G_SI * M * T² / L³`
//!
//! # Bit-Exact SI Round-Trip Option
//!
//! Arbitrary scales (such as `1 au` and `1 M_☉`) can introduce `≤ 1 ULP` drift
//! during `(x_code * L) / L` conversion at checkpoint boundaries. When exact
//! 0-ULP `SI ↔ code` round-trips are desired (e.g., bit-identical checkpoint
//! resume across SI JSON snapshots), construct scales with
//! [`CodeUnits::from_si_particles_exact_roundtrip`], which snaps `L`, `M`, and
//! `T` to exact IEEE-754 normal powers of two (`2^k`) so multiplication and
//! division only alter exponents while keeping `x`, `m`, `v`, and `G_code`
//! near `O(1)`.

use cosmogenesis_core::{
    Mass, Vec3,
    constants::{
        ASTRONOMICAL_UNIT_M, GRAVITATIONAL_CONSTANT_SI, NOMINAL_SOLAR_GM_SI, NOMINAL_SOLAR_MASS_KG,
    },
};

use crate::GravityError;

/// Canonicalize `-0.0` to `+0.0`.
#[inline]
pub(crate) fn norm_zero(v: f64) -> f64 {
    if v == 0.0 { 0.0 } else { v }
}

/// Returns `true` if `x` is a strictly positive IEEE-754 normal power of two (`2^k`).
#[inline]
fn is_normal_pow2(x: f64) -> bool {
    x > 0.0 && x.is_normal() && (x.to_bits() & 0x000f_ffff_ffff_ffff) == 0
}

/// Returns the largest IEEE-754 normal power of two `<= x` for `x > 0` normal.
#[inline]
fn floor_pow2(x: f64) -> f64 {
    debug_assert!(x > 0.0 && x.is_normal());
    f64::from_bits(x.to_bits() & 0x7ff0_0000_0000_0000)
}

/// Computes `T = sqrt(L³ / (G * M))` safely without premature `L³` overflow.
fn dynamical_time_s(length_m: f64, gm_m3_s2: f64) -> f64 {
    let direct = (length_m * length_m) * (length_m / gm_m3_s2);
    if direct.is_normal() && direct > 0.0 {
        let t = direct.sqrt();
        if t.is_normal() && t > 0.0 {
            return t;
        }
    }
    (1.5 * length_m.ln() - 0.5 * gm_m3_s2.ln()).exp()
}

/// Computes `G_code = G_SI * M * T² / L³` safely without premature `L³` overflow.
fn compute_g_code(length_m: f64, mass_kg: f64, time_s: f64) -> f64 {
    let direct = (GRAVITATIONAL_CONSTANT_SI * mass_kg / length_m)
        * (time_s / length_m)
        * (time_s / length_m);
    if direct.is_normal() && direct > 0.0 {
        return direct;
    }
    (GRAVITATIONAL_CONSTANT_SI.ln() + mass_kg.ln() + 2.0 * time_s.ln() - 3.0 * length_m.ln()).exp()
}

/// Immutable, validated internal code-unit system `(L, M, T)` and derived scales.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CodeUnits {
    length_m: f64,
    mass_kg: f64,
    time_s: f64,
    velocity_m_s: f64,
    accel_m_s2: f64,
    potential_j_kg: f64,
    energy_j: f64,
    momentum_kg_m_s: f64,
    angular_momentum_kg_m2_s: f64,
    g_code: f64,
}

impl CodeUnits {
    /// Constructs a custom unit system from strictly positive normal SI base
    /// units `(length_m, mass_kg, time_s)`.
    ///
    /// Verifies that all derived mechanical conversion factors and `G_code`
    /// remain strictly positive and finite (normal) in IEEE-754 `f64`.
    pub fn new(length_m: f64, mass_kg: f64, time_s: f64) -> Result<Self, GravityError> {
        let g_code = if length_m > 0.0 && mass_kg > 0.0 && time_s > 0.0 {
            compute_g_code(length_m, mass_kg, time_s)
        } else {
            f64::NAN
        };
        Self::from_parts(length_m, mass_kg, time_s, g_code)
    }

    fn from_parts(
        length_m: f64,
        mass_kg: f64,
        time_s: f64,
        g_code: f64,
    ) -> Result<Self, GravityError> {
        let check = |name: &str, v: f64| -> Result<f64, GravityError> {
            if !v.is_normal() || v <= 0.0 {
                return Err(GravityError::InvalidUnits(format!(
                    "{name} must be a finite positive normal f64, got {v}"
                )));
            }
            Ok(v)
        };
        let l = check("length_m", length_m)?;
        let m = check("mass_kg", mass_kg)?;
        let t = check("time_s", time_s)?;
        let g = check("g_code", g_code)?;

        let v = check("velocity_m_s (L/T)", l / t)?;
        let a = check("accel_m_s2 (L/T^2)", v / t)?;
        let phi = check("potential_j_kg (L/T)^2", v * v)?;
        let p = check("momentum_kg_m_s (M*L/T)", m * v)?;
        let j = check("angular_momentum_kg_m2_s (M*L^2/T)", p * l)?;
        let e = check("energy_j (M*(L/T)^2)", p * v)?;

        Ok(Self {
            length_m: l,
            mass_kg: m,
            time_s: t,
            velocity_m_s: v,
            accel_m_s2: a,
            potential_j_kg: phi,
            energy_j: e,
            momentum_kg_m_s: p,
            angular_momentum_kg_m2_s: j,
            g_code: g,
        })
    }

    /// Identity SI unit system (`L = 1 m`, `M = 1 kg`, `T = 1 s`, `G_code = G_SI`).
    #[must_use]
    pub fn si() -> Self {
        Self::from_parts(1.0, 1.0, 1.0, GRAVITATIONAL_CONSTANT_SI)
            .expect("SI base units are strictly normal")
    }

    /// Constructs a gravitational unit system with `G_code = 1` from `(L, M)`
    /// by setting `T = sqrt(L³ / (G_SI * M))`.
    pub fn with_unit_g(length_m: f64, mass_kg: f64) -> Result<Self, GravityError> {
        if !length_m.is_normal() || length_m <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "length_m must be finite positive normal, got {length_m}"
            )));
        }
        if !mass_kg.is_normal() || mass_kg <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "mass_kg must be finite positive normal, got {mass_kg}"
            )));
        }
        let gm = GRAVITATIONAL_CONSTANT_SI * mass_kg;
        if !gm.is_normal() || gm <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "G_SI * mass_kg must be finite positive normal, got {gm}"
            )));
        }
        let time_s = dynamical_time_s(length_m, gm);
        Self::from_parts(length_m, mass_kg, time_s, 1.0)
    }

    /// Dimensionless-style `G = 1` astronomical unit system (`L = 1 au`,
    /// `M = NOMINAL_SOLAR_MASS_KG`, `T = sqrt(au³ / (GM)_☉^N) ≈ 58.132 d`,
    /// `G_code = 1`).
    ///
    /// Using the exact IAU 2015 Resolution B3 `(GM)_☉^N` directly avoids the
    /// rounding error of `G * M_☉` when setting `T`. Note that converting an
    /// arbitrary SI mass `m_si` via `m_si / NOMINAL_SOLAR_MASS_KG` still carries
    /// the `2.2 × 10⁻⁵` uncertainty of `G` unless the mass was originally given
    /// in solar masses.
    #[must_use]
    pub fn solar_au() -> Self {
        let time_s = dynamical_time_s(ASTRONOMICAL_UNIT_M, NOMINAL_SOLAR_GM_SI);
        Self::from_parts(ASTRONOMICAL_UNIT_M, NOMINAL_SOLAR_MASS_KG, time_s, 1.0)
            .expect("solar_au units are strictly normal")
    }

    /// Derives `O(1)` exact power-of-two scales `(L, M, T)` from SI particle
    /// masses and positions so every `SI ↔ code` conversion is 0-ULP bit-exact
    /// (for normal operands without underflow).
    ///
    /// - `M = 2^floor(log2(Σ m_i))` (fallback `1.0 kg` if all particles are massless).
    /// - `L = 2^floor(log2(max_i ||r_i||_max))` (fallback `1.0 m` if all positions are at origin).
    /// - `T = 2^floor(log2(sqrt(L³ / (G_SI * M))))`, giving `G_code ∈ [0.25, 1.0]`.
    ///
    /// **Checkpoint resume note:** Because `max_i ||r_i||` changes as particles
    /// move, callers resuming from a snapshot should reuse the same `CodeUnits`
    /// instance (e.g., persisted or derived once from the initial configuration)
    /// rather than recomputing `L` mid-run if bit-identical continuation is required.
    pub fn from_si_particles_exact_roundtrip(
        masses_kg: &[Mass],
        positions_m: &[Vec3],
    ) -> Result<Self, GravityError> {
        let total_mass: f64 = masses_kg.iter().map(|m| m.as_kg()).sum();
        if !total_mass.is_finite() {
            return Err(GravityError::InvalidUnits(
                "sum of particle masses overflowed f64".to_owned(),
            ));
        }
        let m_unit = if total_mass > 0.0 && total_mass.is_normal() {
            floor_pow2(total_mass)
        } else if total_mass == 0.0 {
            1.0
        } else {
            return Err(GravityError::InvalidUnits(format!(
                "total mass {total_mass} is subnormal"
            )));
        };

        let mut max_coord = 0.0_f64;
        for pos in positions_m {
            for &c in &pos.to_array() {
                max_coord = max_coord.max(c.abs());
            }
        }
        let l_unit = if max_coord > 0.0 && max_coord.is_normal() {
            floor_pow2(max_coord)
        } else if max_coord == 0.0 {
            1.0
        } else {
            return Err(GravityError::InvalidUnits(format!(
                "maximum coordinate {max_coord} is subnormal"
            )));
        };

        let gm = GRAVITATIONAL_CONSTANT_SI * m_unit;
        if !gm.is_normal() || gm <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "G_SI * m_unit is not normal ({gm})"
            )));
        }
        let t_dyn = dynamical_time_s(l_unit, gm);
        if !t_dyn.is_normal() || t_dyn <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "derived dynamical time is not normal ({t_dyn})"
            )));
        }
        let t_unit = floor_pow2(t_dyn);
        Self::new(l_unit, m_unit, t_unit)
    }

    /// Derives `O(1)` exact power-of-two scales `(L, M, T)` from a conserved
    /// periodic comoving box length `box_size_m` and total particle mass
    /// `total_mass_kg` (fallback `1.0 kg` if zero).
    ///
    /// Because both `box_size_m` and total mass are invariant across a comoving
    /// simulation, reconstructing `CodeUnits` with this helper at checkpoint
    /// resume yields the exact same `(L, M, T)` and guarantees 0-ULP bit-exact
    /// `SI ↔ code` round-trips for all normal coordinates and momenta.
    pub fn from_comoving_box_exact_roundtrip(
        box_size_m: f64,
        total_mass_kg: f64,
    ) -> Result<Self, GravityError> {
        if !box_size_m.is_normal() || box_size_m <= 0.0 {
            return Err(GravityError::InvalidBoxSize(format!(
                "box_size_m must be finite positive normal, got {box_size_m}"
            )));
        }
        if !total_mass_kg.is_finite() || total_mass_kg < 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "total_mass_kg must be finite and >= 0, got {total_mass_kg}"
            )));
        }
        let l_unit = floor_pow2(box_size_m);
        let m_unit = if total_mass_kg == 0.0 {
            1.0
        } else if total_mass_kg.is_normal() {
            floor_pow2(total_mass_kg)
        } else {
            return Err(GravityError::InvalidUnits(format!(
                "total_mass_kg {total_mass_kg} is subnormal"
            )));
        };
        let gm = GRAVITATIONAL_CONSTANT_SI * m_unit;
        if !gm.is_normal() || gm <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "G_SI * m_unit is not normal ({gm})"
            )));
        }
        let t_dyn = dynamical_time_s(l_unit, gm);
        if !t_dyn.is_normal() || t_dyn <= 0.0 {
            return Err(GravityError::InvalidUnits(format!(
                "derived dynamical time is not normal ({t_dyn})"
            )));
        }
        Self::new(l_unit, m_unit, floor_pow2(t_dyn))
    }

    /// Returns `true` when `L`, `M`, and `T` are all IEEE-754 normal powers of
    /// two, guaranteeing 0-ULP `SI ↔ code` scaling for normal quantities.
    #[inline]
    #[must_use]
    pub fn is_exact_pow2_roundtrip(&self) -> bool {
        is_normal_pow2(self.length_m) && is_normal_pow2(self.mass_kg) && is_normal_pow2(self.time_s)
    }

    /// Length scale `L` in meters (`m`).
    #[inline]
    #[must_use]
    pub const fn length_m(&self) -> f64 {
        self.length_m
    }

    /// Mass scale `M` in kilograms (`kg`).
    #[inline]
    #[must_use]
    pub const fn mass_kg(&self) -> f64 {
        self.mass_kg
    }

    /// Time scale `T` in seconds (`s`).
    #[inline]
    #[must_use]
    pub const fn time_s(&self) -> f64 {
        self.time_s
    }

    /// Velocity scale `V = L / T` in `m s⁻¹`.
    #[inline]
    #[must_use]
    pub const fn velocity_m_s(&self) -> f64 {
        self.velocity_m_s
    }

    /// Acceleration scale `A = L / T²` in `m s⁻²`.
    #[inline]
    #[must_use]
    pub const fn accel_m_s2(&self) -> f64 {
        self.accel_m_s2
    }

    /// Specific gravitational potential scale `V²` in `J kg⁻¹` (`m² s⁻²`).
    #[inline]
    #[must_use]
    pub const fn potential_j_kg(&self) -> f64 {
        self.potential_j_kg
    }

    /// Energy scale `M V²` in joules (`J`).
    #[inline]
    #[must_use]
    pub const fn energy_j(&self) -> f64 {
        self.energy_j
    }

    /// Linear momentum scale `M V` in `kg m s⁻¹`.
    #[inline]
    #[must_use]
    pub const fn momentum_kg_m_s(&self) -> f64 {
        self.momentum_kg_m_s
    }

    /// Angular momentum scale `M L V` in `kg m² s⁻¹`.
    #[inline]
    #[must_use]
    pub const fn angular_momentum_kg_m2_s(&self) -> f64 {
        self.angular_momentum_kg_m2_s
    }

    /// Dimensionless-in-code gravitational constant `G_code = G_SI * M * T² / L³`.
    #[inline]
    #[must_use]
    pub const fn g_code(&self) -> f64 {
        self.g_code
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;

    use cosmogenesis_core::constants::{JULIAN_DAY_S, MEGAPARSEC_M};

    use super::*;

    #[test]
    fn solar_au_period_matches_sidereal_year_and_unit_g() {
        let u = CodeUnits::solar_au();
        assert_eq!(u.g_code(), 1.0);
        let sidereal_year_days = TAU * u.time_s() / JULIAN_DAY_S;
        assert!((sidereal_year_days - 365.256_36).abs() < 1.0e-3);
        let rel_g = (compute_g_code(u.length_m(), u.mass_kg(), u.time_s()) - 1.0).abs();
        assert!(rel_g < 1.0e-15);
    }

    #[test]
    fn pow2_units_give_zero_ulp_si_round_trip() {
        let masses = [Mass::from_kg(NOMINAL_SOLAR_MASS_KG).unwrap()];
        let positions =
            [Vec3::try_new(ASTRONOMICAL_UNIT_M, -0.3 * ASTRONOMICAL_UNIT_M, 0.0).unwrap()];
        let u = CodeUnits::from_si_particles_exact_roundtrip(&masses, &positions).unwrap();
        assert!(u.is_exact_pow2_roundtrip());
        assert!(u.g_code() >= 0.25 && u.g_code() <= 1.0);

        let x_si = positions[0].x();
        assert_eq!(
            ((x_si / u.length_m()) * u.length_m()).to_bits(),
            x_si.to_bits()
        );
        let y_si = positions[0].y();
        assert_eq!(
            ((y_si / u.length_m()) * u.length_m()).to_bits(),
            y_si.to_bits()
        );
        let v_si = 29_784.691_8;
        assert_eq!(
            ((v_si / u.velocity_m_s()) * u.velocity_m_s()).to_bits(),
            v_si.to_bits()
        );
    }

    #[test]
    fn rejects_invalid_and_extreme_units() {
        assert!(CodeUnits::new(0.0, 1.0, 1.0).is_err());
        assert!(CodeUnits::new(-1.0, 1.0, 1.0).is_err());
        assert!(CodeUnits::new(f64::NAN, 1.0, 1.0).is_err());
        assert!(CodeUnits::with_unit_g(1.0e300, 1.0).is_err());
        // Cosmological scales remain well-conditioned.
        let cosmo = CodeUnits::with_unit_g(100.0 * MEGAPARSEC_M, 1.0e46).unwrap();
        assert_eq!(cosmo.g_code(), 1.0);
        assert!(cosmo.time_s().is_normal() && cosmo.energy_j().is_normal());
    }
}
