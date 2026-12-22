//! MMSN-class protoplanetary disk with a luminosity-driven snow line.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::ASTRONOMICAL_UNIT_M;
use cosmogenesis_stars::SOLAR_METALLICITY_Z;
use cosmogenesis_stars::tracks::ms_luminosity_lsun;

/// MMSN gas surface density at 1 AU in g cm⁻² (Hayashi 1981: `Σ_gas ≈ 240 Σ_solid`).
pub const MMSN_SIGMA_GAS_1AU_CGS: f64 = 1.70e3;
/// MMSN solid surface density at 1 AU in g cm⁻² (Hayashi 1981).
pub const MMSN_SIGMA_SOLID_1AU_CGS: f64 = 7.0;
/// Ice condensation factor beyond the snow line (Kokubo & Ida 2002).
pub const F_ICE: f64 = 4.2;
/// Ice condensation temperature in kelvin.
pub const T_ICE_K: f64 = 170.0;
/// Hayashi passive-disk temperature at 1 AU for `L = L⊙`, in kelvin.
pub const SOLAR_T_1AU_K: f64 = 280.0;

/// Disk parameters. Metallicity is *inherited from the host star*
/// (ROADMAP: "disk mass/metallicity inherited from host star/environment").
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiskConfig {
    /// Disk gas mass in units of the MMSN gas mass (`f_d`).
    pub disk_mass_frac: f64,
    /// Metallicity `Z` (solar ≈ [`SOLAR_METALLICITY_Z`]); solids scale as `Z/Z⊙`.
    pub metallicity_z: f64,
    /// Surface-density index `p` (`Σ ∝ a^(−p)`), MMSN `p = 3/2`.
    pub density_index_p: f64,
}

impl Default for DiskConfig {
    fn default() -> Self {
        Self {
            disk_mass_frac: 1.0,
            metallicity_z: SOLAR_METALLICITY_Z,
            density_index_p: 1.5,
        }
    }
}

impl DiskConfig {
    /// Validates the configuration: finite positive `f_d`, `Z`, and `p`.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-positive/non-finite values.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (name, v, lo) in [
            ("disk_mass_frac", self.disk_mass_frac, 0.0),
            ("metallicity_z", self.metallicity_z, 0.0),
            ("density_index_p", self.density_index_p, 0.0),
        ] {
            if !(v.is_finite() && v > lo) {
                return Err(CoreError::OutOfRange {
                    quantity: name,
                    constraint: "finite and > 0",
                    value: v,
                });
            }
        }
        Ok(())
    }
}

/// A protoplanetary disk around a Phase 6 host star.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProtoplanetaryDisk {
    /// Host star mass, solar masses.
    pub star_mass_msun: f64,
    /// Host star metallicity (same `Z` as the disk — inherited).
    pub star_metallicity_z: f64,
    /// Host star age, seconds (drives the Phase 6 luminosity).
    pub star_age_s: f64,
    /// Disk parameters.
    pub config: DiskConfig,
    /// Phase 6 host luminosity at `star_age_s`, solar units (cached).
    luminosity_lsun: f64,
}

impl ProtoplanetaryDisk {
    /// Builds a disk inheriting mass scaling and metallicity from the host.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for invalid mass/age or config (see
    /// [`DiskConfig::validate`]); refuses stars beyond their MS lifetime.
    pub fn from_star(
        star_mass_msun: f64,
        star_metallicity_z: f64,
        star_age_s: f64,
        config: DiskConfig,
    ) -> Result<Self, CoreError> {
        if !(star_mass_msun.is_finite() && star_mass_msun > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "star_mass_msun",
                constraint: "finite and > 0",
                value: star_mass_msun,
            });
        }
        config.validate()?;
        let luminosity_lsun = ms_luminosity_lsun(star_mass_msun, star_metallicity_z, star_age_s)?;
        Ok(Self {
            star_mass_msun,
            star_metallicity_z,
            star_age_s,
            config,
            luminosity_lsun,
        })
    }

    /// Host luminosity at the current age, solar units (Phase 6 track law).
    #[must_use]
    pub fn luminosity_lsun(&self) -> f64 {
        self.luminosity_lsun
    }

    /// Hayashi passive-irradiation temperature at `a_au`:
    /// `T = 280 K · (L/L⊙)^(1/4) · (a/AU)^(−1/2)`.
    #[must_use]
    pub fn temperature_k(&self, a_au: f64) -> f64 {
        SOLAR_T_1AU_K * self.luminosity_lsun().powf(0.25) * a_au.sqrt().recip()
    }

    /// Snow-line radius (AU): where `T = T_ICE_K`; migrates as the star
    /// brightens (`a_snow = (280(L/L⊙)^{1/4}/170)²` AU).
    #[must_use]
    pub fn snow_line_au(&self) -> f64 {
        let t_1au = SOLAR_T_1AU_K * self.luminosity_lsun().powf(0.25);
        (t_1au / T_ICE_K).powi(2)
    }

    /// Ice enhancement factor at `a_au`.
    #[must_use]
    pub fn f_ice(&self, a_au: f64) -> f64 {
        if a_au < self.snow_line_au() {
            1.0
        } else {
            F_ICE
        }
    }

    /// Gas surface density at `a_au` in g cm⁻².
    #[must_use]
    pub fn sigma_gas_cgs(&self, a_au: f64) -> f64 {
        MMSN_SIGMA_GAS_1AU_CGS
            * self.config.disk_mass_frac
            * a_au.powf(-self.config.density_index_p)
    }

    /// Solid surface density at `a_au` in g cm⁻²:
    /// `Σ_solid = 7 · (Z/Z⊙) · f_d · f_ice(a) · (a/AU)^(−p)` — **linear in
    /// metallicity** (acceptance: disk metallicity controls solid budget).
    #[must_use]
    pub fn sigma_solid_cgs(&self, a_au: f64) -> f64 {
        MMSN_SIGMA_SOLID_1AU_CGS
            * (self.config.metallicity_z / SOLAR_METALLICITY_Z)
            * self.config.disk_mass_frac
            * self.f_ice(a_au)
            * a_au.powf(-self.config.density_index_p)
    }

    /// Gas mass between `a_in_au` and `a_out_au` in solar masses (analytic
    /// power-law integral; the integrand `2πa Σ ∝ a^(1−p)` is integrated in
    /// closed form per snow-line-free segment).
    #[must_use]
    pub fn gas_mass_msun(&self, a_in_au: f64, a_out_au: f64) -> f64 {
        // 1 g cm⁻² = 10 kg m⁻².
        let sigma1 = MMSN_SIGMA_GAS_1AU_CGS * self.config.disk_mass_frac * 10.0; // kg/m² at 1 AU
        self.integrate_solid_like(sigma1, 1.0, a_in_au, a_out_au) / msun_kg()
    }

    /// Solid mass between `a_in_au` and `a_out_au` in Earth masses. The ice
    /// factor jumps at the snow line, so the integral is split there.
    #[must_use]
    pub fn solid_mass_mearth(&self, a_in_au: f64, a_out_au: f64) -> f64 {
        let sigma1 = MMSN_SIGMA_SOLID_1AU_CGS
            * (self.config.metallicity_z / SOLAR_METALLICITY_Z)
            * self.config.disk_mass_frac
            * 10.0; // kg/m² at 1 AU, inside snow line (1 g cm⁻² = 10 kg m⁻²)
        let a_snow = self.snow_line_au();
        let (lo, hi) = if a_in_au <= a_out_au {
            (a_in_au, a_out_au)
        } else {
            (a_out_au, a_in_au)
        };
        let mut total = self.integrate_solid_like(sigma1, 1.0, lo, hi.min(a_snow).max(lo));
        if hi > a_snow {
            total += self.integrate_solid_like(sigma1, F_ICE, a_snow.max(lo), hi);
        }
        total / mearth_kg()
    }

    /// `∫ 2πa · (sigma1 · ice · a^(−p)) da` in kg over `[lo, hi]` (AU).
    fn integrate_solid_like(&self, sigma1_si: f64, ice: f64, lo: f64, hi: f64) -> f64 {
        let lo = lo.max(0.0);
        if hi <= lo {
            return 0.0;
        }
        let p = self.config.density_index_p;
        let k = 2.0 * std::f64::consts::PI * sigma1_si * ice * ASTRONOMICAL_UNIT_M.powi(2);
        let hi_m = hi * ASTRONOMICAL_UNIT_M;
        let lo_m = lo * ASTRONOMICAL_UNIT_M;
        // ∫ a^(1−p) da = a^(2−p)/(2−p) (p ≠ 2).
        let primitive = |a: f64| a.powf(2.0 - p) / (2.0 - p);
        k * (primitive(hi_m) - primitive(lo_m)) / ASTRONOMICAL_UNIT_M.powf(2.0 - p)
    }
}

/// Nominal Earth mass in kg (`GM_⊕/G`).
#[must_use]
pub fn mearth_kg() -> f64 {
    cosmogenesis_core::constants::NOMINAL_EARTH_GM_SI
        / cosmogenesis_core::constants::GRAVITATIONAL_CONSTANT_SI
}

#[must_use]
fn msun_kg() -> f64 {
    cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG
}
