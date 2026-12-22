//! Kokubo & Ida (2000) isolation-mass core accretion with the Hayashi et al.
//! (1985) gas-giant condition, in a deterministic annulus sweep.

use cosmogenesis_core::CoreError;
use cosmogenesis_core::constants::JULIAN_YEAR_S;

use crate::disk::{ProtoplanetaryDisk, mearth_kg};
use crate::planet::{Planet, PlanetKind};

/// Isolation mass in Earth masses (Kokubo & Ida 2000, their eq. 13):
/// `M_iso = 0.16 (β̃/10)^(3/2) (Σ_solid/10 g cm⁻²)^(3/2) (a/AU)³ (M_*/M⊙)^(−1/2)`.
#[must_use]
pub fn isolation_mass_mearth(
    sigma_solid_cgs: f64,
    a_au: f64,
    star_mass_msun: f64,
    beta_tilde: f64,
) -> f64 {
    0.16 * (beta_tilde / 10.0).powf(1.5)
        * (sigma_solid_cgs / 10.0).powf(1.5)
        * a_au.powi(3)
        * star_mass_msun.sqrt().recip()
}

/// The Hayashi et al. (1985) gas-giant condition, evaluated as data:
/// `M_iso ≥ M_crit` **and** `t_acc(M_crit) < t_disk` (the second term is the
/// configured envelope-accretion timescale at the critical-core threshold).
#[must_use]
pub fn critical_core_mass_check(
    isolation_mearth: f64,
    critical_core_mearth: f64,
    envelope_timescale_yr: f64,
    disk_lifetime_yr: f64,
) -> bool {
    isolation_mearth >= critical_core_mearth && envelope_timescale_yr < disk_lifetime_yr
}

/// Formation configuration (documented simplifications).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FormationConfig {
    /// Oligarchic spacing `β̃` in mutual Hill radii (Kokubo & Ida 1998: ≈ 10).
    pub beta_tilde: f64,
    /// Critical core mass in Earth masses (Mizuno 1980 / Ikoma et al. 2000:
    /// 4–30 `M⊕`; default 10).
    pub critical_core_mearth: f64,
    /// Disk gas-dispersal timescale, years (typical 1–10 Myr).
    pub disk_lifetime_yr: f64,
    /// Envelope-accretion timescale at `M_crit`, years (KH-inspired
    /// parameterization — LIMITATIONS §13).
    pub envelope_accretion_timescale_yr: f64,
    /// Envelope mass cap, Earth masses (core-accretion outcomes stay well
    /// below ~6 `M_J` in the reviewed scenarios; default `4 M_J ≈ 1271 M⊕`).
    pub max_gas_mearth: f64,
    /// Inner disk edge, AU.
    pub a_in_au: f64,
    /// Outer disk edge, AU.
    pub a_out_au: f64,
    /// Minimum isolation mass to register a planet, Earth masses.
    pub min_solid_mearth: f64,
}

impl Default for FormationConfig {
    fn default() -> Self {
        Self {
            beta_tilde: 10.0,
            critical_core_mearth: 10.0,
            disk_lifetime_yr: 3.0e6,
            envelope_accretion_timescale_yr: 1.0e5,
            max_gas_mearth: 1271.0,
            a_in_au: 0.05,
            a_out_au: 60.0,
            min_solid_mearth: 0.01,
        }
    }
}

impl FormationConfig {
    /// Validates the configuration.
    ///
    /// # Errors
    ///
    /// [`CoreError::OutOfRange`] for non-positive/non-finite values or
    /// `a_out ≤ a_in`.
    pub fn validate(&self) -> Result<(), CoreError> {
        for (name, v) in [
            ("beta_tilde", self.beta_tilde),
            ("critical_core_mearth", self.critical_core_mearth),
            ("disk_lifetime_yr", self.disk_lifetime_yr),
            (
                "envelope_accretion_timescale_yr",
                self.envelope_accretion_timescale_yr,
            ),
            ("max_gas_mearth", self.max_gas_mearth),
            ("a_in_au", self.a_in_au),
            ("min_solid_mearth", self.min_solid_mearth),
        ] {
            if !(v.is_finite() && v > 0.0) {
                return Err(CoreError::OutOfRange {
                    quantity: name,
                    constraint: "finite and > 0",
                    value: v,
                });
            }
        }
        if !(self.a_out_au.is_finite() && self.a_out_au > self.a_in_au) {
            return Err(CoreError::OutOfRange {
                quantity: "a_out_au",
                constraint: "finite and > a_in_au",
                value: self.a_out_au,
            });
        }
        Ok(())
    }
}

/// The condition that fired for a formed planet (feeds
/// `EventKind::PlanetFormed` — CORE_REQUIREMENTS §6).
#[derive(Debug, Clone, PartialEq)]
pub struct FormationTrigger {
    /// Planet identifier.
    pub planet_id: u64,
    /// Pathway label (matches `EventKind::PlanetFormed.pathway`).
    pub pathway: &'static str,
    /// Isolation mass at formation, Earth masses.
    pub isolation_mearth: f64,
    /// `true` when the Hayashi gas-giant condition was satisfied.
    pub gas_giant_condition: bool,
}

/// Deterministic formation outcome.
#[derive(Debug, Clone, PartialEq)]
pub struct FormationOutcome {
    /// Formed planets, ordered by increasing semimajor axis.
    pub planets: Vec<Planet>,
    /// Condition triggers (one per formed planet).
    pub triggers: Vec<FormationTrigger>,
    /// Solid mass available in `[a_in, a_out]`, Earth masses (ledger source).
    pub solid_budget_mearth: f64,
    /// Solid mass locked in planets, Earth masses (ledger sink).
    pub solid_used_mearth: f64,
}

/// Sweeps oligarchic annuli outward from `a_in`: each annulus hosts one
/// embryo grown to the local isolation mass; planets form when
/// `M_iso ≥ min_solid_mearth`; beyond the snow line, `M_iso ≥ M_crit` with
/// time to accrete (`t_acc < t_disk`) produces a gas giant capped by the
/// feeding-zone gas and `max_gas_mearth`. Fully deterministic.
///
/// # Errors
///
/// [`CoreError::OutOfRange`] for invalid configurations.
pub fn form_planetary_system(
    disk: &ProtoplanetaryDisk,
    config: &FormationConfig,
) -> Result<FormationOutcome, CoreError> {
    config.validate()?;
    let mstar = disk.star_mass_msun;
    let mut planets = Vec::new();
    let mut triggers = Vec::new();
    let mut solid_used = 0.0_f64;
    let mut a = config.a_in_au;
    // Midpoint tiling: each embryo owns [prev_boundary, next_boundary] with
    // boundaries at orbit midpoints — the zones partition [a_in, a_out]
    // exactly, so the solid ledger closes by construction.
    let mut prev_boundary = config.a_in_au;
    let mut guard = 0_u64;
    while a <= config.a_out_au {
        guard += 1;
        if guard > 10_000 {
            return Err(CoreError::OutOfRange {
                quantity: "annulus sweep iterations",
                constraint: "<= 10000 (a_in, a_out, beta_tilde)",
                value: guard as f64,
            });
        }
        let sigma = disk.sigma_solid_cgs(a);
        let m_iso = isolation_mass_mearth(sigma, a, mstar, config.beta_tilde);
        let r_h = a * ((m_iso.max(config.min_solid_mearth) / (3.0 * 3.32946e5 * mstar)).cbrt());
        let delta = config.beta_tilde * r_h;
        let next_boundary = (a + 0.5 * delta).min(config.a_out_au);
        // The embryo cannot take more solids than its own tiled zone holds.
        let zone_solid = disk.solid_mass_mearth(prev_boundary, next_boundary);
        if m_iso >= config.min_solid_mearth {
            let beyond_snow = a >= disk.snow_line_au();
            let gas_ok = critical_core_mass_check(
                m_iso,
                config.critical_core_mearth,
                config.envelope_accretion_timescale_yr,
                config.disk_lifetime_yr,
            );
            let solid = m_iso.min(zone_solid);
            let (kind, gas_mearth) = if beyond_snow && gas_ok {
                let feed = disk.gas_mass_msun(
                    (a - config.beta_tilde * r_h).max(0.0),
                    a + config.beta_tilde * r_h,
                ) * (1.0 / mearth_kg())
                    * cosmogenesis_core::constants::NOMINAL_SOLAR_MASS_KG;
                (
                    PlanetKind::GasGiant,
                    feed.min(config.max_gas_mearth).max(0.0),
                )
            } else if beyond_snow {
                (PlanetKind::Icy, 0.0)
            } else {
                (PlanetKind::Rocky, 0.0)
            };
            let id = planets.len() as u64;
            planets.push(Planet {
                id,
                a_au: a,
                mass_mearth: solid + gas_mearth,
                solid_mearth: solid,
                gas_mearth,
                isolation_mearth: m_iso,
                kind,
            });
            triggers.push(FormationTrigger {
                planet_id: id,
                pathway: kind.pathway_label(),
                isolation_mearth: m_iso,
                gas_giant_condition: beyond_snow && gas_ok,
            });
            solid_used += solid;
        }
        prev_boundary = next_boundary;
        // Oligarchic spacing: Δa = β̃ · R_H(a, M) with M = max(M_iso, floor).
        let step = delta;
        if !(step.is_finite() && step > 0.0) {
            return Err(CoreError::OutOfRange {
                quantity: "annulus step",
                constraint: "finite and > 0",
                value: step,
            });
        }
        a += step;
    }
    let solid_budget_mearth = disk.solid_mass_mearth(config.a_in_au, config.a_out_au);
    Ok(FormationOutcome {
        planets,
        triggers,
        solid_budget_mearth,
        solid_used_mearth: solid_used,
    })
}

/// Disk lifetime in seconds (helper for consumers).
#[must_use]
pub fn disk_lifetime_s(config: &FormationConfig) -> f64 {
    config.disk_lifetime_yr * JULIAN_YEAR_S
}

/// Envelope timescale in seconds (helper for consumers).
#[must_use]
pub fn envelope_timescale_s(config: &FormationConfig) -> f64 {
    config.envelope_accretion_timescale_yr * JULIAN_YEAR_S
}
