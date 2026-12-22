//! Tabulated metal yield return (simplified fidelity).
//!
//! Three channels: **AGB** (`1–8 M⊙`), **core-collapse** (`8–100 M⊙`, both NS
//! and BH progenitors), and **Type Ia** (single event from a Chandrasekhar-mass
//! white dwarf). Tables give *net newly produced* masses per element between
//! anchor masses with log-mass linear interpolation:
//!
//! - AGB: Karakas (2010) / Dawes Review 2 trends at Z = 0.02;
//! - core-collapse: Kobayashi et al. (2006) + CK+11 normal-SN grid at Z = 0.02
//!   (O, C, N, Fe anchored on tabulated values; Mg/Si interpolated);
//! - Type Ia: Iwamoto et al. (1999) W7 after radioactive decays (Ni folded
//!   into Fe, S/Ca into Si — 8-element bookkeeping).
//!
//! The remainder of single-star ejecta carries the star's birth composition
//! (H/He split `X:Y = 0.70:0.28` of `1 − Z` plus birth metals), so
//! `Σ_i ejecta_i = M_ejecta` exactly (mass-conservation gate).
//!
//! Still simplified fidelity (element set, interpolation, no binaries) —
//! see `docs/LIMITATIONS.md`.

use crate::tracks::{ejected_mass_msun, remnant_mass_msun};

/// Tracked chemical elements (metals plus H/He bookkeeping).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Element {
    /// Hydrogen.
    H,
    /// Helium.
    He,
    /// Carbon.
    C,
    /// Nitrogen.
    N,
    /// Oxygen.
    O,
    /// Magnesium.
    Mg,
    /// Silicon.
    Si,
    /// Iron.
    Fe,
}

/// All tracked elements in canonical order.
pub const ELEMENTS: [Element; 8] = [
    Element::H,
    Element::He,
    Element::C,
    Element::N,
    Element::O,
    Element::Mg,
    Element::Si,
    Element::Fe,
];

/// Yield channel for a single star or event.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum YieldChannel {
    /// AGB / planetary-nebula return (`1 ≤ M_i < 8`).
    Agb,
    /// Core-collapse supernova (`8 ≤ M_i ≤ 100`, NS or BH remnant).
    CoreCollapse,
    /// Type Ia supernova (single-degenerate, Chandrasekhar-mass WD).
    TypeIa,
}

/// Yield channel for a single-star death.
#[must_use]
pub fn channel_for(m_init_msun: f64) -> YieldChannel {
    if m_init_msun < 8.0 {
        YieldChannel::Agb
    } else {
        YieldChannel::CoreCollapse
    }
}

/// Net newly produced mass (solar masses) of `element` at progenitor anchor
/// mass `m_msun` for the single-star channels (interpolated in log m).
fn net_production_msun(channel: YieldChannel, m_msun: f64, element: Element) -> f64 {
    // Anchor tables: (m_msun, [C, N, O, Mg, Si, Fe]) net new masses in M⊙,
    // Z = 0.02 solar-progenitor values.
    // AGB: Karakas (2010) / Dawes Review 2 trends at Z = 0.02 (C production
    // peaks near 3 M⊙ and vanishes below ~2.5 M⊙; N dominated by
    // intermediate-mass hot-bottom-burning models).
    // Core-collapse: Kobayashi et al. (2006) + CK+11 normal-SN grid at
    // Z = 0.02 (O = 0.45 / 3.01 / 6.3 and Fe ≈ 0.07 (mass-cut calibrated) /
    // 0.07 / 0.26 at 13 / 25 / 40 M⊙; C = 0.153, N = 0.056 at 25 M⊙ are
    // tabulated values); Mg/Si interpolated between grid anchors.
    // Type Ia: Iwamoto et al. (1999) W7 after radioactive decays, with
    // untracked bins folded (Ni→Fe, S+Ca→Si; 8-element bookkeeping).
    let table: &[(f64, [f64; 6])] = match channel {
        YieldChannel::Agb => &[
            (1.0, [0.0, 1.0e-4, 0.0, 0.0, 0.0, 0.0]),
            (1.5, [2.0e-4, 2.0e-4, 0.0, 0.0, 0.0, 0.0]),
            (2.5, [1.0e-2, 1.0e-3, 0.0, 0.0, 0.0, 0.0]),
            (3.0, [6.0e-2, 4.0e-3, 0.0, 0.0, 0.0, 0.0]),
            (4.0, [2.0e-2, 2.0e-2, 0.0, 0.0, 0.0, 0.0]),
            (6.0, [3.0e-3, 4.0e-2, 0.0, 0.0, 0.0, 0.0]),
            (8.0, [2.0e-3, 4.0e-2, 2.0e-4, 0.0, 0.0, 0.0]),
        ],
        YieldChannel::CoreCollapse => &[
            (8.0, [2.0e-2, 3.0e-3, 0.15, 2.0e-2, 3.0e-2, 5.0e-2]),
            (13.0, [3.0e-2, 5.0e-3, 0.45, 8.0e-2, 8.0e-2, 7.0e-2]),
            (15.0, [5.0e-2, 8.0e-3, 0.80, 0.12, 0.12, 7.0e-2]),
            (18.0, [0.10, 1.4e-2, 1.55, 0.18, 0.18, 7.0e-2]),
            (25.0, [0.153, 5.6e-2, 3.01, 0.25, 0.30, 7.0e-2]),
            (40.0, [0.20, 0.10, 6.30, 0.50, 0.60, 0.26]),
            (100.0, [0.25, 0.12, 9.00, 0.80, 1.00, 0.35]),
        ],
        YieldChannel::TypeIa => &[(1.4, [0.05, 0.0, 0.14, 1.5e-2, 0.254, 0.941])],
    };
    let idx = match element {
        Element::C => 0,
        Element::N => 1,
        Element::O => 2,
        Element::Mg => 3,
        Element::Si => 4,
        Element::Fe => 5,
        _ => return 0.0,
    };
    let m = m_msun.clamp(table[0].0, table[table.len() - 1].0);
    // Locate bracketing anchors and interpolate linearly in log m.
    for w in table.windows(2) {
        let (m0, y0) = w[0];
        let (m1, y1) = w[1];
        if m >= m0 && m <= m1 {
            let t = if (m1 - m0).abs() < 1e-15 {
                0.0
            } else {
                (m.ln() - m0.ln()) / (m1.ln() - m0.ln())
            };
            return y0[idx] + t * (y1[idx] - y0[idx]);
        }
    }
    table[table.len() - 1].1[idx]
}

/// Per-element returned masses (solar units) for a single-star death at
/// `m_init_msun` with birth metallicity `z_birth` (heavy-element mass
/// fraction; H/He split assumed `(X, Y) = (0.72, 0.265)` scaled out of
/// `1 − Z` for bookkeeping).
///
/// Guarantees `Σ_i ejecta_i = M_ejecta` exactly (up to f64 rounding), with
/// net-new metals from the channel table and the unprocessed remainder
/// carrying the birth composition.
#[must_use]
pub fn ejecta_composition_msun(m_init_msun: f64, z_birth: f64) -> [(Element, f64); 8] {
    single_star_ejecta(channel_for(m_init_msun), m_init_msun, m_init_msun, z_birth)
}

/// Shared ejecta construction for single-star and Ia channels.
fn single_star_ejecta(
    channel: YieldChannel,
    m_interp_msun: f64,
    m_init_msun: f64,
    z_birth: f64,
) -> [(Element, f64); 8] {
    let z = z_birth.clamp(0.0, 1.0);
    let returned = match channel {
        YieldChannel::TypeIa => 1.4, // full Chandrasekhar-mass disruption
        _ => ejected_mass_msun(m_init_msun, z_birth),
    };
    let mut net = [0.0f64; 6];
    for (i, el) in [
        Element::C,
        Element::N,
        Element::O,
        Element::Mg,
        Element::Si,
        Element::Fe,
    ]
    .into_iter()
    .enumerate()
    {
        net[i] = net_production_msun(channel, m_interp_msun, el);
    }
    let net_total: f64 = net.iter().sum();
    // Scale net production if it would exceed the returned mass (extreme
    // extrapolation guard; tables are consistent with the remnant relation
    // over their anchor ranges).
    let scale = if net_total > returned && net_total > 0.0 {
        returned / net_total
    } else {
        1.0
    };
    let net_total = net_total * scale;

    // Unprocessed remainder: single-star ejecta carries the birth
    // composition (H/He + birth metals); Type Ia ejecta is a disrupted CO
    // white dwarf and contains NO hydrogen or helium — the remainder is
    // unprocessed C/O (W7-like).
    let remainder = (returned - net_total).max(0.0);
    if channel == YieldChannel::TypeIa {
        let mut out_ia = [(Element::H, 0.0); 8];
        for (slot, el) in out_ia.iter_mut().zip(ELEMENTS.iter()) {
            slot.0 = *el;
        }
        for (el, v) in [
            (Element::C, 0.6 * remainder + net[0] * scale),
            (Element::N, net[1] * scale),
            (Element::O, 0.4 * remainder + net[2] * scale),
            (Element::Mg, net[3] * scale),
            (Element::Si, net[4] * scale),
            (Element::Fe, net[5] * scale),
        ] {
            for slot in out_ia.iter_mut() {
                if slot.0 == el {
                    slot.1 = v;
                }
            }
        }
        return out_ia;
    }
    // H/He bookkeeping split of the unprocessed remainder (X + Y = 1 - Z
    // exactly; solar-ish ratio X:Y = 0.70:0.28).
    let x_h = (1.0 - z) * (0.70 / 0.98);
    let y_he = (1.0 - z) * (0.28 / 0.98);
    let z_metals = z;

    let mut out = [(Element::H, 0.0); 8];
    for (slot, el) in out.iter_mut().zip(ELEMENTS.iter()) {
        slot.0 = *el;
    }
    let mut set = |el: Element, v: f64| {
        for slot in out.iter_mut() {
            if slot.0 == el {
                slot.1 = v;
                return;
            }
        }
    };
    set(Element::H, remainder * x_h);
    set(Element::He, remainder * y_he);
    // Initial metals in the remainder: spread over C..Fe by a solar-scaled
    // bookkeeping split (C 0.25, N 0.05, O 0.5, Mg 0.07, Si 0.1, Fe 0.13 of Z).
    let init_split: [(Element, f64); 6] = [
        (Element::C, 0.25),
        (Element::N, 0.05),
        (Element::O, 0.5),
        (Element::Mg, 0.07),
        (Element::Si, 0.1),
        (Element::Fe, 0.13),
    ];
    let split_total: f64 = init_split.iter().map(|(_, f)| f).sum();
    for (el, frac) in init_split {
        let frac = frac / split_total;
        let net_add = net[match el {
            Element::C => 0,
            Element::N => 1,
            Element::O => 2,
            Element::Mg => 3,
            Element::Si => 4,
            _ => 5,
        }] * scale;
        set(el, remainder * z_metals * frac + net_add);
    }
    out
}

/// Type Ia event ejecta (solar masses per element): full 1.4 M⊙ WD
/// disruption with Iwamoto et al. (1999) W7 iron-peak production
/// (`56Fe ≈ 0.75 M⊙` after decay, Ni folded into Fe).
#[must_use]
pub fn type_ia_ejecta_msun() -> [(Element, f64); 8] {
    single_star_ejecta(YieldChannel::TypeIa, 1.4, 1.4, 0.0)
}

/// Total returned mass of a Type Ia event (solar masses).
#[must_use]
pub fn type_ia_returned_msun() -> f64 {
    1.4
}

/// Total returned mass for a single-star death (solar masses).
#[must_use]
pub fn returned_mass_msun(m_init_msun: f64, z: f64) -> f64 {
    ejected_mass_msun(m_init_msun, z)
}

/// Remnant mass re-export for accounting convenience.
#[must_use]
pub fn remnant_msun(m_init_msun: f64, z: f64) -> f64 {
    remnant_mass_msun(m_init_msun, z)
}

// ---------------------------------------------------------------------------
// Type Ia delay-time distribution (Maoz & Graur 2017)
// ---------------------------------------------------------------------------

/// DTD power-law slope `s` in `DTD(t) ∝ (t/Gyr)^s` (Maoz & Graur 2017:
/// `s = −1.1 ± 0.1` for field galaxies).
pub const TYPE_IA_DTD_SLOPE: f64 = -1.1;

/// Minimum delay time in seconds (no SNe Ia before ~40 Myr — WDs must form).
pub const TYPE_IA_DTD_MIN_DELAY_S: f64 = 40.0e6 * 31_557_600.0;

/// Maximum delay in seconds (Hubble-time integration limit, 13.7 Gyr).
pub const TYPE_IA_DTD_MAX_DELAY_S: f64 = 13.7e9 * 31_557_600.0;

/// Hubble-time-integrated production efficiency: SNe Ia per formed solar
/// mass under a Kroupa (2001) IMF — `(1.3 ± 0.1) × 10⁻³ M⊙⁻¹`
/// (Maoz & Graur 2017; their masses assume the Kroupa IMF, matching
/// [`crate::imf::Imf::kroupa_2001`]).
pub const TYPE_IA_EFFICIENCY_PER_MSUN: f64 = 1.3e-3;

const GYR_S: f64 = 1.0e9 * 31_557_600.0;

/// Normalization `A` (SNe per formed M⊙ per Gyr) fixed so that the integral
/// of the DTD over `[40 Myr, 13.7 Gyr]` equals
/// [`TYPE_IA_EFFICIENCY_PER_MSUN`] exactly (closed form).
#[must_use]
pub fn type_ia_dtd_normalization_per_gyr() -> f64 {
    let s = TYPE_IA_DTD_SLOPE;
    let t_lo = TYPE_IA_DTD_MIN_DELAY_S / GYR_S;
    let t_hi = TYPE_IA_DTD_MAX_DELAY_S / GYR_S;
    // ∫ t^s dt = [t^(s+1)/(s+1)]
    let integral = (libm::pow(t_hi, s + 1.0) - libm::pow(t_lo, s + 1.0)) / (s + 1.0);
    TYPE_IA_EFFICIENCY_PER_MSUN / integral
}

/// SN Ia rate at delay `delay_s` in SNe per formed solar mass per second
/// (zero outside `[40 Myr, 13.7 Gyr]`).
#[must_use]
pub fn type_ia_dtd_rate_per_s(delay_s: f64) -> f64 {
    if !(TYPE_IA_DTD_MIN_DELAY_S..=TYPE_IA_DTD_MAX_DELAY_S).contains(&delay_s) {
        return 0.0;
    }
    let t_gyr = delay_s / GYR_S;
    type_ia_dtd_normalization_per_gyr() * libm::pow(t_gyr, TYPE_IA_DTD_SLOPE) / GYR_S
}

/// Expected number of SNe Ia from `m_formed_msun` stars formed in a burst at
/// `birth_time_s`, evaluated at `now_s` (deterministic expectation value —
/// no stochastic event sampling).
#[must_use]
pub fn expected_ia_count(m_formed_msun: f64, birth_time_s: f64, now_s: f64) -> f64 {
    // SNe with delay d ≤ elapsed time have already fired: integrate the DTD
    // over d ∈ [40 Myr, min(elapsed, 13.7 Gyr)].
    let elapsed_s = (now_s - birth_time_s).max(0.0);
    let t_lo = TYPE_IA_DTD_MIN_DELAY_S;
    let t_hi = elapsed_s.min(TYPE_IA_DTD_MAX_DELAY_S);
    if t_lo >= t_hi {
        return 0.0;
    }
    let s = TYPE_IA_DTD_SLOPE;
    let a = type_ia_dtd_normalization_per_gyr();
    let integral =
        a * (libm::pow(t_hi / GYR_S, s + 1.0) - libm::pow(t_lo / GYR_S, s + 1.0)) / (s + 1.0);
    m_formed_msun.max(0.0) * integral
}

/// Cluster-environment integrated efficiency (Maoz & Graur 2017:
/// `N_Ia/M⋆ ≈ 5.4 × 10⁻³ M⊙⁻¹` — several times the field value; exposed for
/// Phase 7 satellite/cluster enrichment work, not used by default).
pub const TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER: f64 = 5.4e-3;

/// Delay quantile of the DTD: `x ∈ [0, 1]` → delay in seconds
/// (analytic inverse CDF of `t^s` on `[40 Myr, 13.7 Gyr]`).
#[must_use]
pub fn type_ia_delay_quantile_s(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    let s = TYPE_IA_DTD_SLOPE;
    let t_lo = TYPE_IA_DTD_MIN_DELAY_S / GYR_S;
    let t_hi = TYPE_IA_DTD_MAX_DELAY_S / GYR_S;
    let inner =
        libm::pow(t_lo, s + 1.0) + x * (libm::pow(t_hi, s + 1.0) - libm::pow(t_lo, s + 1.0));
    libm::pow(inner, 1.0 / (s + 1.0)) * GYR_S
}

/// Deterministic SN Ia event delays (seconds) for a coeval population of
/// `m_formed_msun` formed stars: the expected count `M·η` rounded to the
/// nearest integer, with events placed at the DTD's equal-probability
/// quantiles (inverse-CDF). Field efficiency
/// [`TYPE_IA_EFFICIENCY_PER_MSUN`] by default.
#[must_use]
pub fn ia_event_delays_s(m_formed_msun: f64) -> Vec<f64> {
    ia_event_delays_with_efficiency_s(m_formed_msun, TYPE_IA_EFFICIENCY_PER_MSUN)
}

/// [`ia_event_delays_s`] with an explicit integrated efficiency
/// (e.g. [`TYPE_IA_EFFICIENCY_PER_MSUN_CLUSTER`]).
#[must_use]
pub fn ia_event_delays_with_efficiency_s(m_formed_msun: f64, efficiency_per_msun: f64) -> Vec<f64> {
    let n = (m_formed_msun.max(0.0) * efficiency_per_msun.max(0.0)).round() as usize;
    (1..=n)
        .map(|j| type_ia_delay_quantile_s((j as f64 - 0.5) / n as f64))
        .collect()
}
