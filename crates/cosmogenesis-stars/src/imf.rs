//! Initial mass functions with analytic CDF/quantile inversion and
//! deterministic sampling.
//!
//! Kroupa (2001) eq. 2: `ξ(m) ∝ m^(−α)` with `α = 0.3` on
//! `[0.01, 0.08)`, `α = 1.3` on `[0.08, 0.5)`, `α = 2.3` on `[0.5, m_max]`
//! (breaks `m₁ = 0.08`, `m₂ = 0.5`), continuity constants derived per
//! Pflamm-Altenburg & Kroupa (2006). Salpeter (1955): `α = 2.35` on
//! `[m_min, m_max]`. Overall normalization cancels in the PDF; segment
//! constants are fixed by continuity with `k₂ = 1`.

use rand_chacha::rand_core::Rng;

/// Supported IMF shapes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImfKind {
    /// Kroupa (2001) three-part power law (α = 0.3 / 1.3 / 2.3).
    Kroupa2001,
    /// Salpeter (1955) single power law (α = 2.35).
    Salpeter1955,
}

/// Broken-power-law IMF over `[m_min_msun, m_max_msun]` (solar units).
#[derive(Clone, Copy, Debug)]
pub struct Imf {
    kind: ImfKind,
    m_min_msun: f64,
    m_max_msun: f64,
}

/// Kroupa segment boundaries in solar masses.
pub const KROUPA_BREAK_M1_MSUN: f64 = 0.08;
/// Kroupa second segment boundary in solar masses.
pub const KROUPA_BREAK_M2_MSUN: f64 = 0.5;

impl Imf {
    /// Kroupa (2001) IMF over `[0.08, 100]` solar masses (default science range).
    #[must_use]
    pub fn kroupa_2001() -> Self {
        Self {
            kind: ImfKind::Kroupa2001,
            m_min_msun: 0.08,
            m_max_msun: 100.0,
        }
    }

    /// Salpeter (1955) IMF over `[0.1, 100]` solar masses.
    #[must_use]
    pub fn salpeter_1955() -> Self {
        Self {
            kind: ImfKind::Salpeter1955,
            m_min_msun: 0.1,
            m_max_msun: 100.0,
        }
    }

    /// IMF with explicit mass bounds (must satisfy `0 < min < max`).
    ///
    /// # Errors
    ///
    /// `CoreError` when the bounds are not `0 < min < max`.
    pub fn with_bounds(
        kind: ImfKind,
        m_min_msun: f64,
        m_max_msun: f64,
    ) -> Result<Self, cosmogenesis_core::CoreError> {
        if !(m_min_msun > 0.0 && m_min_msun < m_max_msun) {
            return Err(cosmogenesis_core::CoreError::OutOfRange {
                quantity: "IMF mass bounds",
                constraint: "0 < m_min < m_max",
                value: m_min_msun,
            });
        }
        Ok(Self {
            kind,
            m_min_msun,
            m_max_msun,
        })
    }

    /// Lower mass bound in solar masses.
    #[must_use]
    pub fn m_min_msun(&self) -> f64 {
        self.m_min_msun
    }

    /// Upper mass bound in solar masses.
    #[must_use]
    pub fn m_max_msun(&self) -> f64 {
        self.m_max_msun
    }

    /// Slopes and unnormalized segment constants `k_i` for `ξ(m) = k_i m^(−α_i)`.
    /// Kroupa: continuity at the breaks with `k₂ = 1`
    /// (`k₁ = m₂^(α₁−α₂) = 2`, `k₀ = k₁ m₁^(α₀−α₁) = 25` for the canonical
    /// slopes). Salpeter: single segment `(2.35, 1.0)`.
    fn segments(&self) -> Vec<(f64, f64, f64, f64)> {
        // (lo, hi, alpha, k)
        match self.kind {
            ImfKind::Kroupa2001 => {
                let k2 = 1.0;
                let k1 = k2 * libm::pow(KROUPA_BREAK_M2_MSUN, 1.3 - 2.3);
                let k0 = k1 * libm::pow(KROUPA_BREAK_M1_MSUN, 0.3 - 1.3);
                vec![
                    (
                        self.m_min_msun.min(KROUPA_BREAK_M1_MSUN),
                        KROUPA_BREAK_M1_MSUN,
                        0.3,
                        k0,
                    ),
                    (
                        self.m_min_msun.max(KROUPA_BREAK_M1_MSUN),
                        self.m_max_msun
                            .clamp(KROUPA_BREAK_M1_MSUN, KROUPA_BREAK_M2_MSUN),
                        1.3,
                        k1,
                    ),
                    (
                        self.m_min_msun.max(KROUPA_BREAK_M2_MSUN),
                        self.m_max_msun,
                        2.3,
                        k2,
                    ),
                ]
                .into_iter()
                .filter(|(lo, hi, _, _)| hi > lo)
                .collect()
            }
            ImfKind::Salpeter1955 => vec![(self.m_min_msun, self.m_max_msun, 2.35, 1.0)],
        }
    }

    /// Unnormalized `ξ(m) = dN/dm`.
    #[must_use]
    pub fn xi(&self, m_msun: f64) -> f64 {
        if m_msun < self.m_min_msun || m_msun > self.m_max_msun {
            return 0.0;
        }
        for (lo, hi, alpha, k) in self.segments() {
            if m_msun >= lo && m_msun <= hi {
                return k * libm::pow(m_msun, -alpha);
            }
        }
        0.0
    }

    /// Normalization `∫ ξ dm` over `[m_min, m_max]` (closed form).
    #[must_use]
    pub fn norm(&self) -> f64 {
        self.segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                if (alpha - 1.0).abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    let p = 1.0 - alpha;
                    k * (libm::pow(hi, p) - libm::pow(lo, p)) / p
                }
            })
            .sum()
    }

    /// Probability density `p(m) = ξ(m) / ∫ξ dm` over `[m_min, m_max]`.
    #[must_use]
    pub fn pdf(&self, m_msun: f64) -> f64 {
        self.xi(m_msun) / self.norm()
    }

    /// Cumulative distribution `P(m) = ∫_{m_min}^{m} p dm` (closed form).
    #[must_use]
    pub fn cdf(&self, m_msun: f64) -> f64 {
        let m = m_msun.clamp(self.m_min_msun, self.m_max_msun);
        let raw: f64 = self
            .segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                let hi = hi.min(m);
                if hi <= lo {
                    return 0.0;
                }
                if (alpha - 1.0).abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    let p = 1.0 - alpha;
                    k * (libm::pow(hi, p) - libm::pow(lo, p)) / p
                }
            })
            .sum();
        raw / self.norm()
    }

    /// Analytic inverse CDF (`quantile`): `m(P⁻¹(x))` for `x ∈ [0, 1]`.
    #[must_use]
    pub fn quantile(&self, x: f64) -> f64 {
        let x = x.clamp(0.0, 1.0);
        let target = x * self.norm();
        let mut acc = 0.0;
        let segs = self.segments();
        for &(lo, hi, alpha, k) in &segs {
            let seg_mass = if (alpha - 1.0).abs() < 1e-12 {
                k * libm::log(hi / lo)
            } else {
                let p = 1.0 - alpha;
                k * (libm::pow(hi, p) - libm::pow(lo, p)) / p
            };
            if acc + seg_mass >= target || segs.len() == 1 {
                if (alpha - 1.0).abs() < 1e-12 {
                    return lo * libm::exp((target - acc) / k);
                }
                let p = 1.0 - alpha;
                let inner = (target - acc) * p / k + libm::pow(lo, p);
                return libm::pow(inner.max(0.0), 1.0 / p);
            }
            acc += seg_mass;
        }
        self.m_max_msun
    }

    /// Conditional mean mass `E[m | m ≤ m_cut]` (solar units) — used by
    /// [`Imf::sample_optimal_msun`].
    #[must_use]
    pub fn mean_below_msun(&self, m_cut_msun: f64) -> f64 {
        let m = m_cut_msun.clamp(self.m_min_msun, self.m_max_msun);
        let raw: f64 = self
            .segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                let hi = hi.min(m);
                if hi <= lo {
                    return 0.0;
                }
                let q = 2.0 - alpha;
                if q.abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    k * (libm::pow(hi, q) - libm::pow(lo, q)) / q
                }
            })
            .sum();
        raw / (self.norm() * self.cdf(m).max(1.0e-300))
    }

    /// Unnormalized `∫_a^b ξ(m) dm` over arbitrary bounds (clipped to the
    /// IMF support).
    fn int_xi(&self, a: f64, b: f64) -> f64 {
        let a = a.max(self.m_min_msun);
        let b = b.min(self.m_max_msun);
        if b <= a {
            return 0.0;
        }
        self.segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                let lo = lo.max(a);
                let hi = hi.min(b);
                if hi <= lo {
                    return 0.0;
                }
                if (alpha - 1.0).abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    let p = 1.0 - alpha;
                    k * (libm::pow(hi, p) - libm::pow(lo, p)) / p
                }
            })
            .sum()
    }

    /// Unnormalized `∫_a^b m ξ(m) dm` over arbitrary bounds.
    fn int_mxi(&self, a: f64, b: f64) -> f64 {
        let a = a.max(self.m_min_msun);
        let b = b.min(self.m_max_msun);
        if b <= a {
            return 0.0;
        }
        self.segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                let lo = lo.max(a);
                let hi = hi.min(b);
                if hi <= lo {
                    return 0.0;
                }
                let q = 2.0 - alpha;
                if q.abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    k * (libm::pow(hi, q) - libm::pow(lo, q)) / q
                }
            })
            .sum()
    }

    /// Inverse CDF of the distribution truncated to `[m_min, m_cut]`.
    fn quantile_below(&self, x: f64, m_cut: f64) -> f64 {
        let x = x.clamp(0.0, 1.0);
        let target = x * self.int_xi(self.m_min_msun, m_cut);
        let mut acc = 0.0;
        for &(lo, hi, alpha, k) in &self.segments() {
            let hi = hi.min(m_cut);
            if hi <= lo {
                continue;
            }
            let seg_mass = if (alpha - 1.0).abs() < 1e-12 {
                k * libm::log(hi / lo)
            } else {
                let p = 1.0 - alpha;
                k * (libm::pow(hi, p) - libm::pow(lo, p)) / p
            };
            if acc + seg_mass >= target {
                if (alpha - 1.0).abs() < 1e-12 {
                    return lo * libm::exp((target - acc) / k);
                }
                let p = 1.0 - alpha;
                let inner = (target - acc) * p / k + libm::pow(lo, p);
                return libm::pow(inner.max(0.0), 1.0 / p);
            }
            acc += seg_mass;
        }
        m_cut
    }

    /// Optimal sampling (Schulz, Pflamm-Altenburg & Kroupa 2015 style): a
    /// **deterministic** stellar mass list of total `total_mass_msun` with no
    /// Poisson noise — the full Schulz, Pflamm-Altenburg & Kroupa (2015)
    /// constraint solve of Kroupa et al. (2013) eqs. 3–4: the top mass
    /// `m_max` and normalization `A` satisfy simultaneously
    /// `A ∫_{m_min}^{m_max} m ξ dm = M_ecl` and
    /// `A ∫_{m_max}^{m_max*} ξ dm = 1` (exactly one star in the top slot;
    /// `m_max*` = the IMF upper bound). Solved by bisection on `m_max`
    /// (the constraint function is strictly monotone). Stars are then
    /// placed at equal-quantile midpoints of the truncated distribution
    /// `m ≤ m_max`, with a final uniform renormalization closing the mass
    /// budget to f64 rounding.
    ///
    /// Low-mass clusters are *forbidden* from drawing stars above their
    /// `m_max` (the observed tight `m_max–M_ecl` relation). Pure function of
    /// `total_mass_msun`.
    #[must_use]
    pub fn sample_optimal_msun(&self, total_mass_msun: f64) -> Vec<f64> {
        if total_mass_msun.is_nan() || total_mass_msun <= 0.0 {
            return Vec::new();
        }
        let m_max_star = self.m_max_msun;
        // Bisection: f(m_max) = ∫_{m_min}^{m_max} mξ dm − M·∫_{m_max}^{m_max*} ξ dm.
        let f = |mm: f64| -> f64 {
            self.int_mxi(self.m_min_msun, mm) - total_mass_msun * self.int_xi(mm, m_max_star)
        };
        let mut lo = self.m_min_msun;
        let mut hi = m_max_star;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let m_max = 0.5 * (lo + hi);
        let a_norm = 1.0 / self.int_xi(m_max, m_max_star).max(1.0e-300);
        let n = ((a_norm * self.int_xi(self.m_min_msun, m_max)).round() as usize).max(1);
        let n = n.min(4_000_000);
        let mut masses: Vec<f64> = (1..=n)
            .map(|i| self.quantile_below((i as f64 - 0.5) / n as f64, m_max))
            .collect();
        // Exact mass closure: one uniform renormalization (the bisection
        // satisfies the mass constraint to ~1e-12 already).
        let sum: f64 = masses.iter().sum();
        if sum > 0.0 {
            let scale = total_mass_msun / sum;
            for m in &mut masses {
                *m *= scale;
            }
        }
        masses
    }

    /// Deterministic sample of one mass (solar units) from a uniform deviate.
    /// Uses 53-bit conversion of `next_u64`, so results are a pure function of
    /// the RNG stream (same-target bitwise; see ARCHITECTURE floating-point scope).
    #[must_use]
    pub fn sample_mass_msun(&self, rng: &mut impl Rng) -> f64 {
        let u = (rng.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0);
        self.quantile(u)
    }

    /// Mean stellar mass `∫ m p(m) dm` (closed form).
    #[must_use]
    pub fn mean_mass_msun(&self) -> f64 {
        let raw: f64 = self
            .segments()
            .iter()
            .map(|&(lo, hi, alpha, k)| {
                let q = 2.0 - alpha; // ∫ m·m^(−α) dm = ∫ m^(1−α) dm
                if q.abs() < 1e-12 {
                    k * libm::log(hi / lo)
                } else {
                    k * (libm::pow(hi, q) - libm::pow(lo, q)) / q
                }
            })
            .sum();
        raw / self.norm()
    }
}
