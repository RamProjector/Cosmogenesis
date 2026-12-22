//! Uniform per-step diagnostic records, NGP RMS overdensity estimator, console
//! formatting, and atomic CSV export.

use std::{fmt::Write as _, path::Path};

use cosmogenesis_storage::{WritePolicy, write_bytes_atomic};
use serde::{Deserialize, Serialize};

use crate::EngineError;

/// CSV header matching [`DiagnosticRecord::to_csv_row`].
pub const DIAGNOSTICS_CSV_HEADER: &str = "step,scale_factor,redshift,cosmic_time_s,cosmic_time_gyr,hubble_km_s_mpc,dominant_component,dt_s,dln_a,total_mass_kg,momentum_norm_kg_m_s,angular_momentum_norm_kg_m2_s,kinetic_energy_j,potential_energy_j,total_energy_j,energy_rel_drift,layzer_irvine_raw_j,layzer_irvine_rel_u,layzer_irvine_rel_du,virial_ratio,rms_overdensity,overdensity_grid_n,min_pair_distance_m,max_acceleration_m_s2,softening_breached,force_evaluations,wall_time_ms";

/// Flat diagnostic snapshot emitted in canonical SI units (and dimensionless
/// ratios) for both isolated Newtonian and periodic comoving runs.
///
/// Unused frame-specific fields are `None` (rendered as empty CSV cells).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiagnosticRecord {
    /// Discrete integration step counter.
    pub step: u64,
    /// FLRW scale factor `a` (`1.0` for isolated Newtonian runs).
    pub scale_factor: f64,
    /// Redshift `z = 1/a - 1` (`0.0` for isolated Newtonian runs).
    pub redshift: f64,
    /// Cosmic (or isolated coordinate) time in seconds (`None` if undefined).
    pub cosmic_time_s: Option<f64>,
    /// Cosmic (or isolated coordinate) time in gigayears (`None` if undefined).
    pub cosmic_time_gyr: Option<f64>,
    /// Background Hubble rate `H(a)` in `km s⁻¹ Mpc⁻¹`.
    pub hubble_km_s_mpc: f64,
    /// Dominant FLRW background component label.
    pub dominant_component: String,
    /// Duration `Δt` of the step just completed in seconds (`None` at init row).
    pub dt_s: Option<f64>,
    /// Logarithmic scale-factor increment `Δln a` of the step (`None` at init or isolated).
    pub dln_a: Option<f64>,
    /// Total particle mass `Σ m_i` in `kg`.
    pub total_mass_kg: f64,
    /// Euclidean norm of total linear momentum `|P|` (isolated) or total
    /// canonical comoving momentum `|P_can| = |Σ m_i p_i|` (comoving) in `kg m s⁻¹`.
    pub momentum_norm_kg_m_s: f64,
    /// Euclidean norm of total angular momentum `|L|` in `kg m² s⁻¹` (isolated only).
    pub angular_momentum_norm_kg_m2_s: Option<f64>,
    /// Kinetic energy `K` (isolated) or peculiar kinetic energy `K_pec` (comoving) in `J`.
    pub kinetic_energy_j: f64,
    /// Potential energy `U` (isolated) or physical peculiar potential `U_phys = U_com / a` (comoving) in `J`.
    pub potential_energy_j: f64,
    /// Sum `K + U` (isolated) or `K_pec + U_phys` (comoving) in `J`.
    pub total_energy_j: f64,
    /// Relative energy drift `(E - E_0) / |E_0|` (isolated only; `None` if `E_0 == 0`).
    pub energy_rel_drift: Option<f64>,
    /// Raw Layzer–Irvine residual `Δ[a K_pec + U_com] + ∫ K_pec da` in `J` (comoving, since session start/resume).
    pub layzer_irvine_raw_j: Option<f64>,
    /// `raw / |U_com|` (comoving; may spike near `U_com = 0` on perturbed lattices).
    pub layzer_irvine_rel_u: Option<f64>,
    /// `raw / |U_com - U_com,0|` (comoving; shift-invariant across `U_com = 0`).
    pub layzer_irvine_rel_du: Option<f64>,
    /// Virial ratio `2 K / |U|` (note: includes constant Wigner self-energy in comoving mode).
    pub virial_ratio: Option<f64>,
    /// Nearest-Grid-Point (NGP) RMS overdensity `σ_δ = √(⟨δ²⟩)` on a cubic grid
    /// of `overdensity_grid_n³` cells (comoving only).
    pub rms_overdensity: Option<f64>,
    /// Cubic grid cells per side used for `rms_overdensity` (explicit because
    /// `σ_δ` depends on coarse-graining scale).
    pub overdensity_grid_n: Option<usize>,
    /// Minimum pairwise (or minimum-image) particle separation in meters.
    pub min_pair_distance_m: Option<f64>,
    /// Maximum acceleration magnitude `max |a_i|` (isolated) or `max |g_com,i|`
    /// (comoving) in `m s⁻²`.
    pub max_acceleration_m_s2: Option<f64>,
    /// `true` if `min_pair_distance_m < ε` (`ε > 0`) on this evaluation.
    pub softening_breached: bool,
    /// Number of gravity force evaluations executed during this step.
    pub force_evaluations: u8,
    /// Wall-clock duration of this step in milliseconds (informational; excluded
    /// from snapshots so checkpoints remain bit-deterministic).
    pub wall_time_ms: f64,
}

fn fmt_opt_f64(out: &mut String, v: Option<f64>) {
    if let Some(x) = v {
        let _ = write!(out, "{x:.15e}");
    }
}

impl DiagnosticRecord {
    /// Formats this record as a single CSV line (without trailing newline).
    #[must_use]
    pub fn to_csv_row(&self) -> String {
        let mut s = String::with_capacity(256);
        let _ = write!(
            s,
            "{},{:.15e},{:.15e},",
            self.step, self.scale_factor, self.redshift
        );
        fmt_opt_f64(&mut s, self.cosmic_time_s);
        s.push(',');
        fmt_opt_f64(&mut s, self.cosmic_time_gyr);
        let _ = write!(
            s,
            ",{:.15e},{},",
            self.hubble_km_s_mpc, self.dominant_component
        );
        fmt_opt_f64(&mut s, self.dt_s);
        s.push(',');
        fmt_opt_f64(&mut s, self.dln_a);
        let _ = write!(
            s,
            ",{:.15e},{:.15e},",
            self.total_mass_kg, self.momentum_norm_kg_m_s
        );
        fmt_opt_f64(&mut s, self.angular_momentum_norm_kg_m2_s);
        let _ = write!(
            s,
            ",{:.15e},{:.15e},{:.15e},",
            self.kinetic_energy_j, self.potential_energy_j, self.total_energy_j
        );
        fmt_opt_f64(&mut s, self.energy_rel_drift);
        s.push(',');
        fmt_opt_f64(&mut s, self.layzer_irvine_raw_j);
        s.push(',');
        fmt_opt_f64(&mut s, self.layzer_irvine_rel_u);
        s.push(',');
        fmt_opt_f64(&mut s, self.layzer_irvine_rel_du);
        s.push(',');
        fmt_opt_f64(&mut s, self.virial_ratio);
        s.push(',');
        fmt_opt_f64(&mut s, self.rms_overdensity);
        s.push(',');
        if let Some(ng) = self.overdensity_grid_n {
            let _ = write!(s, "{ng}");
        }
        s.push(',');
        fmt_opt_f64(&mut s, self.min_pair_distance_m);
        s.push(',');
        fmt_opt_f64(&mut s, self.max_acceleration_m_s2);
        let _ = write!(
            s,
            ",{},{},{:.3}",
            self.softening_breached, self.force_evaluations, self.wall_time_ms
        );
        s
    }

    /// Formats a concise one-line console summary matching `docs/ROADMAP.md`.
    #[must_use]
    pub fn format_console_line(&self) -> String {
        let t_str = match self.cosmic_time_gyr {
            Some(g) => format!("{g:8.4} Gyr"),
            None => "     n/a Gyr".to_owned(),
        };
        if let Some(li_du) = self.layzer_irvine_rel_du {
            let sig = self
                .rms_overdensity
                .map_or_else(|| "n/a".to_owned(), |v| format!("{v:.3e}"));
            format!(
                "step={:5} t={} a={:.5e} z={:8.4} H={:7.2} |P_can|={:.3e} LI/dU={:+.3e} sig_d={} wall={:.2}ms",
                self.step,
                t_str,
                self.scale_factor,
                self.redshift,
                self.hubble_km_s_mpc,
                self.momentum_norm_kg_m_s,
                li_du,
                sig,
                self.wall_time_ms
            )
        } else if let Some(sig) = self.rms_overdensity {
            format!(
                "step={:5} t={} a={:.5e} z={:8.4} H={:7.2} |P_can|={:.3e} LI/dU=init       sig_d={sig:.3e} wall={:.2}ms",
                self.step,
                t_str,
                self.scale_factor,
                self.redshift,
                self.hubble_km_s_mpc,
                self.momentum_norm_kg_m_s,
                self.wall_time_ms
            )
        } else {
            let de = self
                .energy_rel_drift
                .map_or_else(|| "n/a".to_owned(), |v| format!("{v:+.3e}"));
            let ts = self
                .cosmic_time_s
                .map_or_else(|| "n/a".to_owned(), |v| format!("{v:.4e}s"));
            format!(
                "step={:5} t={} E={:+.5e}J dE/E={de} |P|={:.3e} wall={:.2}ms",
                self.step, ts, self.total_energy_j, self.momentum_norm_kg_m_s, self.wall_time_ms
            )
        }
    }
}

/// Computes a deterministic Nearest-Grid-Point (NGP) mass-weighted RMS
/// overdensity `σ_δ = √(⟨(ρ_c / ρ̄ - 1)²⟩)` on a periodic cubic box `[0, L)³`.
///
/// Chooses `n_grid = floor((N / 8)^{1/3}).clamp(2, 16)` (~8 particles/cell for
/// `N = 64 → 2`, `N = 512 → 4`, `N = 4096 → 8`) so shot noise stays moderate,
/// returning `Some((sigma_delta, n_grid))` (or `None` when `M_tot == 0` or
/// `N == 0`).
#[must_use]
pub fn compute_ngp_rms_overdensity<'a>(
    box_size: f64,
    n_particles: usize,
    iter: impl Iterator<Item = (f64, [f64; 3])> + 'a,
) -> Option<(f64, usize)> {
    if n_particles == 0 || !box_size.is_finite() || box_size <= 0.0 {
        return None;
    }
    let n_grid = (((n_particles as f64) / 8.0).cbrt().floor() as usize).clamp(2, 16);
    let n_cells = n_grid * n_grid * n_grid;
    let mut grid = vec![0.0_f64; n_cells];
    let inv_l = (n_grid as f64) / box_size;
    let mut total_mass = 0.0_f64;
    for (m, pos) in iter {
        if m <= 0.0 {
            continue;
        }
        let ix = ((pos[0] * inv_l).floor() as usize).min(n_grid - 1);
        let iy = ((pos[1] * inv_l).floor() as usize).min(n_grid - 1);
        let iz = ((pos[2] * inv_l).floor() as usize).min(n_grid - 1);
        grid[(ix * n_grid + iy) * n_grid + iz] += m;
        total_mass += m;
    }
    if total_mass <= 0.0 || !total_mass.is_finite() {
        return None;
    }
    let mean = total_mass / (n_cells as f64);
    let sum_sq: f64 = grid
        .iter()
        .map(|&mc| {
            let delta = mc / mean - 1.0;
            delta * delta
        })
        .sum();
    Some(((sum_sq / (n_cells as f64)).sqrt(), n_grid))
}

/// Ordered collection of [`DiagnosticRecord`] rows with atomic CSV persistence.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DiagnosticsLog {
    records: Vec<DiagnosticRecord>,
}

impl DiagnosticsLog {
    /// Creates an empty diagnostics log.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            records: Vec::new(),
        }
    }

    /// Appends a diagnostic record.
    pub fn push(&mut self, record: DiagnosticRecord) {
        self.records.push(record);
    }

    /// All recorded diagnostic rows.
    #[inline]
    #[must_use]
    pub fn records(&self) -> &[DiagnosticRecord] {
        &self.records
    }

    /// Most recent diagnostic row, if any.
    #[inline]
    #[must_use]
    pub fn latest(&self) -> Option<&DiagnosticRecord> {
        self.records.last()
    }

    /// Number of recorded rows.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Returns `true` if empty.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Serializes the full log as UTF-8 CSV bytes (header + LF-terminated rows).
    #[must_use]
    pub fn to_csv_bytes(&self) -> Vec<u8> {
        let mut buf = String::with_capacity(
            DIAGNOSTICS_CSV_HEADER.len() + 1 + self.records.len().saturating_mul(260),
        );
        buf.push_str(DIAGNOSTICS_CSV_HEADER);
        buf.push('\n');
        for rec in &self.records {
            buf.push_str(&rec.to_csv_row());
            buf.push('\n');
        }
        buf.into_bytes()
    }

    /// Atomically writes the CSV diagnostics log to `path`.
    pub fn save_csv(&self, path: &Path, policy: WritePolicy) -> Result<usize, EngineError> {
        let bytes = self.to_csv_bytes();
        write_bytes_atomic(path, &bytes, policy)?;
        Ok(bytes.len())
    }
}
