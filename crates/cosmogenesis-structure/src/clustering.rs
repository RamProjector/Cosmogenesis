//! Deterministic isotropic 3D matter power spectrum `P(k)` estimator for
//! periodic comoving snapshots (Phase 4 — Slice 4D).
//!
//! # Method
//!
//! 1. Assign active (non-test, positive-mass) particle masses `m_i` onto a
//!    periodic cubic grid of side `N_g` (even, `8..=256`) using Cloud-in-Cell
//!    (CIC, `p = 2`) bilinear interpolation in canonical ascending `ParticleId`
//!    order, yielding `m_g` with `Σ_g m_g = M_tot`.
//! 2. Form the dimensionless overdensity field `δ_g = m_g / m̄ - 1`
//!    (`m̄ = M_tot / N_g³`) and record its real-space CIC RMS `σ_δ,CIC`.
//! 3. Execute an unnormalized forward 3D FFT (`rustfft::Fft<f64>`):
//!    `Δ[h] = Σ_g δ_g exp(-2π i g·h / N_g)`.
//! 4. Compute raw per-mode power `P_raw(h) = (V / N_g⁶) |Δ[h]|²` in `Mpc³`
//!    (so `⟨δ²⟩ = (1 / V) Σ_{h≠0} P_raw(h)`). When `deconvolve_cic` is `true`,
//!    divide by the CIC window factor `W_CIC(h)² = Π_a sinc(π h_a / N_g)⁴`
//!    (`sinc(u) = sin(u) / u`, `sinc(0) = 1`).
//! 5. Average modes with `h ≠ 0` and `k ∈ [k_min, k_max]` into radial `k` bins
//!    (`k = (2π / L) |h|` in `Mpc⁻¹`, including all three-dimensional grid
//!    modes once in canonical order) and report both `power_raw_mpc3` and the
//!    Poisson shot-noise-subtracted estimate
//!    `P_sub(k) = P_raw(k) - P_shot`, where `P_shot = V (Σ m_i²) / (Σ m_i)²`
//!    (`= V / N_act` for equal-mass particles).
//!
//! # Validity & Limitations
//!
//! - Applies solely to `CoordinateFrame::ComovingPeriodic` snapshots.
//! - Simple `sinc⁻⁴` deconvolution corrects the CIC smoothing kernel but does
//!   **not** remove Nyquist aliasing (no interlaced grids or iterative Jing
//!   2005 alias correction); quantitative comparisons are most accurate at
//!   `k ≲ 0.5 k_Nyq` where `k_Nyq = π N_g / L`.

use std::{
    f64::consts::{PI, TAU},
    path::Path,
};

use cosmogenesis_core::{CoordinateFrame, MatterKind, ModelKind, constants::MEGAPARSEC_M};
use cosmogenesis_storage::{
    SnapshotEnvelopeV1, SnapshotPayloadV1, WriteOutcome, WritePolicy, hash_canonical_json,
    is_valid_sha256_hex, write_bytes_atomic,
};
use rustfft::{Fft, FftPlanner, num_complex::Complex};
use serde::{Deserialize, Serialize};

use crate::StructureError;

/// Format version tag of [`PowerSpectrumV1`].
pub const POWER_SPECTRUM_FORMAT_VERSION: u32 = 1;

/// Minimum allowed CIC mesh side `N_g` (even).
pub const MIN_PK_GRID_N: usize = 8;

/// Maximum allowed CIC mesh side `N_g` (even, matches `cosmogenesis-gravity`).
pub const MAX_PK_GRID_N: usize = 256;

/// Radial `k`-bin spacing scheme for [`compute_power_spectrum`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BinSpacing {
    /// Uniformly spaced bins in `k` spanning `[k_f, k_max]`.
    #[default]
    Linear,
    /// Uniformly spaced bins in `ln k` spanning `[k_f, k_max]`.
    Log,
}

/// Configuration for the isotropic 3D CIC matter power spectrum estimator.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PowerSpectrumParams {
    /// Periodic cubic mesh cells per side (even integer in `8..=256`).
    pub n_grid: usize,
    /// Optional maximum wavenumber for a shared analysis range; defaults to the grid Nyquist limit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k_max_mpc_inv: Option<f64>,
    /// Optional explicit bin count (`>= 1`). Defaults to `n_grid / 2`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub n_bins: Option<usize>,
    /// Linear or logarithmic `k`-bin spacing.
    #[serde(default)]
    pub spacing: BinSpacing,
    /// If `true`, extend binning up to the cubic corner `√3 k_Nyq`; if `false`
    /// (default), stop at the isotropic Nyquist sphere `k_Nyq = π N_g / L`.
    #[serde(default)]
    pub include_corner_modes: bool,
    /// If `true` (default), divide `|Δ[h]|²` by `Π_a sinc(π h_a / N_g)⁴`.
    #[serde(default = "default_true")]
    pub deconvolve_cic: bool,
    /// If `true`, paint the density on two grids interlaced by half a cell
    /// and combine the Fourier modes with the interlacing phase factor
    /// (Sefusatti et al. 2016). Removes the odd aliasing images — the
    /// dominant aliasing contribution — at the cost of one extra mesh pass
    /// and one extra FFT. Default `false` (digest-stable legacy output).
    #[serde(default)]
    pub interlaced: bool,
}

const fn default_true() -> bool {
    true
}

impl Default for PowerSpectrumParams {
    fn default() -> Self {
        Self {
            n_grid: 32,
            k_max_mpc_inv: None,
            n_bins: None,
            spacing: BinSpacing::Linear,
            include_corner_modes: false,
            deconvolve_cic: true,
            interlaced: false,
        }
    }
}

impl PowerSpectrumParams {
    /// Validates grid dimension and bin count.
    pub fn validate(&self) -> Result<(), StructureError> {
        if self.n_grid < MIN_PK_GRID_N || self.n_grid > MAX_PK_GRID_N || self.n_grid % 2 != 0 {
            return Err(StructureError::InvalidParameters(format!(
                "power spectrum n_grid must be an even integer in {MIN_PK_GRID_N}..={MAX_PK_GRID_N}, got {}",
                self.n_grid
            )));
        }
        if self
            .k_max_mpc_inv
            .is_some_and(|k| !k.is_finite() || k <= 0.0)
        {
            return Err(StructureError::InvalidParameters(
                "power-spectrum k_max_mpc_inv must be finite and positive".to_owned(),
            ));
        }
        if let Some(nb) = self.n_bins {
            if nb == 0 || nb > 10_000 {
                return Err(StructureError::InvalidParameters(format!(
                    "power spectrum n_bins must be in 1..=10000, got {nb}"
                )));
            }
        }
        Ok(())
    }
}

/// Single radial wavenumber bin in [`PowerSpectrumPayloadV1`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PowerSpectrumBin {
    /// Lower bin edge `k_min` in `Mpc⁻¹`.
    pub k_min_mpc_inv: f64,
    /// Upper bin edge `k_max` in `Mpc⁻¹`.
    pub k_max_mpc_inv: f64,
    /// Mean wavenumber of all grid modes falling in this bin (`Mpc⁻¹`; bin midpoint if `mode_count == 0`).
    pub k_mean_mpc_inv: f64,
    /// Number of discrete 3D Fourier grid modes (`h ≠ 0`) assigned to this bin.
    pub mode_count: u64,
    /// Mode-averaged raw (or CIC-deconvolved) power `P_raw(k)` in `Mpc³` (`None` if `mode_count == 0`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_raw_mpc3: Option<f64>,
    /// Shot-noise-subtracted power `P_raw(k) - P_shot` in `Mpc³` (`None` if `mode_count == 0`;
    /// may be negative when sampling variance dips below Poisson shot noise).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_shot_subtracted_mpc3: Option<f64>,
}

/// Unsealed, hashable isotropic power-spectrum payload.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PowerSpectrumPayloadV1 {
    /// Universe name copied from the source snapshot metadata.
    pub universe_name: String,
    /// Originating configuration SHA-256 digest.
    pub config_sha256: String,
    /// Source snapshot payload SHA-256 digest.
    pub snapshot_payload_sha256: String,
    /// Source snapshot discrete step counter.
    pub step: u64,
    /// Source snapshot scale factor `a`.
    pub scale_factor: f64,
    /// Source snapshot redshift `z = 1/a - 1`.
    pub redshift: f64,
    /// Comoving box side `L` in `Mpc`.
    pub box_size_mpc: f64,
    /// Model-fidelity classification (`ModelKind::EmpiricalFit` for finite-grid CIC estimator).
    pub model_kind: ModelKind,
    /// Exact estimator configuration used.
    pub params: PowerSpectrumParams,
    /// Total particles in the source snapshot.
    pub total_particles: usize,
    /// Active massive (non-test) particles assigned to the mesh.
    pub active_particles: usize,
    /// Fundamental wavenumber `k_f = 2π / L` in `Mpc⁻¹`.
    pub k_fundamental_mpc_inv: f64,
    /// Nyquist wavenumber `k_Nyq = π N_g / L` in `Mpc⁻¹`.
    pub k_nyquist_mpc_inv: f64,
    /// Generalized Poisson shot noise `V (Σ m_i²) / (Σ m_i)²` in `Mpc³` (`= V / N_act` for equal masses).
    pub shot_noise_mpc3: f64,
    /// Real-space CIC overdensity RMS `√(⟨δ_g²⟩)` prior to FFT deconvolution.
    pub cic_rms_overdensity: f64,
    /// Radial wavenumber bins in strictly ascending `k` order.
    pub bins: Vec<PowerSpectrumBin>,
}

/// SHA-256-sealed isotropic 3D power-spectrum envelope (`format_version = 1`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PowerSpectrumV1 {
    /// Format version tag (currently [`POWER_SPECTRUM_FORMAT_VERSION`] = `1`).
    pub format_version: u32,
    /// Software crate version.
    pub software_version: String,
    /// Checksum algorithm identifier (`"sha256"`).
    pub checksum_algorithm: String,
    /// Lowercase hex SHA-256 over canonical compact JSON of `payload`.
    pub spectrum_sha256: String,
    /// Sealed spectrum body.
    pub payload: PowerSpectrumPayloadV1,
}

impl PowerSpectrumPayloadV1 {
    /// Validates estimator metadata and all radial-bin invariants before sealing or use.
    pub fn validate(&self) -> Result<(), StructureError> {
        validate_analysis_k_max(&self.params, self.box_size_mpc)?;
        for (label, digest) in [
            ("config", &self.config_sha256),
            ("snapshot payload", &self.snapshot_payload_sha256),
        ] {
            if !is_valid_sha256_hex(digest) {
                return Err(StructureError::InvalidData(format!(
                    "invalid power-spectrum {label} SHA-256 digest"
                )));
            }
        }
        let expected_k_fund = TAU / self.box_size_mpc;
        let expected_k_nyq = PI * self.params.n_grid as f64 / self.box_size_mpc;
        if self.universe_name.is_empty()
            || !self.k_fundamental_mpc_inv.is_finite()
            || (self.k_fundamental_mpc_inv - expected_k_fund).abs()
                > 1.0e-12 * expected_k_fund.abs().max(1.0)
            || !self.k_nyquist_mpc_inv.is_finite()
            || (self.k_nyquist_mpc_inv - expected_k_nyq).abs()
                > 1.0e-12 * expected_k_nyq.abs().max(1.0)
            || !self.scale_factor.is_finite()
            || self.scale_factor <= 0.0
            || !self.redshift.is_finite()
            || self.redshift <= -1.0
            || (self.redshift - (self.scale_factor.recip() - 1.0)).abs() > 1.0e-10
            || self.active_particles == 0
            || self.active_particles > self.total_particles
            || !self.shot_noise_mpc3.is_finite()
            || self.shot_noise_mpc3 <= 0.0
            || !self.cic_rms_overdensity.is_finite()
            || self.cic_rms_overdensity < 0.0
        {
            return Err(StructureError::InvalidData(
                "invalid power-spectrum source metadata or summary values".into(),
            ));
        }
        let expected_edges = radial_bin_edges(self.box_size_mpc, &self.params)?;
        let expected_bins = self.params.n_bins.unwrap_or(self.params.n_grid / 2);
        if self.bins.len() != expected_bins {
            return Err(StructureError::InvalidData(format!(
                "power spectrum has {} bins, expected {expected_bins}",
                self.bins.len()
            )));
        }
        let mut previous_max = self.k_fundamental_mpc_inv;
        for (index, bin) in self.bins.iter().enumerate() {
            let edge_tol = 1.0e-12
                * expected_edges[index]
                    .abs()
                    .max(expected_edges[index + 1].abs())
                    .max(1.0);
            if (bin.k_min_mpc_inv - expected_edges[index]).abs() > edge_tol
                || (bin.k_max_mpc_inv - expected_edges[index + 1]).abs() > edge_tol
                || !bin.k_min_mpc_inv.is_finite()
                || !bin.k_max_mpc_inv.is_finite()
                || !bin.k_mean_mpc_inv.is_finite()
                || !bin.k_min_mpc_inv.eq(&previous_max)
                || bin.k_max_mpc_inv <= bin.k_min_mpc_inv
                || bin.k_mean_mpc_inv
                    < bin.k_min_mpc_inv - 1.0e-12 * bin.k_min_mpc_inv.abs().max(1.0)
                || bin.k_mean_mpc_inv
                    > bin.k_max_mpc_inv + 1.0e-12 * bin.k_max_mpc_inv.abs().max(1.0)
            {
                return Err(StructureError::InvalidData(
                    "invalid or discontinuous power-spectrum bins".into(),
                ));
            }
            let has_power =
                bin.power_raw_mpc3.is_some() || bin.power_shot_subtracted_mpc3.is_some();
            if (bin.mode_count == 0 && has_power)
                || (bin.mode_count > 0
                    && (bin.power_raw_mpc3.is_none() || bin.power_shot_subtracted_mpc3.is_none()))
            {
                return Err(StructureError::InvalidData(
                    "power-spectrum bin mode count and metrics disagree".into(),
                ));
            }
            if let (Some(raw), Some(sub)) = (bin.power_raw_mpc3, bin.power_shot_subtracted_mpc3) {
                if !raw.is_finite()
                    || !sub.is_finite()
                    || raw < 0.0
                    || (sub - (raw - self.shot_noise_mpc3)).abs()
                        > 1.0e-10 * raw.abs().max(self.shot_noise_mpc3).max(1.0)
                {
                    return Err(StructureError::InvalidData(
                        "invalid auto-spectrum power or shot-noise subtraction".into(),
                    ));
                }
            }
            previous_max = bin.k_max_mpc_inv;
        }
        let expected_k_max = self.params.k_max_mpc_inv.unwrap_or_else(|| {
            let nyq = PI * self.params.n_grid as f64 / self.box_size_mpc;
            if self.params.include_corner_modes {
                nyq * 3.0_f64.sqrt()
            } else {
                nyq
            }
        });
        if (previous_max - expected_k_max).abs() > 1.0e-12 * expected_k_max.abs().max(1.0) {
            return Err(StructureError::InvalidData(
                "power-spectrum final bin edge disagrees with configured k_max".into(),
            ));
        }
        Ok(())
    }
}

impl PowerSpectrumV1 {
    /// Seals `payload` with its canonical compact-JSON SHA-256 digest.
    pub fn seal(payload: PowerSpectrumPayloadV1) -> Result<Self, StructureError> {
        payload.validate()?;
        let spectrum_sha256 = hash_canonical_json(&payload, "power_spectrum_v1")?;
        Ok(Self {
            format_version: POWER_SPECTRUM_FORMAT_VERSION,
            software_version: env!("CARGO_PKG_VERSION").to_owned(),
            checksum_algorithm: "sha256".to_owned(),
            spectrum_sha256,
            payload,
        })
    }

    /// Verifies format version, checksum header, SHA-256 digest, and parameters.
    pub fn validate(&self) -> Result<(), StructureError> {
        if self.format_version != POWER_SPECTRUM_FORMAT_VERSION {
            return Err(StructureError::UnsupportedCatalogVersion {
                found: self.format_version,
                expected: POWER_SPECTRUM_FORMAT_VERSION,
            });
        }
        if self.checksum_algorithm != "sha256" || !is_valid_sha256_hex(&self.spectrum_sha256) {
            return Err(StructureError::InvalidData(format!(
                "invalid power spectrum checksum header: alg={}, digest={}",
                self.checksum_algorithm, self.spectrum_sha256
            )));
        }
        let computed = hash_canonical_json(&self.payload, "power_spectrum_v1")?;
        if computed != self.spectrum_sha256 {
            return Err(StructureError::ChecksumMismatch {
                expected: self.spectrum_sha256.clone(),
                computed,
            });
        }
        self.payload.validate()?;
        Ok(())
    }

    /// Atomically writes this spectrum to `path`.
    pub fn save_atomic(
        &self,
        path: &Path,
        policy: WritePolicy,
        pretty: bool,
    ) -> Result<WriteOutcome, StructureError> {
        self.validate()?;
        let bytes = if pretty {
            serde_json::to_vec_pretty(self)
        } else {
            serde_json::to_vec(self)
        }
        .map_err(|e| {
            StructureError::InvalidData(format!("failed to serialize power spectrum: {e}"))
        })?;
        let backup_path = write_bytes_atomic(path, &bytes, policy)?;
        Ok(WriteOutcome {
            path: path.to_path_buf(),
            backup_path,
            bytes_written: bytes.len(),
            payload_sha256: self.spectrum_sha256.clone(),
        })
    }
}

/// Reads and verifies a SHA-256-sealed [`PowerSpectrumV1`] from disk.
pub fn load_power_spectrum(path: &Path) -> Result<PowerSpectrumV1, StructureError> {
    let bytes = std::fs::read(path).map_err(|e| {
        StructureError::InvalidData(format!("failed to read `{}`: {e}", path.display()))
    })?;
    let spec: PowerSpectrumV1 = serde_json::from_slice(&bytes).map_err(|e| {
        StructureError::InvalidData(format!("failed to parse `{}`: {e}", path.display()))
    })?;
    spec.validate()?;
    Ok(spec)
}

fn radial_bin_edges(
    box_size_mpc: f64,
    params: &PowerSpectrumParams,
) -> Result<Vec<f64>, StructureError> {
    validate_analysis_k_max(params, box_size_mpc)?;
    let k_min = TAU / box_size_mpc;
    let k_max = params.k_max_mpc_inv.unwrap_or_else(|| {
        let nyquist = PI * params.n_grid as f64 / box_size_mpc;
        if params.include_corner_modes {
            nyquist * 3.0_f64.sqrt()
        } else {
            nyquist
        }
    });
    let n_bins = params.n_bins.unwrap_or(params.n_grid / 2);
    let mut edges = Vec::with_capacity(n_bins + 1);
    match params.spacing {
        BinSpacing::Linear => {
            let width = (k_max - k_min) / n_bins as f64;
            for i in 0..=n_bins {
                edges.push(if i == n_bins {
                    k_max
                } else {
                    k_min + i as f64 * width
                });
            }
        }
        BinSpacing::Log => {
            let log_min = k_min.ln();
            let width = (k_max.ln() - log_min) / n_bins as f64;
            for i in 0..=n_bins {
                edges.push(if i == 0 {
                    k_min
                } else if i == n_bins {
                    k_max
                } else {
                    (log_min + i as f64 * width).exp()
                });
            }
        }
    }
    Ok(edges)
}

fn validate_analysis_k_max(
    params: &PowerSpectrumParams,
    box_size_mpc: f64,
) -> Result<(), StructureError> {
    params.validate()?;
    if !box_size_mpc.is_finite() || box_size_mpc <= 0.0 {
        return Err(StructureError::InvalidData(
            "power-spectrum box size must be finite and positive".into(),
        ));
    }
    let k_fund = TAU / box_size_mpc;
    let k_nyq = PI * params.n_grid as f64 / box_size_mpc;
    let grid_limit = if params.include_corner_modes {
        k_nyq * 3.0_f64.sqrt()
    } else {
        k_nyq
    };
    let requested = params.k_max_mpc_inv.unwrap_or(grid_limit);
    if requested <= k_fund || requested > grid_limit {
        return Err(StructureError::InvalidParameters(format!(
            "k_max_mpc_inv must be greater than k_f={k_fund} and no greater than the configured grid limit {grid_limit}"
        )));
    }
    Ok(())
}

#[inline]
fn norm_zero(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x }
}

#[inline]
fn sinc(u: f64) -> f64 {
    if u.abs() < 1.0e-8 {
        1.0 - (u * u) / 6.0
    } else {
        u.sin() / u
    }
}

#[inline]
fn signed_wave(q: usize, n: usize) -> f64 {
    if q <= n / 2 {
        q as f64
    } else {
        (q as f64) - (n as f64)
    }
}

/// Unnormalized in-place 3D forward FFT on a row-major (`z`-contiguous) `n³` grid.
fn fft3d_in_place(
    grid: &mut [Complex<f64>],
    n: usize,
    fft: &dyn Fft<f64>,
    lane: &mut [Complex<f64>],
    scratch: &mut [Complex<f64>],
) {
    let n2 = n * n;
    // z-axis (contiguous)
    for row in grid.chunks_exact_mut(n) {
        fft.process_with_scratch(row, scratch);
    }
    // y-axis (stride n)
    for x in 0..n {
        let bx = x * n2;
        for z in 0..n {
            for (y, slot) in lane.iter_mut().enumerate() {
                *slot = grid[bx + y * n + z];
            }
            fft.process_with_scratch(lane, scratch);
            for (y, val) in lane.iter().enumerate() {
                grid[bx + y * n + z] = *val;
            }
        }
    }
    // x-axis (stride n^2)
    for y in 0..n {
        let by = y * n;
        for z in 0..n {
            for (x, slot) in lane.iter_mut().enumerate() {
                *slot = grid[x * n2 + by + z];
            }
            fft.process_with_scratch(lane, scratch);
            for (x, val) in lane.iter().enumerate() {
                grid[x * n2 + by + z] = *val;
            }
        }
    }
}

/// Computes the isotropic 3D CIC matter power spectrum `P(k)` for a verified
/// `ComovingPeriodic` snapshot.
pub fn compute_power_spectrum(
    snapshot: &SnapshotEnvelopeV1,
    params: &PowerSpectrumParams,
) -> Result<PowerSpectrumV1, StructureError> {
    snapshot.validate()?;
    compute_power_spectrum_payload(&snapshot.payload, &snapshot.payload_sha256, params)
}

/// Format version for sealed matched-field cross-power results.
pub const CROSS_POWER_FORMAT_VERSION: u32 = 1;

/// Isotropic auto- and cross-power measurements for one shared radial bin.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrossPowerBin {
    /// Lower edge of the shared radial bin in Mpc⁻¹.
    pub k_min_mpc_inv: f64,
    /// Upper edge of the shared radial bin in Mpc⁻¹.
    pub k_max_mpc_inv: f64,
    /// Mode-averaged wavenumber in Mpc⁻¹ (bin midpoint for empty bins).
    pub k_mean_mpc_inv: f64,
    /// Number of Fourier modes accumulated into this bin.
    pub mode_count: u64,
    /// Auto power of field A in Mpc³, absent for empty bins.
    pub power_a_mpc3: Option<f64>,
    /// Auto power of field B in Mpc³, absent for empty bins.
    pub power_b_mpc3: Option<f64>,
    /// Real cross power `Re[δ_A δ_B*]` in Mpc³, absent for empty bins.
    pub cross_power_mpc3: Option<f64>,
    /// Pearson-like Fourier coherence `P_ab / sqrt(P_aa P_bb)`; absent if either auto power is zero.
    pub correlation: Option<f64>,
}

/// Hashable payload for a matched-field cross-power result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrossPowerPayloadV1 {
    /// Source universe identifier from snapshot A.
    pub universe_a: String,
    /// Source universe identifier from snapshot B.
    pub universe_b: String,
    /// Configuration digest for snapshot A.
    pub config_sha256_a: String,
    /// Configuration digest for snapshot B.
    pub config_sha256_b: String,
    /// Snapshot payload digest for field A.
    pub snapshot_payload_sha256_a: String,
    /// Snapshot payload digest for field B.
    pub snapshot_payload_sha256_b: String,
    /// Simulation step for snapshot A.
    pub step_a: u64,
    /// Simulation step for snapshot B.
    pub step_b: u64,
    /// Shared scale factor.
    pub scale_factor: f64,
    /// Shared periodic box side in Mpc.
    pub box_size_mpc: f64,
    /// Shared estimator configuration.
    pub params: PowerSpectrumParams,
    /// This estimator deliberately does not subtract a Poisson term.
    pub shot_noise_subtracted: bool,
    /// Matched-bin power measurements.
    pub bins: Vec<CrossPowerBin>,
}

impl CrossPowerPayloadV1 {
    /// Validates source identities, shared epoch/box, bin ordering and values.
    pub fn validate(&self) -> Result<(), StructureError> {
        self.params.validate()?;
        if self.shot_noise_subtracted {
            return Err(StructureError::InvalidData(
                "cross-power schema v1 does not define shot-noise subtraction".into(),
            ));
        }
        if self.universe_a.trim().is_empty() || self.universe_b.trim().is_empty() {
            return Err(StructureError::InvalidData(
                "cross-spectrum source universe names must not be empty".into(),
            ));
        }
        for (label, digest) in [
            ("config A", &self.config_sha256_a),
            ("config B", &self.config_sha256_b),
            ("snapshot A", &self.snapshot_payload_sha256_a),
            ("snapshot B", &self.snapshot_payload_sha256_b),
        ] {
            if !is_valid_sha256_hex(digest) {
                return Err(StructureError::InvalidData(format!(
                    "invalid {label} SHA-256 digest"
                )));
            }
        }
        if !self.scale_factor.is_finite()
            || self.scale_factor <= 0.0
            || !self.box_size_mpc.is_finite()
            || self.box_size_mpc <= 0.0
        {
            return Err(StructureError::InvalidData(
                "invalid cross-spectrum epoch or box size".into(),
            ));
        }
        validate_analysis_k_max(&self.params, self.box_size_mpc)?;
        let expected_edges = radial_bin_edges(self.box_size_mpc, &self.params)?;
        let expected_bins = self.params.n_bins.unwrap_or(self.params.n_grid / 2);
        if self.bins.len() != expected_bins {
            return Err(StructureError::InvalidData(format!(
                "cross-spectrum has {} bins, expected {expected_bins}",
                self.bins.len()
            )));
        }
        let mut previous = f64::NEG_INFINITY;
        for (index, bin) in self.bins.iter().enumerate() {
            let edge_tol = 1.0e-12
                * expected_edges[index]
                    .abs()
                    .max(expected_edges[index + 1].abs())
                    .max(1.0);
            if (bin.k_min_mpc_inv - expected_edges[index]).abs() > edge_tol
                || (bin.k_max_mpc_inv - expected_edges[index + 1]).abs() > edge_tol
                || !bin.k_min_mpc_inv.is_finite()
                || !bin.k_max_mpc_inv.is_finite()
                || !bin.k_mean_mpc_inv.is_finite()
                || bin.k_min_mpc_inv < previous
                || bin.k_max_mpc_inv <= bin.k_min_mpc_inv
                || bin.k_mean_mpc_inv
                    < bin.k_min_mpc_inv - 1.0e-12 * bin.k_min_mpc_inv.abs().max(1.0)
                || bin.k_mean_mpc_inv
                    > bin.k_max_mpc_inv + 1.0e-12 * bin.k_max_mpc_inv.abs().max(1.0)
            {
                return Err(StructureError::InvalidData(format!(
                    "invalid or unordered cross-spectrum bin: [{}, {}, {}], previous upper edge {}",
                    bin.k_min_mpc_inv, bin.k_mean_mpc_inv, bin.k_max_mpc_inv, previous
                )));
            }
            previous = bin.k_max_mpc_inv;
            let powers = [bin.power_a_mpc3, bin.power_b_mpc3, bin.cross_power_mpc3];
            let has_any_metric = powers.iter().any(Option::is_some) || bin.correlation.is_some();
            if (bin.mode_count == 0 && has_any_metric)
                || (bin.mode_count > 0 && powers.iter().any(Option::is_none))
            {
                return Err(StructureError::InvalidData(
                    "cross-spectrum bin mode count and metrics disagree".into(),
                ));
            }
            if bin.mode_count > 0 {
                let expects_r = bin.power_a_mpc3.is_some_and(|v| v > 0.0)
                    && bin.power_b_mpc3.is_some_and(|v| v > 0.0);
                if expects_r != bin.correlation.is_some() {
                    return Err(StructureError::InvalidData(
                        "cross-spectrum correlation presence disagrees with auto powers".into(),
                    ));
                }
            }
            for value in [
                bin.power_a_mpc3,
                bin.power_b_mpc3,
                bin.cross_power_mpc3,
                bin.correlation,
            ]
            .into_iter()
            .flatten()
            {
                if !value.is_finite() {
                    return Err(StructureError::InvalidData(
                        "non-finite cross-spectrum bin value".into(),
                    ));
                }
            }
            if bin.power_a_mpc3.is_some_and(|v| v < 0.0)
                || bin.power_b_mpc3.is_some_and(|v| v < 0.0)
                || bin.correlation.is_some_and(|v| v.abs() > 1.0 + 1.0e-10)
                || ((bin.power_a_mpc3 == Some(0.0) || bin.power_b_mpc3 == Some(0.0))
                    && bin.cross_power_mpc3.is_some_and(|v| v != 0.0))
            {
                return Err(StructureError::InvalidData(
                    "cross-spectrum power or correlation violates its physical range".into(),
                ));
            }
            if let (Some(pa), Some(pb), Some(px)) =
                (bin.power_a_mpc3, bin.power_b_mpc3, bin.cross_power_mpc3)
            {
                if pa > 0.0 && pb > 0.0 {
                    let expected = px / (pa * pb).sqrt();
                    if bin
                        .correlation
                        .is_none_or(|r| (r - expected).abs() > 1.0e-10)
                    {
                        return Err(StructureError::InvalidData(
                            "cross-spectrum correlation disagrees with powers".into(),
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

/// SHA-256-sealed matched-field cross-spectrum diagnostic.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrossPowerSpectrumV1 {
    /// Cross-power schema version.
    pub format_version: u32,
    /// COSMOGENESIS structure-crate version.
    pub software_version: String,
    /// Checksum identifier (`sha256`).
    pub checksum_algorithm: String,
    /// SHA-256 over canonical compact JSON of `payload`.
    pub spectrum_sha256: String,
    /// Cross-spectrum payload and source provenance.
    pub payload: CrossPowerPayloadV1,
}

impl CrossPowerSpectrumV1 {
    /// Seals a validated payload using canonical compact JSON.
    pub fn seal(payload: CrossPowerPayloadV1) -> Result<Self, StructureError> {
        payload.validate()?;
        let spectrum_sha256 = hash_canonical_json(&payload, "cross_power_v1")?;
        Ok(Self {
            format_version: CROSS_POWER_FORMAT_VERSION,
            software_version: env!("CARGO_PKG_VERSION").into(),
            checksum_algorithm: "sha256".into(),
            spectrum_sha256,
            payload,
        })
    }

    /// Revalidates the envelope and its payload checksum.
    pub fn validate(&self) -> Result<(), StructureError> {
        if self.format_version != CROSS_POWER_FORMAT_VERSION {
            return Err(StructureError::InvalidData(format!(
                "unsupported cross-power format_version {}",
                self.format_version
            )));
        }
        if self.checksum_algorithm != "sha256" || !is_valid_sha256_hex(&self.spectrum_sha256) {
            return Err(StructureError::InvalidData(
                "invalid cross-power checksum header".into(),
            ));
        }
        self.payload.validate()?;
        let computed = hash_canonical_json(&self.payload, "cross_power_v1")?;
        if computed != self.spectrum_sha256 {
            return Err(StructureError::ChecksumMismatch {
                expected: self.spectrum_sha256.clone(),
                computed,
            });
        }
        Ok(())
    }

    /// Atomically writes the sealed result.
    pub fn save_atomic(
        &self,
        path: &Path,
        policy: WritePolicy,
        pretty: bool,
    ) -> Result<WriteOutcome, StructureError> {
        self.validate()?;
        let bytes = if pretty {
            serde_json::to_vec_pretty(self)
        } else {
            serde_json::to_vec(self)
        }
        .map_err(|e| {
            StructureError::InvalidData(format!("failed to serialize cross-power result: {e}"))
        })?;
        let backup_path = write_bytes_atomic(path, &bytes, policy)?;
        Ok(WriteOutcome {
            path: path.to_path_buf(),
            backup_path,
            bytes_written: bytes.len(),
            payload_sha256: self.spectrum_sha256.clone(),
        })
    }
}

/// Loads and checksum-validates a sealed cross-power result.
pub fn load_cross_power_spectrum(path: &Path) -> Result<CrossPowerSpectrumV1, StructureError> {
    let bytes = std::fs::read(path).map_err(|e| {
        StructureError::InvalidData(format!("failed to read `{}`: {e}", path.display()))
    })?;
    let spectrum: CrossPowerSpectrumV1 = serde_json::from_slice(&bytes).map_err(|e| {
        StructureError::InvalidData(format!("failed to parse `{}`: {e}", path.display()))
    })?;
    spectrum.validate()?;
    Ok(spectrum)
}

/// Computes and seals matched-field cross powers for two verified snapshots.
pub fn compute_cross_power_spectrum(
    a: &SnapshotEnvelopeV1,
    b: &SnapshotEnvelopeV1,
    params: &PowerSpectrumParams,
) -> Result<CrossPowerSpectrumV1, StructureError> {
    a.validate()?;
    b.validate()?;
    let bins = compute_cross_power_spectrum_payload(&a.payload, &b.payload, params)?;
    let box_size_m = a.payload.state.box_size_m.ok_or_else(|| {
        StructureError::InvalidData("cross-power snapshot missing box_size_m".into())
    })?;
    CrossPowerSpectrumV1::seal(CrossPowerPayloadV1 {
        universe_a: a.payload.metadata.universe_name.clone(),
        universe_b: b.payload.metadata.universe_name.clone(),
        config_sha256_a: a.payload.metadata.config_sha256.clone(),
        config_sha256_b: b.payload.metadata.config_sha256.clone(),
        snapshot_payload_sha256_a: a.payload_sha256.clone(),
        snapshot_payload_sha256_b: b.payload_sha256.clone(),
        step_a: a.payload.state.step.get(),
        step_b: b.payload.state.step.get(),
        scale_factor: a.payload.state.scale_factor.get(),
        box_size_mpc: box_size_m / MEGAPARSEC_M,
        params: params.clone(),
        shot_noise_subtracted: false,
        bins,
    })
}

/// Computes matched-grid auto/cross powers for two periodic snapshots at the
/// same box size and epoch. Fields use the same CIC, FFT, deconvolution,
/// interlacing, mode selection, and radial bins. Cross power is the real part
/// of `delta_a(k) * conj(delta_b(k))`; no Poisson subtraction is applied.
pub fn compute_cross_power_spectrum_payload(
    a: &SnapshotPayloadV1,
    b: &SnapshotPayloadV1,
    params: &PowerSpectrumParams,
) -> Result<Vec<CrossPowerBin>, StructureError> {
    params.validate()?;
    a.validate()?;
    b.validate()?;
    if a.state.coordinate_frame != CoordinateFrame::ComovingPeriodic
        || b.state.coordinate_frame != CoordinateFrame::ComovingPeriodic
    {
        return Err(StructureError::InvalidParameters(
            "cross power requires two comoving_periodic snapshots".to_owned(),
        ));
    }
    let la = a
        .state
        .box_size_m
        .ok_or_else(|| StructureError::InvalidData("snapshot A missing box_size_m".into()))?;
    let lb = b
        .state
        .box_size_m
        .ok_or_else(|| StructureError::InvalidData("snapshot B missing box_size_m".into()))?;
    if (la - lb).abs() > 1.0e-12 * la.abs().max(lb.abs()) {
        return Err(StructureError::InvalidParameters(
            "cross power requires matching box sizes".into(),
        ));
    }
    let aa = a.state.scale_factor.get();
    let ab = b.state.scale_factor.get();
    if (aa - ab).abs() > 1.0e-12 * aa.abs().max(ab.abs()) {
        return Err(StructureError::InvalidParameters(
            "cross power requires matching scale factors".into(),
        ));
    }
    let l_mpc = la / MEGAPARSEC_M;
    validate_analysis_k_max(params, l_mpc)?;
    let n = params.n_grid;
    let fa = density_fourier_modes(a, n, params.interlaced)?;
    let fb = density_fourier_modes(b, n, params.interlaced)?;
    let n2 = n * n;
    let nf = n as f64;
    let volume = l_mpc.powi(3);
    let edges = radial_bin_edges(l_mpc, params)?;
    let kf = edges[0];
    let nb = edges.len() - 1;
    let khi = edges[nb];
    let inv_w: Vec<f64> = (0..n)
        .map(|q| {
            if params.deconvolve_cic {
                let s = sinc(PI * signed_wave(q, n) / nf);
                (s * s * s * s).recip()
            } else {
                1.0
            }
        })
        .collect();
    let mut count = vec![0_u64; nb];
    let mut ksum = vec![0.0; nb];
    let mut paa = vec![0.0; nb];
    let mut pbb = vec![0.0; nb];
    let mut pab = vec![0.0; nb];
    let kmax_tol = khi * (1.0 + 1.0e-12);
    let kmin_tol = kf * (1.0 - 1.0e-12);
    for qx in 0..n {
        let sx = signed_wave(qx, n);
        for qy in 0..n {
            let sy = signed_wave(qy, n);
            let zstart = usize::from(qx == 0 && qy == 0);
            for qz in zstart..n {
                let sz = signed_wave(qz, n);
                let kfmode = kf * (sx * sx + sy * sy + sz * sz).sqrt();
                if kfmode < kmin_tol || kfmode > kmax_tol {
                    continue;
                }
                let raw = match params.spacing {
                    BinSpacing::Linear => ((kfmode - kf) * nb as f64 / (khi - kf)).floor() as isize,
                    BinSpacing::Log => ((kfmode.ln() - kf.ln()) * nb as f64 / (khi.ln() - kf.ln()))
                        .floor() as isize,
                };
                let j = raw.clamp(0, (nb - 1) as isize) as usize;
                let i = qx * n2 + qy * n + qz;
                let w = inv_w[qx] * inv_w[qy] * inv_w[qz];
                let norm = volume / ((n * n * n) as f64).powi(2);
                let x = fa[i];
                let y = fb[i];
                count[j] += 1;
                ksum[j] += kfmode;
                paa[j] += norm * (x.re * x.re + x.im * x.im) * w;
                pbb[j] += norm * (y.re * y.re + y.im * y.im) * w;
                pab[j] += norm * (x.re * y.re + x.im * y.im) * w;
            }
        }
    }
    Ok((0..nb)
        .map(|j| {
            let (kmean, pa, pb, px, r) = if count[j] > 0 {
                let c = count[j] as f64;
                let pa = paa[j] / c;
                let pb = pbb[j] / c;
                let px = pab[j] / c;
                (
                    ksum[j] / c,
                    Some(pa),
                    Some(pb),
                    Some(px),
                    if pa > 0.0 && pb > 0.0 {
                        Some(px / (pa * pb).sqrt())
                    } else {
                        None
                    },
                )
            } else {
                let lo = edges[j];
                let hi = edges[j + 1];
                (
                    match params.spacing {
                        BinSpacing::Linear => 0.5 * (lo + hi),
                        BinSpacing::Log => (lo * hi).sqrt(),
                    },
                    None,
                    None,
                    None,
                    None,
                )
            };
            CrossPowerBin {
                k_min_mpc_inv: edges[j],
                k_max_mpc_inv: edges[j + 1],
                k_mean_mpc_inv: kmean,
                mode_count: count[j],
                power_a_mpc3: pa,
                power_b_mpc3: pb,
                cross_power_mpc3: px,
                correlation: r,
            }
        })
        .collect())
}

/// CIC density field transformed to Fourier space. Particle ordering and
/// interlacing are identical to the auto-spectrum estimator.
fn density_fourier_modes(
    payload: &SnapshotPayloadV1,
    n: usize,
    interlaced: bool,
) -> Result<Vec<Complex<f64>>, StructureError> {
    let box_m = payload.state.box_size_m.ok_or_else(|| {
        StructureError::InvalidData("periodic snapshot missing box_size_m".into())
    })?;
    let n3 = n * n * n;
    let nf = n as f64;
    let inv_box = box_m.recip();
    let p = &payload.particles;
    let mut order: Vec<usize> = (0..p.len())
        .filter(|&i| p.kinds[i] != MatterKind::TestParticle && p.masses_kg[i].as_kg() > 0.0)
        .collect();
    order.sort_unstable_by_key(|&i| p.ids[i]);
    if order.is_empty() {
        return Err(StructureError::InvalidData(
            "cross power cannot use an empty active field".into(),
        ));
    }
    let mass: f64 = order.iter().map(|&i| p.masses_kg[i].as_kg()).sum();
    if !mass.is_finite() || mass <= 0.0 {
        return Err(StructureError::InvalidData(
            "invalid total mass in cross-power field".into(),
        ));
    }

    let mut modes = Vec::with_capacity(if interlaced { 2 } else { 1 });
    for pass in 0..if interlaced { 2 } else { 1 } {
        let offset = if pass == 0 { 0.0 } else { 0.5 };
        let mut rho = vec![0.0; n3];
        for &i in &order {
            let pos = p.positions_m[i].to_array();
            let g = [
                (pos[0] * inv_box).rem_euclid(1.0) * nf + offset,
                (pos[1] * inv_box).rem_euclid(1.0) * nf + offset,
                (pos[2] * inv_box).rem_euclid(1.0) * nf + offset,
            ];
            let lo = [
                g[0].floor() as usize % n,
                g[1].floor() as usize % n,
                g[2].floor() as usize % n,
            ];
            let f = [
                g[0] - g[0].floor(),
                g[1] - g[1].floor(),
                g[2] - g[2].floor(),
            ];
            let m = p.masses_kg[i].as_kg();
            for dx in 0..2 {
                for dy in 0..2 {
                    for dz in 0..2 {
                        let x = (lo[0] + dx) % n;
                        let y = (lo[1] + dy) % n;
                        let z = (lo[2] + dz) % n;
                        let wx = if dx == 0 { 1.0 - f[0] } else { f[0] };
                        let wy = if dy == 0 { 1.0 - f[1] } else { f[1] };
                        let wz = if dz == 0 { 1.0 - f[2] } else { f[2] };
                        rho[x * n * n + y * n + z] += m * wx * wy * wz;
                    }
                }
            }
        }
        let mut grid: Vec<Complex<f64>> = rho
            .into_iter()
            .map(|m| Complex::new(m * n3 as f64 / mass - 1.0, 0.0))
            .collect();
        let mut planner = FftPlanner::<f64>::new();
        let fft = planner.plan_fft_forward(n);
        let mut lane = vec![Complex::new(0.0, 0.0); n];
        let mut scratch = vec![Complex::new(0.0, 0.0); fft.get_inplace_scratch_len()];
        fft3d_in_place(&mut grid, n, fft.as_ref(), &mut lane, &mut scratch);
        modes.push(grid);
    }
    if interlaced {
        let (primary, shifted_modes) = modes.split_at_mut(1);
        let primary = &mut primary[0];
        let shifted = &shifted_modes[0];
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    let i = x * n * n + y * n + z;
                    let phase =
                        PI * (signed_wave(x, n) + signed_wave(y, n) + signed_wave(z, n)) / nf;
                    let rot = Complex::new(phase.cos(), phase.sin());
                    primary[i] = (primary[i] + shifted[i] * rot) * 0.5;
                }
            }
        }
    }
    Ok(modes.remove(0))
}

/// Computes the isotropic 3D CIC matter power spectrum `P(k)` for an unsealed
/// `ComovingPeriodic` [`SnapshotPayloadV1`].
pub fn compute_power_spectrum_payload(
    payload: &SnapshotPayloadV1,
    snapshot_payload_sha256: &str,
    params: &PowerSpectrumParams,
) -> Result<PowerSpectrumV1, StructureError> {
    params.validate()?;
    payload.validate()?;
    if payload.state.coordinate_frame != CoordinateFrame::ComovingPeriodic {
        return Err(StructureError::InvalidParameters(
            "power spectrum requires a comoving_periodic snapshot".to_owned(),
        ));
    }
    let box_m = payload.state.box_size_m.ok_or_else(|| {
        StructureError::InvalidData("comoving_periodic snapshot is missing box_size_m".to_owned())
    })?;
    let box_mpc = box_m / MEGAPARSEC_M;
    validate_analysis_k_max(params, box_mpc)?;
    let vol_mpc = box_mpc * box_mpc * box_mpc;

    let n = params.n_grid;
    let n2 = n * n;
    let n3 = n2 * n;
    let nf = n as f64;
    let inv_box = box_m.recip();

    // Sort active particles by ascending ParticleId for strict permutation invariance.
    let pset = &payload.particles;
    let total_particles = pset.len();
    let mut order: Vec<usize> = (0..total_particles)
        .filter(|&i| pset.kinds[i] != MatterKind::TestParticle && pset.masses_kg[i].as_kg() > 0.0)
        .collect();
    order.sort_unstable_by_key(|&i| pset.ids[i]);
    let active_particles = order.len();
    if active_particles == 0 {
        return Err(StructureError::InvalidData(
            "cannot compute power spectrum with zero active massive particles".to_owned(),
        ));
    }

    // 1. CIC mass assignment onto n^3 grid (optionally twice, interlaced by
    //    half a cell per axis; Sefusatti et al. 2016).
    let n_passes = if params.interlaced { 2 } else { 1 };
    let mut grids: Vec<Vec<Complex<f64>>> = Vec::with_capacity(n_passes);
    let mut m_tot = 0.0_f64;
    let mut mass_grid = vec![0.0_f64; n3];
    let mut d_sq = 0.0_f64;
    let mut first_pass = true;
    for pass in 0..n_passes {
        let offset = if pass == 0 { 0.0 } else { 0.5 };
        for &idx in &order {
            let m = pset.masses_kg[idx].as_kg();
            if first_pass {
                m_tot += m;
            }
            let p = pset.positions_m[idx].to_array();
            let gx = (p[0] * inv_box).rem_euclid(1.0) * nf + offset;
            let gy = (p[1] * inv_box).rem_euclid(1.0) * nf + offset;
            let gz = (p[2] * inv_box).rem_euclid(1.0) * nf + offset;
            let ix0 = (gx.floor() as usize) % n;
            let iy0 = (gy.floor() as usize) % n;
            let iz0 = (gz.floor() as usize) % n;
            let fx = gx - gx.floor();
            let fy = gy - gy.floor();
            let fz = gz - gz.floor();
            let ix1 = (ix0 + 1) % n;
            let iy1 = (iy0 + 1) % n;
            let iz1 = (iz0 + 1) % n;
            let wx = [1.0 - fx, fx];
            let wy = [1.0 - fy, fy];
            let wz = [1.0 - fz, fz];
            let ix = [ix0 * n2, ix1 * n2];
            let iy = [iy0 * n, iy1 * n];
            let iz = [iz0, iz1];
            for a in 0..2 {
                for b in 0..2 {
                    let mab = m * wx[a] * wy[b];
                    let base = ix[a] + iy[b];
                    mass_grid[base + iz[0]] += mab * wz[0];
                    mass_grid[base + iz[1]] += mab * wz[1];
                }
            }
        }

        // 2. Overdensity δ_g = m_g / m̄ - 1 (first pass also yields the RMS).
        let inv_mbar = (n3 as f64) / m_tot;
        let mut grid = Vec::with_capacity(n3);
        for &mg in &mass_grid {
            let d = mg * inv_mbar - 1.0;
            if first_pass {
                d_sq += d * d;
            }
            grid.push(Complex::new(d, 0.0));
        }
        grids.push(grid);
        mass_grid.iter_mut().for_each(|v| *v = 0.0);
        first_pass = false;
    }
    let cic_rms = norm_zero((d_sq / (n3 as f64)).sqrt());
    // Generalized Poisson shot noise using (m_i / m_tot)^2 to stay overflow-safe for large m_tot.
    let inv_mtot = m_tot.recip();
    let frac_sq: f64 = order
        .iter()
        .map(|&i| {
            let f = pset.masses_kg[i].as_kg() * inv_mtot;
            f * f
        })
        .sum();
    let shot_noise_mpc3 = norm_zero(vol_mpc * frac_sq);

    // 3. Forward 3D FFT (per pass), then interlacing combination
    //    δ(k) = [δ₁(k) + e^{-iπ Σ_a h_a / N_g} δ₂(k)] / 2 (removes odd images).
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    let mut lane = vec![Complex::new(0.0, 0.0); n];
    let mut scratch = vec![Complex::new(0.0, 0.0); fft.get_inplace_scratch_len()];
    for g in grids.iter_mut() {
        fft3d_in_place(g, n, fft.as_ref(), &mut lane, &mut scratch);
    }
    if params.interlaced {
        let (g1, g2) = grids.split_at_mut(1);
        let g1 = &mut g1[0];
        let g2 = &g2[0];
        for qx in 0..n {
            let sx = signed_wave(qx, n);
            for qy in 0..n {
                let sy = signed_wave(qy, n);
                for qz in 0..n {
                    let sz = signed_wave(qz, n);
                    let phase = PI * (sx + sy + sz) / nf;
                    // + half-cell paint ⇒ δ̃₂ = δ̃ e^{-i k·Δ}; combine with e^{+i k·Δ}.
                    let rot = Complex::new(phase.cos(), phase.sin());
                    let i = qx * n2 + qy * n + qz;
                    g1[i] = (g1[i] + g2[i] * rot) * 0.5;
                }
            }
        }
    }
    let grid = &grids[0];

    // 4. Radial binning of P(k_h) = (V / N_g^6) |Δ[h]|^2 / W_CIC(h)^2.
    let edges = radial_bin_edges(box_mpc, params)?;
    let k_fund = edges[0];
    let k_nyq = PI * nf / box_mpc;
    let n_bins = edges.len() - 1;
    let k_hi = edges[n_bins];

    let inv_w1: Vec<f64> = (0..n)
        .map(|q| {
            if params.deconvolve_cic {
                let s = sinc(PI * signed_wave(q, n) / nf);
                (s * s * s * s).recip()
            } else {
                1.0
            }
        })
        .collect();
    let k1: Vec<f64> = (0..n).map(|q| signed_wave(q, n) * k_fund).collect();
    let norm_p = vol_mpc / ((n3 as f64) * (n3 as f64));
    let ln_lo = k_fund.ln();
    let inv_dk = if k_hi > k_fund {
        (n_bins as f64) / (k_hi - k_fund)
    } else {
        0.0
    };
    let inv_dln = if k_hi > k_fund {
        (n_bins as f64) / (k_hi.ln() - ln_lo)
    } else {
        0.0
    };

    let mut counts = vec![0u64; n_bins];
    let mut k_sum = vec![0.0_f64; n_bins];
    let mut p_sum = vec![0.0_f64; n_bins];
    // Include tiny relative tolerance at endpoints so exact k_fund / k_nyq modes are not dropped.
    let k_lo_tol = k_fund * (1.0 - 1.0e-12);
    let k_hi_tol = k_hi * (1.0 + 1.0e-12);

    for qx in 0..n {
        let kx2 = k1[qx] * k1[qx];
        let wx = inv_w1[qx];
        let bx = qx * n2;
        for qy in 0..n {
            let kxy2 = kx2 + k1[qy] * k1[qy];
            let wxy = wx * inv_w1[qy];
            let bxy = bx + qy * n;
            let z_start = usize::from(qx == 0 && qy == 0);
            for qz in z_start..n {
                let k = (kxy2 + k1[qz] * k1[qz]).sqrt();
                if k < k_lo_tol || k > k_hi_tol {
                    continue;
                }
                let raw_b = match params.spacing {
                    BinSpacing::Linear => ((k - k_fund) * inv_dk).floor() as isize,
                    BinSpacing::Log => ((k.ln() - ln_lo) * inv_dln).floor() as isize,
                };
                let b = raw_b.clamp(0, (n_bins - 1) as isize) as usize;
                let c = grid[bxy + qz];
                let p_mode = norm_p * (c.re * c.re + c.im * c.im) * wxy * inv_w1[qz];
                counts[b] += 1;
                k_sum[b] += k;
                p_sum[b] += p_mode;
            }
        }
    }

    let mut bins = Vec::with_capacity(n_bins);
    for b in 0..n_bins {
        let k_min = norm_zero(edges[b]);
        let k_max = norm_zero(edges[b + 1]);
        let cnt = counts[b];
        if cnt > 0 {
            let inv_c = (cnt as f64).recip();
            let p_raw = norm_zero(p_sum[b] * inv_c);
            let p_sub = norm_zero(p_raw - shot_noise_mpc3);
            bins.push(PowerSpectrumBin {
                k_min_mpc_inv: k_min,
                k_max_mpc_inv: k_max,
                k_mean_mpc_inv: norm_zero(k_sum[b] * inv_c),
                mode_count: cnt,
                power_raw_mpc3: Some(p_raw),
                power_shot_subtracted_mpc3: Some(p_sub),
            });
        } else {
            let mid = match params.spacing {
                BinSpacing::Linear => 0.5 * (k_min + k_max),
                BinSpacing::Log => (k_min * k_max).sqrt(),
            };
            bins.push(PowerSpectrumBin {
                k_min_mpc_inv: k_min,
                k_max_mpc_inv: k_max,
                k_mean_mpc_inv: norm_zero(mid),
                mode_count: 0,
                power_raw_mpc3: None,
                power_shot_subtracted_mpc3: None,
            });
        }
    }

    let a = payload.state.scale_factor.get();
    PowerSpectrumV1::seal(PowerSpectrumPayloadV1 {
        universe_name: payload.metadata.universe_name.clone(),
        config_sha256: payload.metadata.config_sha256.clone(),
        snapshot_payload_sha256: snapshot_payload_sha256.to_owned(),
        step: payload.state.step.get(),
        scale_factor: a,
        redshift: norm_zero(a.recip() - 1.0),
        box_size_mpc: norm_zero(box_mpc),
        model_kind: ModelKind::EmpiricalFit,
        params: params.clone(),
        total_particles,
        active_particles,
        k_fundamental_mpc_inv: norm_zero(k_fund),
        k_nyquist_mpc_inv: norm_zero(k_nyq),
        shot_noise_mpc3,
        cic_rms_overdensity: cic_rms,
        bins,
    })
}
