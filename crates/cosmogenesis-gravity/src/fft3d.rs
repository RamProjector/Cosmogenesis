//! Reusable 3D cubic complex-to-complex FFT wrapper built on [`rustfft`].
//!
//! # Convention
//!
//! Grid entries are stored in row-major (`C`) order:
//! `index(ix, iy, iz) = (ix * n + iy) * n + iz` with `z` contiguous.
//!
//! - [`Fft3dPlan::forward`] computes the unnormalized forward DFT:
//!   `F[hx, hy, hz] = Σ_{x,y,z} f[x, y, z] · exp(-2π i (hx·x + hy·y + hz·z) / n)`.
//! - [`Fft3dPlan::inverse`] computes the unnormalized inverse DFT:
//!   `f[x, y, z] = Σ_{hx,hy,hz} F[hx, hy, hz] · exp(+2π i (hx·x + hy·y + hz·z) / n)`.
//!
//! Callers apply any desired `1 / n³` normalization explicitly. Plans are safe
//! to share and deterministic on a fixed CPU/toolchain.

use std::sync::Arc;

use rustfft::{Fft, FftPlanner, num_complex::Complex};

use crate::GravityError;

/// Maximum permitted mesh dimension per axis (`256³ × 16 B = 256 MiB` per
/// complex grid) to guard against accidental runaway allocation.
pub const MAX_FFT_GRID_N: usize = 256;

/// Reusable scratch buffers for [`Fft3dPlan`] transforms.
#[derive(Debug, Default)]
pub struct Fft3dScratch {
    lane: Vec<Complex<f64>>,
    fft_scratch: Vec<Complex<f64>>,
}

/// Pre-planned 3D cubic (`n × n × n`) FFT wrapper over `rustfft`.
pub struct Fft3dPlan {
    n: usize,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
    scratch_len: usize,
}

impl std::fmt::Debug for Fft3dPlan {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Fft3dPlan")
            .field("n", &self.n)
            .field("scratch_len", &self.scratch_len)
            .finish()
    }
}

impl Fft3dPlan {
    /// Constructs a forward and inverse 3D FFT plan for an `n × n × n` grid.
    ///
    /// Requires `n >= 2` and `n <= MAX_FFT_GRID_N`.
    pub fn new(n: usize) -> Result<Self, GravityError> {
        if !(2..=MAX_FFT_GRID_N).contains(&n) {
            return Err(GravityError::InvalidMeshParams(format!(
                "FFT grid size n must be in 2..={MAX_FFT_GRID_N}, got {n}"
            )));
        }
        let mut planner = FftPlanner::<f64>::new();
        let forward = planner.plan_fft_forward(n);
        let inverse = planner.plan_fft_inverse(n);
        let scratch_len = forward
            .get_inplace_scratch_len()
            .max(inverse.get_inplace_scratch_len());
        Ok(Self {
            n,
            forward,
            inverse,
            scratch_len,
        })
    }

    /// Grid side length `n`.
    #[inline]
    #[must_use]
    pub fn n(&self) -> usize {
        self.n
    }

    /// Total number of grid cells `n³`.
    #[inline]
    #[must_use]
    pub fn total_cells(&self) -> usize {
        self.n * self.n * self.n
    }

    /// Allocates matching scratch buffers for this plan.
    #[must_use]
    pub fn make_scratch(&self) -> Fft3dScratch {
        Fft3dScratch {
            lane: vec![Complex::new(0.0, 0.0); self.n],
            fft_scratch: vec![Complex::new(0.0, 0.0); self.scratch_len],
        }
    }

    /// Computes the signed integer wave index `h ∈ [-n/2 + 1, n/2]` (with
    /// Nyquist mapped to `+n/2` for even `n`) for DFT bin `q ∈ 0..n`.
    #[inline]
    #[must_use]
    pub fn signed_wave_index(q: usize, n: usize) -> i64 {
        if q <= n / 2 {
            q as i64
        } else {
            q as i64 - n as i64
        }
    }

    /// Executes an in-place unnormalized forward 3D DFT on `grid` (length `n³`).
    pub fn forward(&self, grid: &mut [Complex<f64>], scratch: &mut Fft3dScratch) {
        self.run_axis_transforms(grid, scratch, self.forward.as_ref());
    }

    /// Executes an in-place unnormalized inverse 3D DFT on `grid` (length `n³`).
    pub fn inverse(&self, grid: &mut [Complex<f64>], scratch: &mut Fft3dScratch) {
        self.run_axis_transforms(grid, scratch, self.inverse.as_ref());
    }

    fn run_axis_transforms(
        &self,
        grid: &mut [Complex<f64>],
        scratch: &mut Fft3dScratch,
        fft: &dyn Fft<f64>,
    ) {
        let n = self.n;
        let n2 = n * n;
        let n3 = n2 * n;
        debug_assert_eq!(grid.len(), n3);

        if scratch.lane.len() < n {
            scratch.lane.resize(n, Complex::new(0.0, 0.0));
        }
        if scratch.fft_scratch.len() < self.scratch_len {
            scratch
                .fft_scratch
                .resize(self.scratch_len, Complex::new(0.0, 0.0));
        }
        let lane = &mut scratch.lane[..n];
        let fft_buf = &mut scratch.fft_scratch[..self.scratch_len];

        // 1. Transform along z (contiguous).
        for row in grid.chunks_exact_mut(n) {
            fft.process_with_scratch(row, fft_buf);
        }

        // 2. Transform along y (stride n).
        for ix in 0..n {
            let base_x = ix * n2;
            for iz in 0..n {
                let mut idx = base_x + iz;
                for slot in lane.iter_mut() {
                    *slot = grid[idx];
                    idx += n;
                }
                fft.process_with_scratch(lane, fft_buf);
                let mut idx = base_x + iz;
                for val in lane.iter() {
                    grid[idx] = *val;
                    idx += n;
                }
            }
        }

        // 3. Transform along x (stride n²).
        for iy in 0..n {
            let base_y = iy * n;
            for iz in 0..n {
                let mut idx = base_y + iz;
                for slot in lane.iter_mut() {
                    *slot = grid[idx];
                    idx += n2;
                }
                fft.process_with_scratch(lane, fft_buf);
                let mut idx = base_y + iz;
                for val in lane.iter() {
                    grid[idx] = *val;
                    idx += n2;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fft3d_round_trip_recovers_input_to_machine_precision() {
        let n = 8;
        let plan = Fft3dPlan::new(n).unwrap();
        let mut scratch = plan.make_scratch();
        let orig: Vec<Complex<f64>> = (0..n * n * n)
            .map(|i| {
                let x = (i as f64) * 0.137;
                Complex::new(x.sin(), (0.7 * x).cos())
            })
            .collect();
        let mut buf = orig.clone();
        plan.forward(&mut buf, &mut scratch);
        plan.inverse(&mut buf, &mut scratch);
        let inv_n3 = (plan.total_cells() as f64).recip();
        let mut max_err = 0.0_f64;
        for (a, b) in orig.iter().zip(buf.iter()) {
            let diff = (*a - *b * inv_n3).norm();
            if diff > max_err {
                max_err = diff;
            }
        }
        assert!(max_err < 1.0e-14, "max_err = {max_err}");
    }
}
