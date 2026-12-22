//! Deterministic, seekable, serializable ChaCha20 PRNG wrapper.
//!
//! # Reproducibility Guarantees
//!
//! - Backed by `rand_chacha::ChaCha20Rng` (20-round ChaCha counter-mode CSPRNG
//!   with 256-bit key, 64-bit stream ID, and 68-bit 32-bit-word offset).
//! - OS entropy is **never** queried; every stream starts from an explicit
//!   caller-supplied seed or restored [`RngStateV1`].
//! - **Zero hidden buffered state:** [`DeterministicRng::standard_normal_pair`]
//!   returns both outputs of a Box–Muller pair directly instead of caching a
//!   spare draw, so [`DeterministicRng::to_state`] → [`DeterministicRng::from_state`]
//!   preserves the exact bit-level continuation stream at *any* point without
//!   extra side-channel fields.
//! - **Distribution stability:** Standard-normal draws use our explicit
//!   open-`(0, 1)` uniform mapping and Box–Muller transform rather than
//!   `rand_distr`, shielding particle realizations from internal Ziggurat
//!   table changes across external crate releases.

use core::f64::consts::TAU;

use cosmogenesis_storage::RngStateV1;
use rand_chacha::{
    ChaCha20Rng,
    rand_core::{Rng, SeedableRng},
};

use crate::InitialConditionError;

/// Exclusive upper bound on `ChaCha20Rng`'s 68-bit 32-bit-word offset
/// (`2^64` 16-word blocks = `2^68` words = `1 ZiB`).
pub const CHACHA20_MAX_WORD_POS_EXCLUSIVE: u128 = 1u128 << 68;

/// Scaling factor `2^-52` mapping 52-bit integers plus `0.5` exactly into `(0, 1)`.
///
/// Using 52 bits (`u64 >> 12`) ensures `(k as f64) + 0.5` is exact in IEEE-754
/// `f64` for every `k ∈ [0, 2^52 - 1]` (unlike 53 bits, where `(2^53 - 1) + 0.5`
/// rounds up to `2^53` and yields `1.0`). Outputs span `[2^-53, 1 - 2^-53]`
/// with exact `u ↔ 1 - u` symmetry and zero rounding error.
const INV_2_POW_52: f64 = f64::EPSILON; // exact 2^-52 = 2.220446049250313e-16

/// Maps an arbitrary `u64` uniformly and without rounding into `[2^-53, 1 - 2^-53] ⊂ (0, 1)`.
#[inline]
fn map_u64_to_open01(raw: u64) -> f64 {
    let upper52 = raw >> 12;
    ((upper52 as f64) + 0.5) * INV_2_POW_52
}

/// Deterministic ChaCha20 PRNG with lossless [`RngStateV1`] round-trip.
#[derive(Debug, Clone)]
pub struct DeterministicRng {
    inner: ChaCha20Rng,
    seed_u64: Option<u64>,
}

impl DeterministicRng {
    /// Creates a new stream from an explicit 64-bit `seed` and 64-bit `stream`
    /// identifier (at `word_pos = 0`).
    #[must_use]
    pub fn from_seed_u64(seed: u64, stream: u64) -> Self {
        let mut inner = ChaCha20Rng::seed_from_u64(seed);
        inner.set_stream(stream);
        Self {
            inner,
            seed_u64: Some(seed),
        }
    }

    /// Creates a new stream directly from a 32-byte key, `stream`, and
    /// `word_pos` (`< 2^68`).
    pub fn from_raw_parts(
        seed: [u8; 32],
        stream: u64,
        word_pos: u128,
        seed_u64: Option<u64>,
    ) -> Result<Self, InitialConditionError> {
        if word_pos >= CHACHA20_MAX_WORD_POS_EXCLUSIVE {
            return Err(InitialConditionError::InvalidRngState(format!(
                "chacha20 word_pos {word_pos} exceeds 68-bit period (< 2^68)"
            )));
        }
        let mut inner = ChaCha20Rng::from_seed(seed);
        inner.set_stream(stream);
        inner.set_word_pos(word_pos);
        Ok(Self { inner, seed_u64 })
    }

    /// Restores a [`DeterministicRng`] from a serialized [`RngStateV1`].
    ///
    /// Rejects malformed encodings and `word_pos >= 2^68` rather than silently
    /// discarding the upper 60 bits.
    pub fn from_state(state: &RngStateV1) -> Result<Self, InitialConditionError> {
        let (seed, stream, word_pos) = state
            .to_chacha20_parts()
            .map_err(|e| InitialConditionError::InvalidRngState(e.to_string()))?;
        let seed_u64 = match state {
            RngStateV1::ChaCha20 { seed_u64, .. } => *seed_u64,
        };
        Self::from_raw_parts(seed, stream, word_pos, seed_u64)
    }

    /// Captures the exact portable [`RngStateV1`] needed to resume identically.
    #[must_use]
    pub fn to_state(&self) -> RngStateV1 {
        RngStateV1::chacha20(
            self.inner.get_seed(),
            self.inner.get_stream(),
            self.inner.get_word_pos(),
            self.seed_u64,
        )
    }

    /// Returns the next deterministic `u32`.
    #[inline]
    pub fn next_u32(&mut self) -> u32 {
        self.inner.next_u32()
    }

    /// Returns the next deterministic `u64`.
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.inner.next_u64()
    }

    /// Returns a uniform `f64` strictly inside the open interval `(0, 1)`
    /// (`((u64 >> 12) + 0.5) * 2^-52 ∈ [2^-53, 1 - 2^-53]`), exact for every
    /// `u64` input so `ln(u)` is always finite and `u < 1.0` holds strictly.
    #[inline]
    pub fn uniform_open01(&mut self) -> f64 {
        map_u64_to_open01(self.next_u64())
    }

    /// Draws an independent pair of standard normal variates `(z0, z1) ~ N(0, 1)`
    /// using the exact Box–Muller transform (consumes exactly two `u64` draws,
    /// i.e., four 32-bit ChaCha20 words, with zero rejection and no cache).
    #[inline]
    pub fn standard_normal_pair(&mut self) -> (f64, f64) {
        let u1 = self.uniform_open01();
        let u2 = self.uniform_open01();
        let r = (-2.0 * u1.ln()).sqrt();
        let (s, c) = (TAU * u2).sin_cos();
        (r * c, r * s)
    }

    /// Current 68-bit 32-bit-word offset within the stream.
    #[inline]
    #[must_use]
    pub fn word_pos(&self) -> u128 {
        self.inner.get_word_pos()
    }

    /// Current 64-bit stream identifier.
    #[inline]
    #[must_use]
    pub fn stream(&self) -> u64 {
        self.inner.get_stream()
    }

    /// The explicit 64-bit seed this stream was created from, when known.
    #[must_use]
    pub fn seed_u64(&self) -> Option<u64> {
        self.seed_u64
    }
}

/// Deterministic, mode-keyed standard-normal pair (Stage D Part III §8).
///
/// The draw depends only on `(base_seed, stream, h)` — never on the
/// sampling order or grid size — so two realizations on different grids
/// share identical Fourier amplitudes and phases for every common
/// wavevector `h`. Each mode remains an independent Gaussian draw with the
/// same variance (the statistical model is unchanged); only the coupling
/// between a mode and its position in the sampling sequence is removed.
#[must_use]
pub fn mode_keyed_normal_pair(base_seed: u64, stream: u64, h: (i64, i64, i64)) -> (f64, f64) {
    // splitmix64-style mixing over the key material.
    let mut z = base_seed
        .wrapping_add(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(stream.wrapping_mul(0xBF58_476D_1CE4_E5B9));
    for part in [h.0 as u64, h.1 as u64, h.2 as u64] {
        z = z.wrapping_add(part.wrapping_mul(0x94D0_49BB_1331_11EB));
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
    }
    let mut rng = DeterministicRng::from_seed_u64(z, 0);
    rng.standard_normal_pair()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn open01_mapping_is_exact_symmetric_and_strictly_open() {
        assert_eq!(INV_2_POW_52.to_bits(), 2.0_f64.powi(-52).to_bits());
        let lo = map_u64_to_open01(0);
        let hi = map_u64_to_open01(u64::MAX);
        assert_eq!(lo, 2.0_f64.powi(-53));
        assert_eq!(hi, 1.0 - 2.0_f64.powi(-53));
        assert!(lo > 0.0 && hi < 1.0);
        assert_eq!(lo + hi, 1.0);
        let mid_lo = map_u64_to_open01((1u64 << 63) - 1);
        let mid_hi = map_u64_to_open01(1u64 << 63);
        assert_eq!(mid_lo + mid_hi, 1.0);
        assert!(mid_lo < 0.5 && mid_hi > 0.5);

        let mut rng = DeterministicRng::from_seed_u64(12345, 0);
        for _ in 0..1_000 {
            let u = rng.uniform_open01();
            assert!(u > 0.0 && u < 1.0 && u.is_finite());
        }
    }

    #[test]
    fn rejects_word_pos_at_or_above_2_pow_68() {
        let state = RngStateV1::chacha20([1u8; 32], 0, 1u128 << 68, None);
        assert!(matches!(
            DeterministicRng::from_state(&state),
            Err(InitialConditionError::InvalidRngState(_))
        ));
    }

    #[test]
    fn box_muller_advances_word_pos_by_four_and_is_finite() {
        let mut rng = DeterministicRng::from_seed_u64(99, 7);
        let (z0, z1) = rng.standard_normal_pair();
        assert!(z0.is_finite() && z1.is_finite());
        assert_eq!(rng.word_pos(), 4);
    }
}
