//! Procedural visual-asset system (Stage C, directive §10), following the
//! `.werkkzeug3` generation philosophy: assets are stored as compact
//! generation instructions (key + parameters), generated deterministically
//! on the CPU on demand, and cached. (`.kkrieger` generated assets on the
//! CPU and rendered with DirectX hardware; we adopt its *generation*
//! philosophy and render with our own CPU rasterizer.)
//!
//! Scientific guardrail: a visual asset may only be generated when the
//! corresponding observation record and supporting properties exist. The
//! asset *visualizes* the record — it never creates scientific state and
//! never implies physics the engine has not calculated. Particles are
//! matter/density markers, never simulated stars.

use std::collections::HashMap;

use crate::catalog::RecordRef;

/// What kind of procedural visual a key names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AssetKind {
    /// Soft-disc matter/density marker for a particle or unresolved record.
    PointSprite,
    /// Diamond billboard for a FoF halo (sized from real halo properties).
    HaloBillboard,
    /// Galaxy appearance (only from real galaxy-record properties).
    GalaxySprite,
}

/// Deterministic cache key: (record, kind, parameter fingerprint).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct AssetKey {
    /// Source observation record (provenance is part of identity).
    pub record: RecordRef,
    /// Asset kind.
    pub kind: AssetKind,
    /// Fingerprint of the generation parameters (bit-cast f64s, stable).
    pub params_fingerprint: u64,
}

/// One generated asset with its provenance.
#[derive(Debug, Clone, PartialEq)]
pub struct GeneratedAsset {
    /// Cache key.
    pub key: AssetKey,
    /// Model provenance of the source record
    /// (`directly_calculated` / `model_derived` / `statistically_synthesized`).
    pub provenance: &'static str,
    /// Square RGBA sprite (edge × edge × 4 bytes), CPU-generated.
    pub rgba: Vec<u8>,
    /// Sprite edge length in pixels.
    pub edge_px: u32,
}

/// Deterministic procedural asset cache (generation results are reused;
/// nothing is generated twice for the same key).
#[derive(Debug, Default)]
pub struct AssetCache {
    assets: HashMap<AssetKey, GeneratedAsset>,
    pub(crate) generated_count: u64,
    pub(crate) cache_hits: u64,
}

impl AssetCache {
    /// Empty cache.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of assets generated (diagnostics).
    #[must_use]
    pub fn generated_count(&self) -> u64 {
        self.generated_count
    }

    /// Number of cache hits (diagnostics).
    #[must_use]
    pub fn cache_hits(&self) -> u64 {
        self.cache_hits
    }

    /// Returns the asset for `key`, generating it deterministically on
    /// first request.
    pub fn get_or_generate(
        &mut self,
        key: &AssetKey,
        generate: impl FnOnce() -> GeneratedAsset,
    ) -> &GeneratedAsset {
        if self.assets.contains_key(key) {
            self.cache_hits += 1;
        } else {
            let asset = generate();
            debug_assert_eq!(&asset.key, key);
            self.generated_count += 1;
            self.assets.insert(key.clone(), asset);
        }
        &self.assets[key]
    }
}

/// Stable parameter fingerprint (bit-cast f64s in order).
#[must_use]
pub fn fingerprint_params(params: &[f64]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for p in params {
        for b in p.to_bits().to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// Generates a soft-disc matter/density marker (radial falloff) — a visual
/// marker for simulated matter elements, **not** a star.
#[must_use]
pub fn generate_point_sprite(
    record: RecordRef,
    edge_px: u32,
    rgba_core: [u8; 4],
) -> GeneratedAsset {
    let n = edge_px.max(1);
    let mut rgba = vec![0_u8; (n * n * 4) as usize];
    let c = f64::from(n) / 2.0;
    for y in 0..n {
        for x in 0..n {
            let dx = f64::from(x) + 0.5 - c;
            let dy = f64::from(y) + 0.5 - c;
            let r2 = (dx * dx + dy * dy) / (c * c);
            let falloff = (1.0 - r2).clamp(0.0, 1.0);
            let a = (f64::from(rgba_core[3]) * falloff * falloff) as u8;
            let i = ((y * n + x) * 4) as usize;
            rgba[i] = rgba_core[0];
            rgba[i + 1] = rgba_core[1];
            rgba[i + 2] = rgba_core[2];
            rgba[i + 3] = a;
        }
    }
    GeneratedAsset {
        key: AssetKey {
            record,
            kind: AssetKind::PointSprite,
            params_fingerprint: fingerprint_params(&[f64::from(edge_px), f64::from(rgba_core[0])]),
        },
        provenance: "directly_calculated",
        rgba,
        edge_px: n,
    }
}
