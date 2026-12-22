//! CPU software rasterizer (Stage C): a pure-software pixel pipeline with
//! **no GPU or graphics-API dependency** (no wgpu/WebGPU/Vulkan/DirectX/
//! Metal/OpenGL/CUDA). Every pixel is computed by this crate on the CPU into
//! an RGBA8 framebuffer with a float depth buffer.
//!
//! CPU-generated pixels vs hardware presentation: this module *computes*
//! pixels. Presentation paths (PNG capture; a thin canvas-2D frontend that
//! blits the finished buffer) may involve an OS compositor that uses
//! hardware for final display — that is presentation of already-rendered
//! pixels, never rendering. The distinction is documented in
//! `docs/RESEARCH.md` §3.
//!
//! Projection math is f64 and rides the existing floating-origin
//! [`WorldPosition`] + [`ViewTransform`] (large-coordinate stable). The
//! deterministic SVG renderer remains the reference/regression backend;
//! this module is the interactive CPU backend.

use crate::catalog::{Geometry, ObservationCatalog};
use crate::lod::ObservationLevel;
use crate::position::WorldPosition;
use crate::transform::ViewTransform;

/// Background/void color (near-black deep space, deterministic).
pub const VOID_RGBA: [u8; 4] = [6, 8, 16, 255];

/// Minimum splat radius in pixels for sub-pixel records (matches the SVG
/// backend's `MIN_R_PX` policy).
pub const MIN_RADIUS_PX: f64 = 0.5;

/// RGBA8 + depth framebuffer produced entirely on the CPU.
///
/// `depth` stores view-space forward depth in meters (`+∞` = untouched);
/// smaller values are nearer and win the depth test. Depth is `f64` so that
/// cosmic-scale coordinates (~1e23 m) keep correct ordering.
#[derive(Debug, Clone, PartialEq)]
pub struct Framebuffer {
    width: usize,
    height: usize,
    rgba: Vec<u8>,
    depth: Vec<f64>,
    pick: Vec<u32>,
    /// Marker-center claim state per pixel: radius (px) of the winning
    /// claimant (`-1.0` = unclaimed). See [`Framebuffer::claim_center_pick`].
    pick_claim_r: Vec<f64>,
    /// View depth (m) of the winning center claimant.
    pick_claim_z: Vec<f64>,
}

impl Framebuffer {
    /// Allocates a framebuffer (cleared to [`VOID_RGBA`], depth `+∞`).
    #[must_use]
    pub fn new(width: usize, height: usize) -> Self {
        let mut fb = Self {
            width,
            height,
            rgba: vec![0; width.saturating_mul(height).saturating_mul(4)],
            depth: vec![f64::INFINITY; width.saturating_mul(height)],
            pick: vec![0; width.saturating_mul(height)],
            pick_claim_r: vec![-1.0; width.saturating_mul(height)],
            pick_claim_z: vec![f64::INFINITY; width.saturating_mul(height)],
        };
        fb.clear(VOID_RGBA);
        fb
    }

    /// Ensures framebuffer storage has the requested dimensions, retaining
    /// allocations when possible. Resizing does not clear; call [`Self::clear`]
    /// or use [`render_catalog_cpu`], which owns the fresh-frame clear.
    pub fn resize(&mut self, width: usize, height: usize) {
        if self.width == width && self.height == height { return; }
        let pixels = width.saturating_mul(height);
        self.rgba.resize(pixels.saturating_mul(4), 0);
        self.depth.resize(pixels, f64::INFINITY);
        self.pick.resize(pixels, 0);
        self.pick_claim_r.resize(pixels, -1.0);
        self.pick_claim_z.resize(pixels, f64::INFINITY);
        self.width = width;
        self.height = height;
    }

    /// Width in pixels.
    #[must_use]
    pub const fn width(&self) -> usize {
        self.width
    }

    /// Height in pixels.
    #[must_use]
    pub const fn height(&self) -> usize {
        self.height
    }

    /// Raw RGBA8 pixels (`width * height * 4` bytes, row-major).
    #[must_use]
    pub fn pixels(&self) -> &[u8] {
        &self.rgba
    }

    /// Raw depth plane (`width * height` f64, row-major).
    #[must_use]
    pub fn depth(&self) -> &[f64] {
        &self.depth
    }

    /// Logical bytes currently used by all framebuffer planes.
    ///
    /// The buffer contains RGBA8 (4 B/px), f64 depth (8 B/px), u32 picks
    /// (4 B/px), f64 center-claim radius (8 B/px), and f64 center-claim
    /// depth (8 B/px): **32 B/pixel**. This excludes allocator metadata and
    /// per-frame primitive preparation storage.
    #[must_use]
    pub fn logical_memory_bytes(&self) -> usize {
        self.rgba.len()
            + self.depth.len() * std::mem::size_of::<f64>()
            + self.pick.len() * std::mem::size_of::<u32>()
            + self.pick_claim_r.len() * std::mem::size_of::<f64>()
            + self.pick_claim_z.len() * std::mem::size_of::<f64>()
    }

    /// Allocated capacity bytes across framebuffer planes. This may exceed
    /// logical use after a resize to a smaller viewport because capacities are
    /// retained for reuse.
    #[must_use]
    pub fn allocated_memory_bytes(&self) -> usize {
        self.rgba.capacity()
            + self.depth.capacity() * std::mem::size_of::<f64>()
            + self.pick.capacity() * std::mem::size_of::<u32>()
            + self.pick_claim_r.capacity() * std::mem::size_of::<f64>()
            + self.pick_claim_z.capacity() * std::mem::size_of::<f64>()
    }

    /// Clears color and depth.
    pub fn clear(&mut self, rgba: [u8; 4]) {
        for px in self.rgba.chunks_exact_mut(4) {
            px.copy_from_slice(&rgba);
        }
        self.depth.fill(f64::INFINITY);
        self.pick.fill(0);
        self.pick_claim_r.fill(-1.0);
        self.pick_claim_z.fill(f64::INFINITY);
    }

    /// Object index (1-based; 0 = none) covering pixel `(x, y)` in the last
    /// render — the exact object a click would select.
    #[must_use]
    pub fn pick_at(&self, x: usize, y: usize) -> Option<u32> {
        if x >= self.width || y >= self.height {
            return None;
        }
        Some(self.pick[y * self.width + x])
    }

    /// Claims the pixel(s) nearest the continuous marker center `(x, y)`
    /// (within half a pixel) for object `pick_id` at depth `z` with marker
    /// radius `radius_px` — the exact-identity pick layer. Contested pixels
    /// resolve to the ENCLOSING (larger-radius) marker so clicking an
    /// object's projected center selects that object even when a smaller
    /// foreground splat shares the pixel; equal radii resolve to the nearer
    /// depth. Color and depth are untouched (visuals identical; picking
    /// semantics only).
    pub fn claim_center_pick(&mut self, x: f64, y: f64, z: f64, radius_px: f64, pick_id: u32) {
        if pick_id == 0 || !x.is_finite() || !y.is_finite() {
            return;
        }
        if x < 0.0 || y < 0.0 || x >= self.width as f64 || y >= self.height as f64 {
            return;
        }
        let px0 = (x - 0.5).floor().max(0.0) as usize;
        let px1 = (x + 0.5).ceil().min((self.width.saturating_sub(1)) as f64) as usize;
        let py0 = (y - 0.5).floor().max(0.0) as usize;
        let py1 = (y + 0.5).ceil().min((self.height.saturating_sub(1)) as f64) as usize;
        for py in py0..=py1 {
            for px in px0..=px1 {
                let dx = px as f64 + 0.5 - x;
                let dy = py as f64 + 0.5 - y;
                if dx.abs() <= 0.5 && dy.abs() <= 0.5 {
                    let idx = py * self.width + px;
                    let better = radius_px > self.pick_claim_r[idx] + 1.0e-9
                        || ((radius_px - self.pick_claim_r[idx]).abs() <= 1.0e-9
                            && z < self.pick_claim_z[idx]);
                    if better {
                        self.pick_claim_r[idx] = radius_px;
                        self.pick_claim_z[idx] = z;
                        self.pick[idx] = pick_id;
                    }
                }
            }
        }
    }

    /// Reads one pixel's RGBA (bounds-checked).
    #[must_use]
    pub fn pixel(&self, x: usize, y: usize) -> Option<[u8; 4]> {
        if x >= self.width || y >= self.height {
            return None;
        }
        let i = (y * self.width + x) * 4;
        Some([
            self.rgba[i],
            self.rgba[i + 1],
            self.rgba[i + 2],
            self.rgba[i + 3],
        ])
    }

    #[inline]
    fn test_and_write_pick(
        &mut self,
        x: usize,
        y: usize,
        z: f64,
        rgba: [u8; 4],
        pick_id: u32,
    ) -> bool {
        let idx = y * self.width + x;
        if z < self.depth[idx] {
            self.depth[idx] = z;
            let i = idx * 4;
            self.rgba[i..i + 4].copy_from_slice(&rgba);
            // The center-claim layer owns pick identity at a marker's center
            // pixel; ordinary splats only claim unclaimed pixels.
            if pick_id != 0 && self.pick_claim_r[idx] < 0.0 {
                self.pick[idx] = pick_id;
            }
            true
        } else {
            false
        }
    }

    /// Splats one point-sprite disc at pixel `(x, y)` with view depth `z`
    /// (meters, smaller = nearer). Returns `true` when ≥1 pixel was written.
    pub fn splat_point(&mut self, x: f64, y: f64, z: f64, radius_px: f64, rgba: [u8; 4]) -> bool {
        self.splat_point_pick(x, y, z, radius_px, rgba, 0)
    }

    /// [`Self::splat_point`] with a pick id (object index + 1) stamped on
    /// every pixel the splat wins.
    pub fn splat_point_pick(
        &mut self,
        x: f64,
        y: f64,
        z: f64,
        radius_px: f64,
        rgba: [u8; 4],
        pick_id: u32,
    ) -> bool {
        let r = radius_px.max(MIN_RADIUS_PX);
        let x0 = (x - r).floor().max(0.0) as usize;
        let x1 = (x + r).ceil().min((self.width.saturating_sub(1)) as f64) as usize;
        let y0 = (y - r).floor().max(0.0) as usize;
        let y1 = (y + r).ceil().min((self.height.saturating_sub(1)) as f64) as usize;
        if x >= self.width as f64 || y >= self.height as f64 || x < 0.0 || y < 0.0 {
            return false;
        }
        let r2 = r * r + 0.25;
        let mut wrote = false;
        for py in y0..=y1 {
            for px in x0..=x1 {
                let dx = px as f64 + 0.5 - x;
                let dy = py as f64 + 0.5 - y;
                if dx * dx + dy * dy <= r2 {
                    wrote |= self.test_and_write_pick(px, py, z, rgba, pick_id);
                }
            }
        }
        wrote
    }

    /// Draws a depth-tested 2D screen-space segment with linearly
    /// interpolated depth (DDA). Endpoints are `[x_px, y_px, z_m]`.
    pub fn draw_line_3d(&mut self, p0: [f64; 3], p1: [f64; 3], rgba: [u8; 4]) {
        self.draw_line_3d_pick(p0, p1, rgba, 0);
    }

    /// [`Self::draw_line_3d`] with a pick id.
    pub fn draw_line_3d_pick(&mut self, p0: [f64; 3], p1: [f64; 3], rgba: [u8; 4], pick_id: u32) {
        // Clip the segment to the viewport before stepping (an endpoint near
        // the camera plane can project to enormous pixel coordinates; an
        // unclipped DDA would iterate ~1e20 times).
        let Some((p0, p1)) = clip_segment_2d(
            p0,
            p1,
            -1.0,
            self.width as f64 + 1.0,
            -1.0,
            self.height as f64 + 1.0,
        ) else {
            return;
        };
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let steps = dx.abs().max(dy.abs()).ceil().clamp(1.0, 1.0e6) as usize;
        for s in 0..=steps {
            let t = s as f64 / steps as f64;
            let x = p0[0] + dx * t;
            let y = p0[1] + dy * t;
            let z = p0[2] + (p1[2] - p0[2]) * t;
            let xi = x.round() as isize;
            let yi = y.round() as isize;
            if xi >= 0 && yi >= 0 && (xi as usize) < self.width && (yi as usize) < self.height {
                self.test_and_write_pick(xi as usize, yi as usize, z, rgba, pick_id);
            }
        }
    }

    /// Rasterizes a lit analytic sphere in camera space with exact ray/sphere
    /// intersections. `center` is `[x_right_m, y_up_m, z_forward_m]` and each
    /// pixel ray is `[rx, ry, 1]`; only the projected bounding rectangle is
    /// visited. Depth and pick IDs are written through the same planes as all
    /// other primitives.
    pub fn ray_sphere_pick(
        &mut self,
        center: [f64; 3],
        radius_m: f64,
        focal_px: f64,
        near_m: f64,
        far_m: f64,
        rgba: [u8; 4],
        pick_id: u32,
    ) -> bool {
        let [cx, cy, cz] = center;
        if self.width == 0 || self.height == 0
            || !(radius_m > 0.0 && focal_px.is_finite() && focal_px > 0.0)
            || !center.iter().all(|v| v.is_finite())
            || cz + radius_m < near_m
            || cz - radius_m > far_m
        {
            return false;
        }
        let (left_px, right_px, top_px, bottom_px) = if cz > radius_m {
            // Exact tangent bounds for the projected sphere (independent x/y
            // extrema), not an origin-centered angular-radius approximation.
            let d = cz * cz - radius_m * radius_m;
            let x_extent = radius_m * (cx * cx + cz * cz - radius_m * radius_m).sqrt();
            let y_extent = radius_m * (cy * cy + cz * cz - radius_m * radius_m).sqrt();
            let left = focal_px * (cx * cz - x_extent) / d;
            let right = focal_px * (cx * cz + x_extent) / d;
            let bottom = focal_px * (cy * cz - y_extent) / d;
            let top = focal_px * (cy * cz + y_extent) / d;
            (
                self.width as f64 * 0.5 + left,
                self.width as f64 * 0.5 + right,
                self.height as f64 * 0.5 - top,
                self.height as f64 * 0.5 - bottom,
            )
        } else {
            // The sphere intersects the camera plane; visit the full viewport
            // because its projected silhouette is unbounded there.
            (0.0, self.width as f64, 0.0, self.height as f64)
        };
        if ![left_px, right_px, top_px, bottom_px].iter().all(|v| v.is_finite()) {
            return false;
        }
        let x0 = left_px.floor().max(0.0) as usize;
        let x1 = right_px.ceil().min(self.width.saturating_sub(1) as f64) as usize;
        let y0 = top_px.floor().max(0.0) as usize;
        let y1 = bottom_px.ceil().min(self.height.saturating_sub(1) as f64) as usize;
        if x0 > x1 || y0 > y1 { return false; }

        let c2 = cx * cx + cy * cy + cz * cz;
        let r2 = radius_m * radius_m;
        let inv_r = 1.0 / radius_m;
        let light = [-0.35_f64, 0.45, 0.82];
        let light_len = (light[0]*light[0] + light[1]*light[1] + light[2]*light[2]).sqrt();
        let light = [light[0]/light_len, light[1]/light_len, light[2]/light_len];
        let mut wrote = false;
        for py in y0..=y1 {
            let ry = (self.height as f64 * 0.5 - (py as f64 + 0.5)) / focal_px;
            for px in x0..=x1 {
                let rx = (px as f64 + 0.5 - self.width as f64 * 0.5) / focal_px;
                let a = rx * rx + ry * ry + 1.0;
                let b = rx * cx + ry * cy + cz;
                let disc = b * b - a * (c2 - r2);
                if disc < 0.0 { continue; }
                let root = disc.sqrt();
                let near_hit = (b - root) / a;
                let far_hit = (b + root) / a;
                let t = if near_hit >= near_m && near_hit <= far_m {
                    near_hit
                } else {
                    far_hit
                };
                if !(t >= near_m && t <= far_m && t.is_finite()) { continue; }
                let nx = (rx * t - cx) * inv_r;
                let ny = (ry * t - cy) * inv_r;
                let nz = (t - cz) * inv_r;
                let diffuse = (nx*light[0] + ny*light[1] + nz*light[2]).max(0.0);
                let shade = 0.18 + 0.82 * diffuse;
                let color = [
                    (f64::from(rgba[0]) * shade).round().clamp(0.0,255.0) as u8,
                    (f64::from(rgba[1]) * shade).round().clamp(0.0,255.0) as u8,
                    (f64::from(rgba[2]) * shade).round().clamp(0.0,255.0) as u8,
                    rgba[3],
                ];
                let index = py * self.width + px;
                if t < self.depth[index] {
                    self.test_and_write_pick(px, py, t, color, pick_id);
                    wrote = true;
                }
            }
        }
        wrote
    }

    /// Fills a depth-tested triangle with perspective-correct view-space
    /// depth interpolation. Vertices are `[x_px, y_px, z_m]`.
    pub fn fill_triangle(&mut self, v0: [f64; 3], v1: [f64; 3], v2: [f64; 3], rgba: [u8; 4]) {
        self.fill_triangle_pick(v0, v1, v2, rgba, 0);
    }

    /// [`Self::fill_triangle`] with a pick id.
    pub fn fill_triangle_pick(
        &mut self,
        v0: [f64; 3],
        v1: [f64; 3],
        v2: [f64; 3],
        rgba: [u8; 4],
        pick_id: u32,
    ) {
        let min_x = v0[0].min(v1[0]).min(v2[0]).floor().max(0.0) as usize;
        let max_x = v0[0]
            .max(v1[0])
            .max(v2[0])
            .ceil()
            .min((self.width.saturating_sub(1)) as f64) as usize;
        let min_y = v0[1].min(v1[1]).min(v2[1]).floor().max(0.0) as usize;
        let max_y = v0[1]
            .max(v1[1])
            .max(v2[1])
            .ceil()
            .min((self.height.saturating_sub(1)) as f64) as usize;
        let area = (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v2[0] - v0[0]) * (v1[1] - v0[1]);
        if area.abs() < 1.0e-12 {
            return;
        }
        for py in min_y..=max_y {
            for px in min_x..=max_x {
                let p = [px as f64 + 0.5, py as f64 + 0.5];
                let w0 = ((v1[0] - p[0]) * (v2[1] - p[1]) - (v2[0] - p[0]) * (v1[1] - p[1])) / area;
                let w1 = ((v2[0] - p[0]) * (v0[1] - p[1]) - (v0[0] - p[0]) * (v2[1] - p[1])) / area;
                let w2 = 1.0 - w0 - w1;
                if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 {
                    let z = w0 * v0[2] + w1 * v1[2] + w2 * v2[2];
                    self.test_and_write_pick(px, py, z, rgba, pick_id);
                }
            }
        }
    }

    /// Rasterizes point splats using deterministic screen tiles. Each output
    /// pixel belongs to exactly one tile, so workers write to private tile
    /// framebuffers and are merged without locks or unsafe code. If binning
    /// exceeds its bounded reference budget, this safely falls back to serial.
    /// The framebuffer is cleared before either path. `wasm32` uses the serial
    /// fallback (WASM threads are not required or enabled). Returns count of
    /// points that wrote at least one depth-visible pixel.
    pub fn raster_points_tiled_parallel(
        &mut self,
        points: &[RasterPoint],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
        self.clear(VOID_RGBA);
        #[cfg(not(target_arch = "wasm32"))]
        { self.raster_points_tiled_parallel_no_clear(points, tile_size, worker_count, max_references) }
        #[cfg(target_arch = "wasm32")]
        { let _ = (tile_size, worker_count, max_references); self.raster_points_serial_no_clear(points) }
    }

    /// Rasterizes filled triangles in native parallel tile-row bands. Each
    /// pixel has one owning band; triangle bounding boxes are clipped to their
    /// tile before barycentric coverage/depth testing. WASM uses serial.
    pub fn raster_triangles_tiled_parallel(
        &mut self,
        triangles: &[RasterTriangle],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
        self.clear(VOID_RGBA);
        #[cfg(target_arch = "wasm32")]
        {
            let _ = (tile_size, worker_count, max_references);
            for tri in triangles { self.fill_triangle_pick(tri.vertices[0], tri.vertices[1], tri.vertices[2], tri.rgba, tri.pick_id); }
            return triangles.len() as u64;
        }
        #[cfg(not(target_arch = "wasm32"))]
        { self.raster_triangles_tiled_parallel_no_clear(triangles, tile_size, worker_count, max_references) }
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn raster_triangles_tiled_parallel_no_clear(
        &mut self,
        triangles: &[RasterTriangle],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
            if self.width == 0 || self.height == 0 || triangles.is_empty() { return 0; }
            let tile_size = tile_size.max(1);
            let mut bins = TileBins::new(self.width, self.height, tile_size, max_references);
            for (i, tri) in triangles.iter().enumerate() {
                if !tri.vertices.iter().flatten().all(|v| v.is_finite()) { continue; }
                let x0 = tri.vertices.iter().map(|v| v[0]).fold(f64::INFINITY, f64::min).floor().max(0.0) as usize;
                let y0 = tri.vertices.iter().map(|v| v[1]).fold(f64::INFINITY, f64::min).floor().max(0.0) as usize;
                let x1 = tri.vertices.iter().map(|v| v[0]).fold(f64::NEG_INFINITY, f64::max).ceil().max(0.0) as usize;
                let y1 = tri.vertices.iter().map(|v| v[1]).fold(f64::NEG_INFINITY, f64::max).ceil().max(0.0) as usize;
                if x0 >= self.width || y0 >= self.height { continue; }
                if !bins.insert_rect(i, [x0, y0, x1.min(self.width - 1), y1.min(self.height - 1)]) {
                    for tri in triangles { self.fill_triangle_pick(tri.vertices[0], tri.vertices[1], tri.vertices[2], tri.rgba, tri.pick_id); }
                    return triangles.len() as u64;
                }
            }
            let tiles_x = bins.tiles_x();
            let tiles_y = bins.tiles_y();
            let workers = worker_count.max(1).min(tiles_y.max(1));
            if workers == 1 {
                for tri in triangles { self.fill_triangle_pick(tri.vertices[0], tri.vertices[1], tri.vertices[2], tri.rgba, tri.pick_id); }
                return triangles.len() as u64;
            }
            let width = self.width;
            let height = self.height;
            let results = std::thread::scope(|scope| {
                let mut handles = Vec::with_capacity(workers);
                let mut rgba_tail = self.rgba.as_mut_slice();
                let mut depth_tail = self.depth.as_mut_slice();
                let mut pick_tail = self.pick.as_mut_slice();
                let mut claim_r_tail = self.pick_claim_r.as_mut_slice();
                let mut claim_z_tail = self.pick_claim_z.as_mut_slice();
                let mut cursor_y = 0;
                for worker in 0..workers {
                    let start_ty = tiles_y * worker / workers;
                    let end_ty = tiles_y * (worker + 1) / workers;
                    let y0 = start_ty * tile_size;
                    let y1 = (end_ty * tile_size).min(height);
                    let band_h = y1 - y0;
                    let skip = (y0 - cursor_y) * width;
                    let pixels = band_h * width;
                    let (_, a) = rgba_tail.split_at_mut(skip * 4); let (rgba_band, next) = a.split_at_mut(pixels * 4); rgba_tail = next;
                    let (_, a) = depth_tail.split_at_mut(skip); let (depth_band, next) = a.split_at_mut(pixels); depth_tail = next;
                    let (_, a) = pick_tail.split_at_mut(skip); let (pick_band, next) = a.split_at_mut(pixels); pick_tail = next;
                    let (_, a) = claim_r_tail.split_at_mut(skip); let (claim_r_band, next) = a.split_at_mut(pixels); claim_r_tail = next;
                    let (_, a) = claim_z_tail.split_at_mut(skip); let (claim_z_band, next) = a.split_at_mut(pixels); claim_z_tail = next;
                    cursor_y = y1;
                    let bins_ref = &bins;
                    handles.push(scope.spawn(move || raster_triangle_tile_band(
                        triangles, bins_ref, width, tile_size, tiles_x, start_ty, end_ty, y0,
                        rgba_band, depth_band, pick_band, claim_r_band, claim_z_band,
                    )));
                }
                handles.into_iter().flat_map(|h| h.join().expect("native triangle tile worker panicked")).collect::<Vec<_>>()
            });
            let mut drawn = results;
            drawn.sort_unstable();
            drawn.dedup();
            drawn.len() as u64
    }

    /// Rasterizes line segments into exclusive tile-row bands. DDA samples
    /// are generated from the same viewport-clipped endpoints as the serial
    /// path; each band writes only its owned rows. WASM uses serial.
    pub fn raster_lines_tiled_parallel(
        &mut self,
        lines: &[RasterLine],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
        self.clear(VOID_RGBA);
        #[cfg(target_arch = "wasm32")]
        {
            let _ = (tile_size, worker_count, max_references);
            for line in lines { self.draw_line_3d_pick(line.endpoints[0], line.endpoints[1], line.rgba, line.pick_id); }
            return lines.len() as u64;
        }
        #[cfg(not(target_arch = "wasm32"))]
        { self.raster_lines_tiled_parallel_no_clear(lines, tile_size, worker_count, max_references) }
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn raster_lines_tiled_parallel_no_clear(
        &mut self,
        lines: &[RasterLine],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
        if self.width == 0 || self.height == 0 || lines.is_empty() { return 0; }
        let tile_size = tile_size.max(1);
        let mut bins = TileBins::new(self.width, self.height, tile_size, max_references);
        for (i, line) in lines.iter().enumerate() {
            if !line.endpoints.iter().flatten().all(|v| v.is_finite()) { continue; }
            let x0 = line.endpoints[0][0].min(line.endpoints[1][0]).floor().max(0.0) as usize;
            let y0 = line.endpoints[0][1].min(line.endpoints[1][1]).floor().max(0.0) as usize;
            let x1 = line.endpoints[0][0].max(line.endpoints[1][0]).ceil().max(0.0) as usize;
            let y1 = line.endpoints[0][1].max(line.endpoints[1][1]).ceil().max(0.0) as usize;
            if x0 >= self.width || y0 >= self.height { continue; }
            if !bins.insert_rect(i, [x0, y0, x1.min(self.width - 1), y1.min(self.height - 1)]) {
                for line in lines { self.draw_line_3d_pick(line.endpoints[0], line.endpoints[1], line.rgba, line.pick_id); }
                return lines.len() as u64;
            }
        }
        let tiles_x = bins.tiles_x();
        let tiles_y = bins.tiles_y();
        let workers = worker_count.max(1).min(tiles_y.max(1));
        if workers == 1 {
            for line in lines { self.draw_line_3d_pick(line.endpoints[0], line.endpoints[1], line.rgba, line.pick_id); }
            return lines.len() as u64;
        }
        let width = self.width;
        let height = self.height;
        let results = std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(workers);
            let mut rgba_tail = self.rgba.as_mut_slice();
            let mut depth_tail = self.depth.as_mut_slice();
            let mut pick_tail = self.pick.as_mut_slice();
            let mut claim_r_tail = self.pick_claim_r.as_mut_slice();
            let mut claim_z_tail = self.pick_claim_z.as_mut_slice();
            let mut cursor_y = 0;
            for worker in 0..workers {
                let start_ty = tiles_y * worker / workers;
                let end_ty = tiles_y * (worker + 1) / workers;
                let y0 = start_ty * tile_size;
                let y1 = (end_ty * tile_size).min(height);
                let band_h = y1 - y0;
                let skip = (y0 - cursor_y) * width;
                let pixels = band_h * width;
                let (_, a) = rgba_tail.split_at_mut(skip * 4); let (rgba_band, next) = a.split_at_mut(pixels * 4); rgba_tail = next;
                let (_, a) = depth_tail.split_at_mut(skip); let (depth_band, next) = a.split_at_mut(pixels); depth_tail = next;
                let (_, a) = pick_tail.split_at_mut(skip); let (pick_band, next) = a.split_at_mut(pixels); pick_tail = next;
                let (_, a) = claim_r_tail.split_at_mut(skip); let (claim_r_band, next) = a.split_at_mut(pixels); claim_r_tail = next;
                let (_, a) = claim_z_tail.split_at_mut(skip); let (claim_z_band, next) = a.split_at_mut(pixels); claim_z_tail = next;
                cursor_y = y1;
                let bins_ref = &bins;
                handles.push(scope.spawn(move || raster_line_tile_band(
                    lines, bins_ref, width, height, tile_size, tiles_x, start_ty, end_ty, y0,
                    rgba_band, depth_band, pick_band, claim_r_band, claim_z_band,
                )));
            }
            handles.into_iter().flat_map(|h| h.join().expect("native line tile worker panicked")).collect::<Vec<_>>()
        });
        let mut drawn = results;
        drawn.sort_unstable();
        drawn.dedup();
        drawn.len() as u64
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn raster_points_tiled_parallel_no_clear(
        &mut self,
        points: &[RasterPoint],
        tile_size: usize,
        worker_count: usize,
        max_references: usize,
    ) -> u64 {
        if self.width == 0 || self.height == 0 || points.is_empty() { return 0; }
        let mut bins = TileBins::new(self.width, self.height, tile_size, max_references);
        for (index, point) in points.iter().enumerate() {
            if !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite()
                && point.radius_px.is_finite() && point.radius_px >= 0.0) { continue; }
            if point.x < 0.0 || point.y < 0.0 || point.x >= self.width as f64 || point.y >= self.height as f64 { continue; }
            let radius = point.radius_px.max(MIN_RADIUS_PX).ceil();
            let rect = [
                (point.x - radius).floor().max(0.0) as usize,
                (point.y - radius).floor().max(0.0) as usize,
                (point.x + radius).ceil().max(0.0) as usize,
                (point.y + radius).ceil().max(0.0) as usize,
            ];
            let rect = [rect[0], rect[1], rect[2].min(self.width - 1), rect[3].min(self.height - 1)];
            // Offscreen points may map to an empty clamped rectangle; skip.
            if point.x + radius < 0.0 || point.y + radius < 0.0
                || point.x - radius >= self.width as f64 || point.y - radius >= self.height as f64 { continue; }
            if !bins.insert_rect(index, rect) {
                return self.raster_points_serial_no_clear(points);
            }
        }
        let tx = bins.tiles_x();
        let ty = bins.tiles_y();
        let tile_count = tx.saturating_mul(ty);
        let workers = worker_count.max(1).min(tile_count.max(1));
        if workers == 1 { return self.raster_points_serial_no_clear(points); }

        let width = self.width;
        let height = self.height;
        let tile_size = tile_size.max(1);
        let worker_count = workers.min(ty);
        let mut drawn_indices = std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(worker_count);
            let mut rgba_tail = self.rgba.as_mut_slice();
            let mut depth_tail = self.depth.as_mut_slice();
            let mut pick_tail = self.pick.as_mut_slice();
            let mut claim_r_tail = self.pick_claim_r.as_mut_slice();
            let mut claim_z_tail = self.pick_claim_z.as_mut_slice();
            let mut cursor_y = 0;
            for worker in 0..worker_count {
                // Contiguous tile-row bands improve locality and give each
                // worker disjoint slices of every framebuffer plane. No
                // scratch framebuffer or post-pass full-frame merge is needed.
                let start_ty = ty * worker / worker_count;
                let end_ty = ty * (worker + 1) / worker_count;
                let y0 = start_ty * tile_size;
                let y1 = (end_ty * tile_size).min(height);
                let band_h = y1 - y0;
                let skip_pixels = (y0 - cursor_y) * width;
                let band_pixels = band_h * width;
                let (_, rgba_after_skip) = rgba_tail.split_at_mut(skip_pixels * 4);
                let (rgba_band, rgba_next) = rgba_after_skip.split_at_mut(band_pixels * 4);
                rgba_tail = rgba_next;
                let (_, depth_after_skip) = depth_tail.split_at_mut(skip_pixels);
                let (depth_band, depth_next) = depth_after_skip.split_at_mut(band_pixels);
                depth_tail = depth_next;
                let (_, pick_after_skip) = pick_tail.split_at_mut(skip_pixels);
                let (pick_band, pick_next) = pick_after_skip.split_at_mut(band_pixels);
                pick_tail = pick_next;
                let (_, claim_r_after_skip) = claim_r_tail.split_at_mut(skip_pixels);
                let (claim_r_band, claim_r_next) = claim_r_after_skip.split_at_mut(band_pixels);
                claim_r_tail = claim_r_next;
                let (_, claim_z_after_skip) = claim_z_tail.split_at_mut(skip_pixels);
                let (claim_z_band, claim_z_next) = claim_z_after_skip.split_at_mut(band_pixels);
                claim_z_tail = claim_z_next;
                cursor_y = y1;
                let bins_ref = &bins;
                handles.push(scope.spawn(move || raster_point_tile_band(
                    points, bins_ref, width, tile_size, tx, start_ty, end_ty, y0,
                    rgba_band, depth_band, pick_band, claim_r_band, claim_z_band,
                )));
            }
            handles.into_iter().flat_map(|handle| handle.join().expect("native point tile worker panicked")).collect::<Vec<_>>()
        });
        drawn_indices.sort_unstable();
        drawn_indices.dedup();
        drawn_indices.len() as u64
    }

    fn raster_points_serial_no_clear(&mut self, points: &[RasterPoint]) -> u64 {
        let mut count = 0;
        for p in points {
            if p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
                && p.radius_px.is_finite() && p.radius_px >= 0.0
                && p.x >= 0.0 && p.y >= 0.0
                && p.x < self.width as f64 && p.y < self.height as f64
                && self.splat_point_pick(p.x, p.y, p.z, p.radius_px, p.rgba, p.pick_id)
            { count += 1; }
        }
        count
    }

    /// Encodes the framebuffer as a PNG (CPU-side, deterministic).
    ///
    /// # Errors
    ///
    /// Propagates PNG encoding errors.
    pub fn encode_png(&self) -> Result<Vec<u8>, std::io::Error> {
        let mut buf = Vec::new();
        {
            let mut encoder = png::Encoder::new(&mut buf, self.width as u32, self.height as u32);
            encoder.set_color(png::ColorType::Rgba);
            encoder.set_depth(png::BitDepth::Eight);
            let mut writer = encoder
                .write_header()
                .map_err(|e| std::io::Error::other(e.to_string()))?;
            writer
                .write_image_data(&self.rgba)
                .map_err(|e| std::io::Error::other(e.to_string()))?;
        }
        Ok(buf)
    }

    /// Writes the framebuffer to a PNG file.
    ///
    /// # Errors
    ///
    /// Propagates I/O and encoding errors.
    pub fn save_png(&self, path: impl AsRef<std::path::Path>) -> Result<(), std::io::Error> {
        std::fs::write(path, self.encode_png()?)
    }
}

#[allow(clippy::too_many_arguments)]
fn raster_line_tile_band(
    lines: &[RasterLine], bins: &TileBins, width: usize, height: usize,
    tile_size: usize, tiles_x: usize, start_ty: usize, end_ty: usize, band_y0: usize,
    rgba: &mut [u8], depth: &mut [f64], pick: &mut [u32], claim_r: &mut [f64], claim_z: &mut [f64],
) -> Vec<usize> {
    let mut candidates = Vec::new();
    let mut drawn = Vec::new();
    let mut seen = vec![false; lines.len()];
    for ty in start_ty..end_ty {
        let tile_y0 = ty * tile_size;
        let tile_y1 = (tile_y0 + tile_size).min(height);
        candidates.clear();
        for tx in 0..tiles_x {
            for &index in bins.tile(ty * tiles_x + tx).unwrap_or(&[]) {
                if !seen[index] { seen[index] = true; candidates.push(index); }
            }
        }
        candidates.sort_unstable();
        for &index in &candidates { seen[index] = false; }
        for &index in &candidates {
            let line = lines[index];
            let Some((a, b)) = clip_segment_2d(line.endpoints[0], line.endpoints[1], -1.0, width as f64 + 1.0, -1.0, height as f64 + 1.0) else { continue; };
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let steps = dx.abs().max(dy.abs()).ceil().clamp(1.0, 1.0e6) as usize;
            let mut wrote = false;
            for s in 0..=steps {
                let t = s as f64 / steps as f64;
                let xi = (a[0] + dx * t).round() as isize;
                let yi = (a[1] + dy * t).round() as isize;
                if xi < 0 || yi < tile_y0 as isize || xi >= width as isize || yi >= tile_y1 as isize { continue; }
                let z = a[2] + (b[2] - a[2]) * t;
                let local = (yi as usize - band_y0) * width + xi as usize;
                if z < depth[local] {
                    depth[local] = z;
                    rgba[local * 4..local * 4 + 4].copy_from_slice(&line.rgba);
                    if line.pick_id != 0 && claim_r[local] < 0.0 { pick[local] = line.pick_id; }
                    wrote = true;
                }
            }
            if wrote { drawn.push(index); }
        }
    }
    let _ = (tile_size, claim_z);
    drawn
}

#[allow(clippy::too_many_arguments)]
fn raster_triangle_tile_band(
    triangles: &[RasterTriangle],
    bins: &TileBins,
    width: usize,
    tile_size: usize,
    tiles_x: usize,
    start_ty: usize,
    end_ty: usize,
    band_y0: usize,
    rgba: &mut [u8],
    depth: &mut [f64],
    pick: &mut [u32],
    claim_r: &mut [f64],
    claim_z: &mut [f64],
) -> Vec<usize> {
    let mut drawn = Vec::new();
    let band_y1 = band_y0 + depth.len() / width;
    for ty in start_ty..end_ty {
        let tile_y0 = ty * tile_size;
        let tile_y1 = (tile_y0 + tile_size).min(band_y1);
        for tx in 0..tiles_x {
            let tile_x0 = tx * tile_size;
            let tile_x1 = (tile_x0 + tile_size).min(width);
            for &index in bins.tile(ty * tiles_x + tx).unwrap_or(&[]) {
                let tri = triangles[index];
                let [v0, v1, v2] = tri.vertices;
                let x0 = v0[0].min(v1[0]).min(v2[0]).floor().max(tile_x0 as f64) as usize;
                let x1 = v0[0].max(v1[0]).max(v2[0]).ceil().min(tile_x1.saturating_sub(1) as f64) as usize;
                let y0 = v0[1].min(v1[1]).min(v2[1]).floor().max(tile_y0 as f64) as usize;
                let y1 = v0[1].max(v1[1]).max(v2[1]).ceil().min(tile_y1.saturating_sub(1) as f64) as usize;
                let area = (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v2[0] - v0[0]) * (v1[1] - v0[1]);
                if x0 > x1 || y0 > y1 || area.abs() < 1.0e-12 { continue; }
                let mut wrote = false;
                for py in y0..=y1 { for px in x0..=x1 {
                    let sx = px as f64 + 0.5;
                    let sy = py as f64 + 0.5;
                    let w0 = ((v1[0] - sx) * (v2[1] - sy) - (v2[0] - sx) * (v1[1] - sy)) / area;
                    let w1 = ((v2[0] - sx) * (v0[1] - sy) - (v0[0] - sx) * (v2[1] - sy)) / area;
                    let w2 = 1.0 - w0 - w1;
                    if w0 < 0.0 || w1 < 0.0 || w2 < 0.0 { continue; }
                    let z = w0 * v0[2] + w1 * v1[2] + w2 * v2[2];
                    let local = (py - band_y0) * width + px;
                    if z < depth[local] {
                        depth[local] = z;
                        rgba[local * 4..local * 4 + 4].copy_from_slice(&tri.rgba);
                        if tri.pick_id != 0 && claim_r[local] < 0.0 { pick[local] = tri.pick_id; }
                        wrote = true;
                    }
                }}
                if wrote { drawn.push(index); }
            }
        }
    }
    let _ = claim_z;
    drawn
}

#[allow(clippy::too_many_arguments)]
fn raster_point_tile_band(
    points: &[RasterPoint],
    bins: &TileBins,
    width: usize,
    tile_size: usize,
    tiles_x: usize,
    start_ty: usize,
    end_ty: usize,
    band_y0: usize,
    rgba: &mut [u8],
    depth: &mut [f64],
    pick: &mut [u32],
    claim_r: &mut [f64],
    claim_z: &mut [f64],
) -> Vec<usize> {
    let mut drawn = Vec::new();
    for ty in start_ty..end_ty {
        let tile_y0 = ty * tile_size;
        let tile_y1 = (tile_y0 + tile_size).min(band_y0 + depth.len() / width);
        for tx in 0..tiles_x {
            let tile_index = ty * tiles_x + tx;
            let tile_x0 = tx * tile_size;
            let tile_x1 = (tile_x0 + tile_size).min(width);
            for &point_index in bins.tile(tile_index).unwrap_or(&[]) {
                let p = points[point_index];
                let radius = p.radius_px.max(MIN_RADIUS_PX);
                let x0 = (p.x - radius).floor().max(tile_x0 as f64) as usize;
                let y0 = (p.y - radius).floor().max(tile_y0 as f64) as usize;
                let x1 = (p.x + radius).ceil().min(tile_x1.saturating_sub(1) as f64) as usize;
                let y1 = (p.y + radius).ceil().min(tile_y1.saturating_sub(1) as f64) as usize;
                let mut wrote = false;
                if x0 <= x1 && y0 <= y1 {
                    for py in y0..=y1 {
                        for px in x0..=x1 {
                            let dx = px as f64 + 0.5 - p.x;
                            let dy = py as f64 + 0.5 - p.y;
                            if dx * dx + dy * dy > radius * radius + 0.25 { continue; }
                            let index = (py - band_y0) * width + px;
                            if p.z < depth[index] {
                                depth[index] = p.z;
                                rgba[index * 4..index * 4 + 4].copy_from_slice(&p.rgba);
                                if p.pick_id != 0 && claim_r[index] < 0.0 { pick[index] = p.pick_id; }
                                wrote = true;
                            }
                        }
                    }
                }
                if wrote { drawn.push(point_index); }
            }
        }
    }
    let _ = claim_z; // Retained/split with the other framebuffer plane for future pick claims.
    drawn
}

/// Liang–Barsky clip of a screen-space segment `[x, y, z]` to a rectangle,
/// interpolating depth with the same parameter `t`.
fn clip_segment_2d(
    a: [f64; 3],
    b: [f64; 3],
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
) -> Option<([f64; 3], [f64; 3])> {
    let mut t0 = 0.0_f64;
    let mut t1 = 1.0_f64;
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    for (p, q) in [
        (-dx, a[0] - x_min),
        (dx, x_max - a[0]),
        (-dy, a[1] - y_min),
        (dy, y_max - a[1]),
    ] {
        if p.abs() < 1.0e-300 {
            if q < 0.0 {
                return None;
            }
        } else {
            let r = q / p;
            if p < 0.0 {
                if r > t1 {
                    return None;
                }
                t0 = t0.max(r);
            } else {
                if r < t0 {
                    return None;
                }
                t1 = t1.min(r);
            }
        }
    }
    let dz = b[2] - a[2];
    let lerp = |t: f64| [a[0] + dx * t, a[1] + dy * t, a[2] + dz * t];
    Some((lerp(t0), lerp(t1)))
}

/// Stable RGBA for an observation level (same palette as the SVG backend).
#[must_use]
pub fn level_rgba(level: ObservationLevel) -> [u8; 4] {
    let hex = crate::render::level_color(level);
    let n = u32::from_str_radix(hex.trim_start_matches('#'), 16).unwrap_or(0x808080);
    [
        ((n >> 16) & 0xff) as u8,
        ((n >> 8) & 0xff) as u8,
        (n & 0xff) as u8,
        255,
    ]
}

/// An independent depth-tested point-splat command, used by the native tiled
/// CPU path and directly testable against the serial framebuffer methods.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RasterPoint {
    /// Horizontal pixel center.
    pub x: f64,
    /// Vertical pixel center.
    pub y: f64,
    /// Forward depth in meters.
    pub z: f64,
    /// Splat radius in pixels.
    pub radius_px: f64,
    /// Linear RGBA color.
    pub rgba: [u8; 4],
    /// Stable pick ID.
    pub pick_id: u32,
}

/// A screen-space line command for the native tiled path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RasterLine {
    /// Segment endpoints `[x_px, y_px, depth_m]`.
    pub endpoints: [[f64; 3]; 2],
    /// RGBA color.
    pub rgba: [u8; 4],
    /// Stable object pick ID.
    pub pick_id: u32,
}

/// A screen-space filled triangle command for the native tiled path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RasterTriangle {
    /// Three vertices `[x_px, y_px, depth_m]`.
    pub vertices: [[f64; 3]; 3],
    /// RGBA color.
    pub rgba: [u8; 4],
    /// Stable object pick ID.
    pub pick_id: u32,
}

/// Deterministic screen-space tile binning with reusable, globally bounded
/// reference metadata. Rectangles are inclusive `[x0, y0, x1, y1]` bounds;
/// each primitive is appended in input order to every overlapped tile.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TileBins {
    width: usize,
    height: usize,
    tile_size: usize,
    tiles_x: usize,
    bins: Vec<Vec<usize>>,
    max_references: usize,
    references: usize,
}

impl TileBins {
    /// Creates a tile grid and fixes its maximum primitive-reference budget.
    #[must_use]
    pub fn new(width: usize, height: usize, tile_size: usize, max_references: usize) -> Self {
        let tile_size = tile_size.max(1);
        let tiles_x = width.saturating_add(tile_size - 1) / tile_size;
        let tiles_y = height.saturating_add(tile_size - 1) / tile_size;
        Self {
            width, height, tile_size, tiles_x,
            bins: vec![Vec::new(); tiles_x.saturating_mul(tiles_y)],
            max_references, references: 0,
        }
    }

    /// Clears bins but retains per-tile capacities.
    pub fn clear(&mut self) {
        for bin in &mut self.bins { bin.clear(); }
        self.references = 0;
    }

    /// Adds a primitive screen-space rectangle. Returns `false` if outside
    /// the viewport or if the global reference budget would be exceeded; on
    /// budget failure no bin is modified.
    pub fn insert_rect(&mut self, primitive: usize, rect: [usize; 4]) -> bool {
        if self.width == 0 || self.height == 0 || rect[0] > rect[2] || rect[1] > rect[3]
            || rect[0] >= self.width || rect[1] >= self.height { return false; }
        let x0 = rect[0] / self.tile_size;
        let y0 = rect[1] / self.tile_size;
        let x1 = (rect[2].min(self.width - 1)) / self.tile_size;
        let y1 = (rect[3].min(self.height - 1)) / self.tile_size;
        let count = (x1 - x0 + 1).saturating_mul(y1 - y0 + 1);
        if self.references.saturating_add(count) > self.max_references { return false; }
        for ty in y0..=y1 { for tx in x0..=x1 {
            self.bins[ty * self.tiles_x + tx].push(primitive);
        }}
        self.references += count;
        true
    }

    /// Number of tile columns.
    #[must_use]
    pub const fn tiles_x(&self) -> usize { self.tiles_x }
    /// Number of tile rows.
    #[must_use]
    pub fn tiles_y(&self) -> usize { if self.tiles_x == 0 { 0 } else { self.bins.len() / self.tiles_x } }
    /// Primitive indices for one row-major tile index.
    #[must_use]
    pub fn tile(&self, index: usize) -> Option<&[usize]> { self.bins.get(index).map(Vec::as_slice) }
    /// Total references currently stored.
    #[must_use]
    pub const fn reference_count(&self) -> usize { self.references }
}

/// Per-frame rasterization statistics (benchmark + diagnostics).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RasterStats {
    /// Objects considered.
    pub considered: u64,
    /// Objects projected into the view.
    pub projected: u64,
    /// Objects rejected by frustum/near clipping.
    pub clipped: u64,
    /// Point splats written (≥1 pixel).
    pub points_drawn: u64,
    /// Analytic lit spheres with at least one depth-visible pixel.
    pub spheres_drawn: u64,
    /// Line segments drawn.
    pub lines_drawn: u64,
    /// Triangles drawn.
    pub triangles_drawn: u64,
    /// Wall time to clear all framebuffer planes (ns).
    pub clear_ns: u64,
    /// Wall time of projection/primitive assembly (ns).
    pub projection_ns: u64,
    /// Wall time of rasterization (ns).
    pub raster_ns: u64,
}

/// Rendering options for [`render_catalog_cpu`].
#[derive(Debug, Clone, PartialEq)]
pub struct RasterOptions {
    /// Point-sprite radius in pixels for radius-less records.
    pub point_radius_px: f64,
    /// Largest drawn radius in pixels (safety clamp).
    pub max_radius_px: f64,
    /// Draw the simulation-domain wireframe (never a filled body).
    pub domain_wireframe: bool,
    /// Draw FoF halos as depth-tested diamond billboards (two triangles).
    pub halo_billboards: bool,
    /// Opt-in native worker count for point-only tiled raster frames; `1`
    /// keeps the serial path. Mixed primitive frames always use serial raster.
    pub parallel_point_workers: usize,
    /// Pixel side of square tiles used by opt-in worker paths.
    pub tile_size_px: usize,
    /// Opt-in native worker count for triangle-only tiled raster frames; `1`
    /// keeps the serial path.
    pub parallel_triangle_workers: usize,
    /// Opt-in native worker count for line-only tiled raster frames; `1`
    /// keeps the serial path.
    pub parallel_line_workers: usize,
}

impl Default for RasterOptions {
    fn default() -> Self {
        Self {
            point_radius_px: 1.0,
            max_radius_px: 64.0,
            domain_wireframe: true,
            halo_billboards: true,
            parallel_point_workers: 1,
            tile_size_px: 32,
            parallel_triangle_workers: 1,
            parallel_line_workers: 1,
        }
    }
}

/// Projects a world position to screen pixels `[x_px, y_px, depth_m]`.
#[must_use]
pub fn project_to_screen(
    view: &ViewTransform,
    world: &WorldPosition,
    width_px: f64,
    height_px: f64,
) -> Option<[f64; 3]> {
    let p = view.project(world).ok()??;
    Some([
        0.5 * (p.x_ndc + 1.0) * width_px,
        0.5 * (1.0 - p.y_ndc) * height_px,
        p.depth_m,
    ])
}

/// Clips a view-space segment against the near plane (`w = -z >= near`) and
/// far plane; returns screen-space endpoints `[x_px, y_px, z_m]` when any
/// part is visible. `view_z` points are `[x, y, z]` view-space meters.
#[allow(clippy::too_many_arguments)] // projection parameter set (pinned API)
pub fn clip_and_project_segment(
    a: [f64; 3],
    b: [f64; 3],
    near_m: f64,
    far_m: f64,
    fov_y_rad: f64,
    aspect: f64,
    width_px: f64,
    height_px: f64,
) -> Option<([f64; 3], [f64; 3])> {
    let wa = -a[2];
    let wb = -b[2];
    let mut t0 = 0.0_f64;
    let mut t1 = 1.0_f64;
    let dz = wb - wa;
    if dz.abs() < 1.0e-300 {
        if wa < near_m || wa > far_m {
            return None;
        }
    } else {
        let t_near = (near_m - wa) / dz;
        let t_far = (far_m - wa) / dz;
        let (lo, hi) = if dz > 0.0 {
            (t_near, t_far)
        } else {
            (t_far, t_near)
        };
        t0 = t0.max(lo);
        t1 = t1.min(hi);
        if t0 > t1 {
            return None;
        }
    }
    let f = 1.0 / (0.5 * fov_y_rad).tan();
    let project = |t: f64| -> [f64; 3] {
        let x = a[0] + (b[0] - a[0]) * t;
        let y = a[1] + (b[1] - a[1]) * t;
        let z = a[2] + (b[2] - a[2]) * t;
        let w = -z;
        [
            0.5 * (f / aspect * x / w + 1.0) * width_px,
            0.5 * (1.0 - f * y / w) * height_px,
            w,
        ]
    };
    Some((project(t0), project(t1)))
}

/// Renders a catalog through the CPU rasterizer (pure read of all inputs).
#[must_use]
pub fn render_catalog_cpu(
    catalog: &ObservationCatalog,
    view: &ViewTransform,
    fb: &mut Framebuffer,
    opts: &RasterOptions,
) -> RasterStats {
    render_catalog_cpu_selected(catalog, view, fb, opts, None)
}

/// Renders a catalog while optionally restricting geometry to selected catalog
/// indices. `selected` must be sorted ascending (as returned by
/// [`crate::octree::SceneOctree::select`]). Pick IDs remain stable because they continue to
/// use original catalog order. Selection is a pure view concern and never
/// edits the catalog.
pub fn render_catalog_cpu_selected(
    catalog: &ObservationCatalog,
    view: &ViewTransform,
    fb: &mut Framebuffer,
    opts: &RasterOptions,
    selected: Option<&[u32]>,
) -> RasterStats {
    let clear_start = std::time::Instant::now();
    fb.clear(VOID_RGBA);
    let mut stats = RasterStats {
        clear_ns: clear_start.elapsed().as_nanos() as u64,
        ..RasterStats::default()
    };
    let t0 = std::time::Instant::now();
    let w = fb.width() as f64;
    let h = fb.height() as f64;
    let fov = view.fov_y_rad;
    let aspect = view.aspect;

    // Phase 1: projection & primitive assembly (kept separate for the
    // benchmark's projection/raster split).
    enum Prim {
        Point {
            x: f64,
            y: f64,
            z: f64,
            r: f64,
            rgba: [u8; 4],
            pick: u32,
        },
        Sphere {
            center: [f64; 3],
            radius_m: f64,
            focal_px: f64,
            near_m: f64,
            far_m: f64,
            rgba: [u8; 4],
            pick: u32,
        },
        Line {
            p0: [f64; 3],
            p1: [f64; 3],
            rgba: [u8; 4],
            pick: u32,
        },
        Tri {
            v: [[f64; 3]; 3],
            rgba: [u8; 4],
            pick: u32,
        },
        /// Exact-identity pick claim at a marker center (pick layer only).
        Claim {
            x: f64,
            y: f64,
            z: f64,
            r: f64,
            pick: u32,
        },
    }
    let mut prims: Vec<Prim> = Vec::with_capacity(catalog.objects.len() + 16);
    let origin = WorldPosition::origin();
    for (obj_index, obj) in catalog.objects.iter().enumerate() {
        if selected.is_some_and(|indices| indices.binary_search(&(obj_index as u32)).is_err()) {
            continue;
        }
        stats.considered += 1;
        let pick = obj_index as u32 + 1;
        match obj.geometry {
            Geometry::DomainBoundary { half_extent_m } => {
                if !opts.domain_wireframe || half_extent_m <= 0.0 {
                    continue;
                }
                let center = obj.position.to_relative_m(&origin);
                let corners: [[f64; 3]; 8] = std::array::from_fn(|i| {
                    let sx = if i & 1 == 0 { -1.0 } else { 1.0 };
                    let sy = if i & 2 == 0 { -1.0 } else { 1.0 };
                    let sz = if i & 4 == 0 { -1.0 } else { 1.0 };
                    [
                        center[0] + sx * half_extent_m,
                        center[1] + sy * half_extent_m,
                        center[2] + sz * half_extent_m,
                    ]
                });
                let rgba = level_rgba(obj.level);
                for &(a, b) in &[
                    (0, 1),
                    (1, 3),
                    (3, 2),
                    (2, 0),
                    (4, 5),
                    (5, 7),
                    (7, 6),
                    (6, 4),
                    (0, 4),
                    (1, 5),
                    (2, 6),
                    (3, 7),
                ] {
                    // Corners are absolute world meters (center + offsets);
                    // `view_space` performs the world-to-camera transform.
                    let va = view.view_space(
                        &WorldPosition::from_meters(corners[a]).unwrap_or(obj.position),
                    );
                    let vb = view.view_space(
                        &WorldPosition::from_meters(corners[b]).unwrap_or(obj.position),
                    );
                    match clip_and_project_segment(
                        va,
                        vb,
                        view.near_m,
                        view.far_m,
                        fov,
                        aspect,
                        w,
                        h,
                    ) {
                        Some((p0, p1)) => {
                            prims.push(Prim::Line { p0, p1, rgba, pick });
                            stats.projected += 1;
                        }
                        None => stats.clipped += 1,
                    }
                }
            }
            Geometry::Celestial => {
                let camera = view.view_space(&obj.position);
                let projected_center = project_to_screen(view, &obj.position, w, h);
                if projected_center.is_none() && obj.radius_m <= 0.0 {
                    stats.clipped += 1;
                    continue;
                }
                // Off-screen/behind-near centers do not prevent an extended
                // sphere surface from intersecting the visible frustum.
                let p = projected_center.unwrap_or([w * 0.5, h * 0.5, -camera[2]]);
                stats.projected += 1;
                let rel = view.camera_relative(&obj.position);
                let dist = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2])
                    .sqrt()
                    .max(1.0);
                let pixels_per_radian = 0.5 * h / (0.5 * fov).tan();
                let radius_px = if obj.radius_m > 0.0 {
                    (obj.radius_m / dist * pixels_per_radian)
                        .max(MIN_RADIUS_PX)
                        .min(opts.max_radius_px)
                } else {
                    opts.point_radius_px.max(MIN_RADIUS_PX)
                };
                let is_halo = matches!(obj.source, crate::catalog::RecordRef::Halo { .. })
                    && obj.level == ObservationLevel::GalaxyCluster;
                if is_halo && opts.halo_billboards && radius_px >= 2.0 && projected_center.is_some() {
                    let rgba = level_rgba(obj.level);
                    let (x, y, z) = (p[0], p[1], p[2]);
                    let r = radius_px;
                    // Exact-identity pick claim at the marker center (pick
                    // layer only; visuals unchanged).
                    prims.push(Prim::Claim { x, y, z, r, pick });
                    prims.push(Prim::Tri {
                        v: [[x, y - r, z], [x + r, y, z], [x, y + r, z]],
                        rgba,
                        pick,
                    });
                    prims.push(Prim::Tri {
                        v: [[x, y - r, z], [x, y + r, z], [x - r, y, z]],
                        rgba,
                        pick,
                    });
                } else if obj.radius_m > 0.0 {
                    let focal_px = 0.5 * h / (0.5 * fov).tan();
                    prims.push(Prim::Sphere {
                        center: [camera[0], camera[1], -camera[2]],
                        radius_m: obj.radius_m,
                        focal_px,
                        near_m: view.near_m,
                        far_m: view.far_m,
                        rgba: level_rgba(obj.level),
                        pick,
                    });
                } else {
                    prims.push(Prim::Point {
                        x: p[0],
                        y: p[1],
                        z: p[2],
                        r: radius_px,
                        rgba: level_rgba(obj.level),
                        pick,
                    });
                }
            }
        }
    }
    let t1 = std::time::Instant::now();
    stats.projection_ns = t1.duration_since(t0).as_nanos() as u64;

    #[cfg(not(target_arch = "wasm32"))]
    if opts.parallel_point_workers > 1
        && prims.len() >= 2_048
        && prims.iter().all(|p| matches!(p, Prim::Point { .. }))
    {
        let points: Vec<RasterPoint> = prims.iter().filter_map(|p| match p {
            Prim::Point { x, y, z, r, rgba, pick } => Some(RasterPoint {
                x: *x, y: *y, z: *z, radius_px: *r, rgba: *rgba, pick_id: *pick,
            }),
            _ => None,
        }).collect();
        stats.points_drawn = fb.raster_points_tiled_parallel_no_clear(
            &points, opts.tile_size_px, opts.parallel_point_workers, points.len().saturating_mul(16).max(1),
        );
        for p in &points { fb.claim_center_pick(p.x, p.y, p.z, p.radius_px, p.pick_id); }
        stats.raster_ns = std::time::Instant::now().duration_since(t1).as_nanos() as u64;
        return stats;
    }

    #[cfg(not(target_arch = "wasm32"))]
    if opts.parallel_triangle_workers > 1
        && prims.len() >= 2_048
        && prims.iter().all(|p| matches!(p, Prim::Tri { .. } | Prim::Claim { .. }))
    {
        let triangles: Vec<RasterTriangle> = prims.iter().filter_map(|p| match p {
            Prim::Tri { v, rgba, pick } => Some(RasterTriangle { vertices: *v, rgba: *rgba, pick_id: *pick }),
            _ => None,
        }).collect();
        let claims: Vec<(f64, f64, f64, f64, u32)> = prims.iter().filter_map(|p| match p {
            Prim::Claim { x, y, z, r, pick } => Some((*x, *y, *z, *r, *pick)),
            _ => None,
        }).collect();
        stats.triangles_drawn = triangles.len() as u64;
        fb.raster_triangles_tiled_parallel_no_clear(
            &triangles, opts.tile_size_px, opts.parallel_triangle_workers,
            triangles.len().saturating_mul(16).max(1),
        );
        for (x, y, z, radius, pick) in claims { fb.claim_center_pick(x, y, z, radius, pick); }
        stats.raster_ns = std::time::Instant::now().duration_since(t1).as_nanos() as u64;
        return stats;
    }

    #[cfg(not(target_arch = "wasm32"))]
    if opts.parallel_line_workers > 1
        && prims.len() >= 2_048
        && prims.iter().all(|p| matches!(p, Prim::Line { .. }))
    {
        let lines: Vec<RasterLine> = prims.iter().filter_map(|p| match p {
            Prim::Line { p0, p1, rgba, pick } => Some(RasterLine { endpoints: [*p0, *p1], rgba: *rgba, pick_id: *pick }),
            _ => None,
        }).collect();
        stats.lines_drawn = fb.raster_lines_tiled_parallel_no_clear(
            &lines, opts.tile_size_px, opts.parallel_line_workers,
            lines.len().saturating_mul(16).max(1),
        );
        stats.raster_ns = std::time::Instant::now().duration_since(t1).as_nanos() as u64;
        return stats;
    }

    // Phase 2: rasterization (depth-tested writes).
    for prim in prims {
        match prim {
            Prim::Sphere { center, radius_m, focal_px, near_m, far_m, rgba, pick } => {
                if fb.ray_sphere_pick(center, radius_m, focal_px, near_m, far_m, rgba, pick) {
                    stats.spheres_drawn += 1;
                }
                // Keep identity picking anchored at the projected catalog center.
                let z = center[2];
                if z > 0.0 {
                    let x = fb.width() as f64 * 0.5 + focal_px * center[0] / z;
                    let y = fb.height() as f64 * 0.5 - focal_px * center[1] / z;
                    fb.claim_center_pick(x, y, z, (focal_px * radius_m / z).max(MIN_RADIUS_PX), pick);
                }
            }
            Prim::Point {
                x,
                y,
                z,
                r,
                rgba,
                pick,
            } => {
                if fb.splat_point_pick(x, y, z, r, rgba, pick) {
                    stats.points_drawn += 1;
                }
                // Exact-identity pick claim at the marker center (pick layer
                // only; visuals unchanged).
                fb.claim_center_pick(x, y, z, r, pick);
            }
            Prim::Claim { x, y, z, r, pick } => {
                fb.claim_center_pick(x, y, z, r, pick);
            }
            Prim::Line { p0, p1, rgba, pick } => {
                fb.draw_line_3d_pick(p0, p1, rgba, pick);
                stats.lines_drawn += 1;
            }
            Prim::Tri { v, rgba, pick } => {
                fb.fill_triangle_pick(v[0], v[1], v[2], rgba, pick);
                stats.triangles_drawn += 1;
            }
        }
    }
    let t2 = std::time::Instant::now();
    stats.raster_ns = t2.duration_since(t1).as_nanos() as u64;
    stats
}
