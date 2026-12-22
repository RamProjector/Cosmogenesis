//! Hierarchical spatial octree with density-weighted per-node caps and
//! sub-pixel screen-space error selection (Fraedrich, Schneider &
//! Westermann 2009, "Exploring the Millennium Run"; CORE_REQUIREMENTS D2.6).
//!
//! Selection rule (the paper's `d_min` criterion inverted): a node is
//! rendered as-is when its projected size is within the error budget
//! `τ` pixels; otherwise it is refined into its children. A node rendered
//! as-is emits its subtree objects under the density-weighted per-node cap
//! (deterministic hash-seeded subsample). The octree never mutates or
//! invents records: omitted objects stay in the
//! [`ObservationCatalog`](crate::catalog::ObservationCatalog) — LOD is a
//! *view* concern only (§4: camera never affects existence).

use crate::catalog::CatalogObject;
use crate::lod::screen_error_px;
use crate::position::WorldPosition;
use crate::transform::ViewTransform;

/// One octree node: a cube of world space with its subtree's object indices.
#[derive(Debug, Clone, PartialEq)]
pub struct OctreeNode {
    /// World-space center.
    pub center: WorldPosition,
    /// Half-extent of the cube in meters.
    pub half_extent_m: f64,
    /// Depth from the root (root = 0).
    pub depth: u32,
    /// Catalog indices of every object in this subtree.
    pub objects: Vec<u32>,
    /// Child node indices in the flat pool (`None` = leaf).
    pub children: Option<[usize; 8]>,
}

/// Spatial octree over catalog objects.
#[derive(Debug, Clone, PartialEq)]
pub struct SceneOctree {
    /// Flat node pool; node 0 is the root.
    pub nodes: Vec<OctreeNode>,
}

/// Octree build parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OctreeParams {
    /// Maximum subdivision depth.
    pub max_depth: u32,
    /// Split threshold: nodes with more objects subdivide (until depth).
    pub split_threshold: usize,
}

impl Default for OctreeParams {
    fn default() -> Self {
        Self {
            max_depth: 6,
            split_threshold: 24,
        }
    }
}

/// View parameters for LOD selection (Fraedrich `τ` + caps).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LodParams {
    /// Maximum screen-space error `τ` in pixels (sub-pixel: `< 1`).
    pub tau_px: f64,
    /// Viewport height in pixels.
    pub viewport_height_px: f64,
    /// Vertical field of view in radians.
    pub fov_y_rad: f64,
    /// Density-weighted cap: maximum objects emitted per node.
    pub cap_objects_per_node: usize,
}

impl SceneOctree {
    /// Builds the octree over `objects` (indices preserved). Bounds are
    /// computed in the precision-safe frame of the first object.
    #[must_use]
    pub fn build(objects: &[CatalogObject], params: &OctreeParams) -> Self {
        let mut pool = Vec::new();
        if objects.is_empty() {
            pool.push(OctreeNode {
                center: WorldPosition::origin(),
                half_extent_m: 0.0,
                depth: 0,
                objects: Vec::new(),
                children: None,
            });
            return Self { nodes: pool };
        }
        let origin = &objects[0].position;
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for o in objects {
            let p = o.position.to_relative_m(origin);
            for k in 0..3 {
                min[k] = min[k].min(p[k] - o.radius_m);
                max[k] = max[k].max(p[k] + o.radius_m);
            }
        }
        let center_rel = [
            0.5 * (min[0] + max[0]),
            0.5 * (min[1] + max[1]),
            0.5 * (min[2] + max[2]),
        ];
        let half = 0.5
            * (max[0] - min[0])
                .max(max[1] - min[1])
                .max(max[2] - min[2])
                .max(1.0);
        let all: Vec<u32> = (0..objects.len() as u32).collect();
        Self::build_node(objects, params, &mut pool, origin, center_rel, half, 0, all);
        Self { nodes: pool }
    }

    #[allow(clippy::too_many_arguments)]
    fn build_node(
        objects: &[CatalogObject],
        params: &OctreeParams,
        pool: &mut Vec<OctreeNode>,
        origin: &WorldPosition,
        center_rel: [f64; 3],
        half: f64,
        depth: u32,
        members: Vec<u32>,
    ) -> usize {
        let center = origin.offset_by_m(center_rel).unwrap_or(*origin);
        let index = pool.len();
        let split = members.len() > params.split_threshold && depth < params.max_depth;
        pool.push(OctreeNode {
            center,
            half_extent_m: half,
            depth,
            objects: members.clone(),
            children: None,
        });
        if !split {
            return index;
        }
        let mut buckets: [Vec<u32>; 8] = Default::default();
        for &i in &members {
            let p = objects[i as usize].position.to_relative_m(origin);
            let oct = (if p[0] >= center_rel[0] { 1 } else { 0 })
                | (if p[1] >= center_rel[1] { 2 } else { 0 })
                | (if p[2] >= center_rel[2] { 4 } else { 0 });
            buckets[oct].push(i);
        }
        // Continue subdivision even when all members fall into one octant.
        // Stopping at this parent would retain a very loose cube around a
        // compact cluster and prevent conservative frustum culling from
        // rejecting that cluster at distant views. The max-depth bound keeps
        // the single-child chain finite.
        let child_half = half * 0.5;
        let mut children = [0_usize; 8];
        for oct in 0..8 {
            let off = [
                if oct & 1 != 0 {
                    child_half
                } else {
                    -child_half
                },
                if oct & 2 != 0 {
                    child_half
                } else {
                    -child_half
                },
                if oct & 4 != 0 {
                    child_half
                } else {
                    -child_half
                },
            ];
            let child_center = [
                center_rel[0] + off[0],
                center_rel[1] + off[1],
                center_rel[2] + off[2],
            ];
            let taken = std::mem::take(&mut buckets[oct]);
            children[oct] = Self::build_node(
                objects,
                params,
                pool,
                origin,
                child_center,
                child_half,
                depth + 1,
                taken,
            );
        }
        pool[index].children = Some(children);
        index
    }

    /// LOD selection: returns catalog object indices to draw for `view`,
    /// in deterministic sorted order. Nodes whose projected error fits `τ`
    /// emit their subtree objects (capped by the density-weighted per-node
    /// cap with a deterministic hash-seeded subsample); larger nodes are
    /// refined into their children.
    #[must_use]
    pub fn select(&self, view: &ViewTransform, lod: &LodParams) -> Vec<u32> {
        let mut out = Vec::new();
        if self.nodes.is_empty() {
            return out;
        }
        self.select_node(0, view, lod, &mut out);
        out.sort_unstable();
        out.dedup();
        out
    }

    fn select_node(&self, index: usize, view: &ViewTransform, lod: &LodParams, out: &mut Vec<u32>) {
        let node = &self.nodes[index];
        let rel = view.camera_relative(&node.center);
        let view_center = view.orientation.inverse_rotate(rel);
        let forward = -view_center[2];
        let bound_r = 3.0_f64.sqrt() * node.half_extent_m;
        let tan_y = (0.5 * view.fov_y_rad).tan();
        let tan_x = tan_y * view.aspect;
        // Conservative sphere-vs-frustum plane tests: node cube is enclosed
        // by radius `sqrt(3)*half_extent`; culling only affects rendering.
        if forward + bound_r < view.near_m || forward - bound_r > view.far_m
            || view_center[0].abs() - forward * tan_x > bound_r * (1.0 + tan_x * tan_x).sqrt()
            || view_center[1].abs() - forward * tan_y > bound_r * (1.0 + tan_y * tan_y).sqrt()
        {
            return;
        }
        let dist = (rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2])
            .sqrt()
            .max(1.0);
        let error_px = screen_error_px(
            2.0 * node.half_extent_m,
            dist,
            lod.fov_y_rad,
            lod.viewport_height_px,
        );
        if node.children.is_some() && error_px > lod.tau_px {
            if let Some(children) = node.children {
                for child in children {
                    self.select_node(child, view, lod, out);
                }
                return;
            }
        }
        let cap = lod.cap_objects_per_node.max(1);
        if node.objects.len() <= cap {
            out.extend_from_slice(&node.objects);
        } else {
            // Deterministic density cap: hash-seeded subsample.
            let mut scored: Vec<(u64, u32)> = node
                .objects
                .iter()
                .map(|&i| (hash64(index as u64, u64::from(i)), i))
                .collect();
            scored.sort_unstable();
            scored.truncate(cap);
            out.extend(scored.into_iter().map(|(_, i)| i));
        }
    }
}

/// Deterministic 64-bit mix (splitmix-style) for seeded thinning.
fn hash64(a: u64, b: u64) -> u64 {
    let mut x = a
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(b.wrapping_add(0xC2B2_AE3D_27D4_EB4F));
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}
