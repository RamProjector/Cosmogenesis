//! Deterministic Friends-of-Friends (FoF; Davis et al. 1985) percolation
//! halo finder with exact periodic unwrapping and gravitational binding check.

use std::collections::{BTreeMap, VecDeque};

use cosmogenesis_core::{
    CoordinateFrame, HaloId, MatterKind, ModelKind, ParticleId, Vec3,
    constants::GRAVITATIONAL_CONSTANT_SI,
};
use cosmogenesis_cosmology::{critical_density, hubble_rate};
use cosmogenesis_storage::{SnapshotEnvelopeV1, SnapshotPayloadV1, VelocityConventionV1};

use crate::{FofParams, HaloCatalogPayloadV1, HaloCatalogV1, HaloRecord, StructureError};

/// Maximum linked-cell subdivisions per axis in periodic mode (`128³ ≈ 2.1M` cells).
const MAX_PERIODIC_CELLS: usize = 128;

/// Forward half-shell neighbor cell offsets (excludes `(0, 0, 0)`, which is
/// handled separately with `i < j`).
const HALF_SHELL_OFFSETS: [(isize, isize, isize); 13] = [
    (0, 0, 1),
    (0, 1, -1),
    (0, 1, 0),
    (0, 1, 1),
    (1, -1, -1),
    (1, -1, 0),
    (1, -1, 1),
    (1, 0, -1),
    (1, 0, 0),
    (1, 0, 1),
    (1, 1, -1),
    (1, 1, 0),
    (1, 1, 1),
];

/// Normalizes signed `-0.0` to `+0.0` for deterministic serialization and hashing.
#[inline]
fn norm_zero(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x }
}

/// Minimum-image displacement `b - a` wrapped into `[-0.5 L, 0.5 L)`.
#[inline]
fn min_image(d: f64, box_l: f64) -> f64 {
    let half = 0.5 * box_l;
    let mut r = d;
    if r >= half {
        r -= box_l * ((r + half) / box_l).floor();
    } else if r < -half {
        r += box_l * ((-r + half) / box_l).floor();
    }
    if r >= half {
        r -= box_l;
    }
    norm_zero(r)
}

/// Wraps coordinate `x` into `[0, L)`.
#[inline]
fn wrap_periodic(x: f64, box_l: f64) -> f64 {
    let mut r = x.rem_euclid(box_l);
    if r >= box_l || r == 0.0 {
        r = 0.0;
    }
    r
}

#[inline]
fn dist_sq_3d(a: [f64; 3], b: [f64; 3], box_l: Option<f64>) -> f64 {
    match box_l {
        Some(l) => {
            let dx = min_image(b[0] - a[0], l);
            let dy = min_image(b[1] - a[1], l);
            let dz = min_image(b[2] - a[2], l);
            dx * dx + dy * dy + dz * dz
        }
        None => {
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let dz = b[2] - a[2];
            dx * dx + dy * dy + dz * dz
        }
    }
}

/// Deterministic Disjoint-Set Union where the canonical root of every component
/// is always the **smallest** member index (invariant to union order).
struct Dsu {
    parent: Vec<usize>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }

    #[inline]
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let p = self.parent[x];
            let gp = self.parent[p];
            self.parent[x] = gp;
            x = p;
        }
        x
    }

    #[inline]
    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if ra < rb {
            self.parent[rb] = ra;
        } else {
            self.parent[ra] = rb;
        }
    }
}

/// Internal active-particle view sorted strictly by ascending `ParticleId`.
struct ActiveParticle {
    id: ParticleId,
    mass_kg: f64,
    pos_m: [f64; 3],
    v_pec_m_s: [f64; 3],
}

fn link_all_pairs(pts: &[ActiveParticle], l_sq: f64, box_l: Option<f64>, dsu: &mut Dsu) {
    let n = pts.len();
    for i in 0..n {
        let pi = pts[i].pos_m;
        for (j, pj) in pts.iter().enumerate().skip(i + 1) {
            if dist_sq_3d(pi, pj.pos_m, box_l) <= l_sq {
                dsu.union(i, j);
            }
        }
    }
}

fn link_periodic_cells(pts: &[ActiveParticle], l_link: f64, box_l: f64, dsu: &mut Dsu) {
    let n = pts.len();
    let l_sq = l_link * l_link;
    let raw_nc = (box_l / l_link).floor();
    let nc = if !raw_nc.is_finite() || raw_nc < 3.0 {
        0
    } else {
        (raw_nc as usize).min(MAX_PERIODIC_CELLS)
    };
    if nc < 3 || n <= 64 {
        link_all_pairs(pts, l_sq, Some(box_l), dsu);
        return;
    }

    let n_cells = nc * nc * nc;
    let mut head = vec![usize::MAX; n_cells];
    let mut next = vec![usize::MAX; n];
    let inv_cell = (nc as f64) / box_l;
    let nc_i = nc as isize;

    for (idx, p) in pts.iter().enumerate() {
        let cx = ((wrap_periodic(p.pos_m[0], box_l) * inv_cell).floor() as usize).min(nc - 1);
        let cy = ((wrap_periodic(p.pos_m[1], box_l) * inv_cell).floor() as usize).min(nc - 1);
        let cz = ((wrap_periodic(p.pos_m[2], box_l) * inv_cell).floor() as usize).min(nc - 1);
        let c = (cx * nc + cy) * nc + cz;
        next[idx] = head[c];
        head[c] = idx;
    }

    for cx in 0..nc_i {
        for cy in 0..nc_i {
            for cz in 0..nc_i {
                let c0 = ((cx as usize) * nc + (cy as usize)) * nc + (cz as usize);
                let mut i = head[c0];
                if i == usize::MAX {
                    continue;
                }
                // Same-cell pairs.
                while i != usize::MAX {
                    let pi = pts[i].pos_m;
                    let mut j = next[i];
                    while j != usize::MAX {
                        if dist_sq_3d(pi, pts[j].pos_m, Some(box_l)) <= l_sq {
                            dsu.union(i, j);
                        }
                        j = next[j];
                    }
                    i = next[i];
                }
                // 13 forward half-shell neighbor cells.
                for &(dx, dy, dz) in &HALF_SHELL_OFFSETS {
                    let nx = (cx + dx).rem_euclid(nc_i) as usize;
                    let ny = (cy + dy).rem_euclid(nc_i) as usize;
                    let nz = (cz + dz).rem_euclid(nc_i) as usize;
                    let c1 = (nx * nc + ny) * nc + nz;
                    let h1 = head[c1];
                    if h1 == usize::MAX {
                        continue;
                    }
                    let mut ii = head[c0];
                    while ii != usize::MAX {
                        let pi = pts[ii].pos_m;
                        let mut jj = h1;
                        while jj != usize::MAX {
                            if dist_sq_3d(pi, pts[jj].pos_m, Some(box_l)) <= l_sq {
                                dsu.union(ii, jj);
                            }
                            jj = next[jj];
                        }
                        ii = next[ii];
                    }
                }
            }
        }
    }
}

fn link_isolated_cells(pts: &[ActiveParticle], l_link: f64, dsu: &mut Dsu) {
    let n = pts.len();
    let l_sq = l_link * l_link;
    if n <= 64 {
        link_all_pairs(pts, l_sq, None, dsu);
        return;
    }

    let origin = pts[0].pos_m;
    let inv_l = l_link.recip();
    let mut cells: BTreeMap<(i64, i64, i64), Vec<usize>> = BTreeMap::new();
    for (idx, p) in pts.iter().enumerate() {
        let kx = ((p.pos_m[0] - origin[0]) * inv_l).floor();
        let ky = ((p.pos_m[1] - origin[1]) * inv_l).floor();
        let kz = ((p.pos_m[2] - origin[2]) * inv_l).floor();
        // Guard against extreme coordinate spans overflowing i64 keys.
        if !kx.is_finite()
            || !ky.is_finite()
            || !kz.is_finite()
            || kx.abs() > 1.0e15
            || ky.abs() > 1.0e15
            || kz.abs() > 1.0e15
        {
            link_all_pairs(pts, l_sq, None, dsu);
            return;
        }
        cells
            .entry((kx as i64, ky as i64, kz as i64))
            .or_default()
            .push(idx);
    }

    for (&(cx, cy, cz), bucket) in &cells {
        for a in 0..bucket.len() {
            let i = bucket[a];
            let pi = pts[i].pos_m;
            for &j in &bucket[(a + 1)..] {
                if dist_sq_3d(pi, pts[j].pos_m, None) <= l_sq {
                    dsu.union(i, j);
                }
            }
        }
        for &(dx, dy, dz) in &HALF_SHELL_OFFSETS {
            if let Some(other) = cells.get(&(cx + dx as i64, cy + dy as i64, cz + dz as i64)) {
                for &i in bucket {
                    let pi = pts[i].pos_m;
                    for &j in other {
                        if dist_sq_3d(pi, pts[j].pos_m, None) <= l_sq {
                            dsu.union(i, j);
                        }
                    }
                }
            }
        }
    }
}

/// Unwraps a connected FoF group in a periodic box into a single contiguous
/// Euclidean patch anchored at `members[0]`, returning `(positions, wraps_box)`.
///
/// Fast path: anchor-relative minimum-image shift when the entire group stays
/// within `< 0.25 L` of the anchor on every axis (guaranteed unambiguous).
/// Slow path (large/filamentary/percolating groups): deterministic BFS spanning
/// tree along FoF edges `dist <= l_link` starting from `members[0]`, using a
/// local spatial grid when `members.len() > 64`.
fn unwrap_group_periodic(
    pts: &[ActiveParticle],
    members: &[usize],
    box_l: f64,
    l_link: f64,
) -> (Vec<[f64; 3]>, bool) {
    let k = members.len();
    let anchor = pts[members[0]].pos_m;
    let mut unwrapped = Vec::with_capacity(k);
    let mut max_abs_off = 0.0_f64;
    for &idx in members {
        let p = pts[idx].pos_m;
        let dx = min_image(p[0] - anchor[0], box_l);
        let dy = min_image(p[1] - anchor[1], box_l);
        let dz = min_image(p[2] - anchor[2], box_l);
        max_abs_off = max_abs_off.max(dx.abs()).max(dy.abs()).max(dz.abs());
        unwrapped.push([anchor[0] + dx, anchor[1] + dy, anchor[2] + dz]);
    }
    if max_abs_off < 0.25 * box_l || k <= 2 {
        let wraps = span_exceeds_half_box(&unwrapped, box_l);
        return (unwrapped, wraps);
    }

    // BFS spanning-tree unwrap along FoF edges `<= l_link` in deterministic order.
    let l_sq = l_link * l_link;
    let mut visited = vec![false; k];
    let mut bfs_pos = vec![[0.0_f64; 3]; k];
    visited[0] = true;
    bfs_pos[0] = anchor;
    let mut queue = VecDeque::with_capacity(k);
    queue.push_back(0usize);

    // Optional local periodic cell map for O(k) neighbor lookup.
    let raw_nc = (box_l / l_link).floor();
    let nc = if raw_nc.is_finite() && raw_nc >= 3.0 {
        (raw_nc as usize).min(MAX_PERIODIC_CELLS)
    } else {
        0
    };
    let use_cells = nc >= 3 && k > 64;
    let mut local_cells: BTreeMap<(usize, usize, usize), Vec<usize>> = BTreeMap::new();
    let inv_cell = if use_cells { (nc as f64) / box_l } else { 0.0 };
    if use_cells {
        for (li, &idx) in members.iter().enumerate() {
            let p = pts[idx].pos_m;
            let cx = ((wrap_periodic(p[0], box_l) * inv_cell).floor() as usize).min(nc - 1);
            let cy = ((wrap_periodic(p[1], box_l) * inv_cell).floor() as usize).min(nc - 1);
            let cz = ((wrap_periodic(p[2], box_l) * inv_cell).floor() as usize).min(nc - 1);
            local_cells.entry((cx, cy, cz)).or_default().push(li);
        }
    }

    let mut wraps = false;
    while let Some(u) = queue.pop_front() {
        let pu_raw = pts[members[u]].pos_m;
        let pu_unw = bfs_pos[u];
        if use_cells {
            let nc_i = nc as isize;
            let cx =
                ((wrap_periodic(pu_raw[0], box_l) * inv_cell).floor() as isize).clamp(0, nc_i - 1);
            let cy =
                ((wrap_periodic(pu_raw[1], box_l) * inv_cell).floor() as isize).clamp(0, nc_i - 1);
            let cz =
                ((wrap_periodic(pu_raw[2], box_l) * inv_cell).floor() as isize).clamp(0, nc_i - 1);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let key = (
                            (cx + dx).rem_euclid(nc_i) as usize,
                            (cy + dy).rem_euclid(nc_i) as usize,
                            (cz + dz).rem_euclid(nc_i) as usize,
                        );
                        if let Some(bucket) = local_cells.get(&key) {
                            for &v in bucket {
                                if v == u {
                                    continue;
                                }
                                let pv_raw = pts[members[v]].pos_m;
                                let d0 = min_image(pv_raw[0] - pu_raw[0], box_l);
                                let d1 = min_image(pv_raw[1] - pu_raw[1], box_l);
                                let d2 = min_image(pv_raw[2] - pu_raw[2], box_l);
                                if d0 * d0 + d1 * d1 + d2 * d2 <= l_sq {
                                    let cand = [pu_unw[0] + d0, pu_unw[1] + d1, pu_unw[2] + d2];
                                    if !visited[v] {
                                        visited[v] = true;
                                        bfs_pos[v] = cand;
                                        queue.push_back(v);
                                    } else if (bfs_pos[v][0] - cand[0]).abs() > 0.5 * box_l
                                        || (bfs_pos[v][1] - cand[1]).abs() > 0.5 * box_l
                                        || (bfs_pos[v][2] - cand[2]).abs() > 0.5 * box_l
                                    {
                                        // Non-contractible loop around the periodic torus.
                                        wraps = true;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for v in 0..k {
                if v == u {
                    continue;
                }
                let pv_raw = pts[members[v]].pos_m;
                let d0 = min_image(pv_raw[0] - pu_raw[0], box_l);
                let d1 = min_image(pv_raw[1] - pu_raw[1], box_l);
                let d2 = min_image(pv_raw[2] - pu_raw[2], box_l);
                if d0 * d0 + d1 * d1 + d2 * d2 <= l_sq {
                    let cand = [pu_unw[0] + d0, pu_unw[1] + d1, pu_unw[2] + d2];
                    if !visited[v] {
                        visited[v] = true;
                        bfs_pos[v] = cand;
                        queue.push_back(v);
                    } else if (bfs_pos[v][0] - cand[0]).abs() > 0.5 * box_l
                        || (bfs_pos[v][1] - cand[1]).abs() > 0.5 * box_l
                        || (bfs_pos[v][2] - cand[2]).abs() > 0.5 * box_l
                    {
                        wraps = true;
                    }
                }
            }
        }
    }

    wraps |= span_exceeds_half_box(&bfs_pos, box_l);
    (bfs_pos, wraps)
}

fn span_exceeds_half_box(pos: &[[f64; 3]], box_l: f64) -> bool {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pos {
        for ax in 0..3 {
            lo[ax] = lo[ax].min(p[ax]);
            hi[ax] = hi[ax].max(p[ax]);
        }
    }
    let half = 0.5 * box_l;
    (hi[0] - lo[0]) >= half || (hi[1] - lo[1]) >= half || (hi[2] - lo[2]) >= half
}

/// Runs deterministic Friends-of-Friends halo detection on a verified
/// [`SnapshotEnvelopeV1`] and returns a SHA-256-sealed [`HaloCatalogV1`].
pub fn find_halos_in_snapshot(
    snapshot: &SnapshotEnvelopeV1,
    params: &FofParams,
) -> Result<HaloCatalogV1, StructureError> {
    snapshot.validate()?;
    find_halos_in_payload(&snapshot.payload, &snapshot.payload_sha256, params)
}

/// Runs deterministic Friends-of-Friends halo detection on an unsealed
/// [`SnapshotPayloadV1`], tagging `snapshot_payload_sha256` on the resulting
/// [`HaloCatalogV1`].
pub fn find_halos_in_payload(
    payload: &SnapshotPayloadV1,
    snapshot_payload_sha256: &str,
    params: &FofParams,
) -> Result<HaloCatalogV1, StructureError> {
    params.validate()?;
    payload.validate()?;

    let frame = payload.state.coordinate_frame;
    let a = payload.state.scale_factor.get();
    let box_l = match frame {
        CoordinateFrame::ComovingPeriodic => Some(payload.state.box_size_m.ok_or_else(|| {
            StructureError::InvalidData(
                "comoving_periodic snapshot is missing box_size_m".to_owned(),
            )
        })?),
        CoordinateFrame::IsolatedCartesian => None,
    };

    // Collect active massive (non-test) particles and convert velocities to physical peculiar m/s.
    let pset = &payload.particles;
    let total_particles = pset.len();
    let mut pts: Vec<ActiveParticle> = Vec::with_capacity(total_particles);
    let mut total_active_mass_kg = 0.0_f64;
    for i in 0..total_particles {
        if pset.kinds[i] == MatterKind::TestParticle {
            continue;
        }
        let m = pset.masses_kg[i].as_kg();
        if m <= 0.0 {
            continue;
        }
        let pos_raw = pset.positions_m[i].to_array();
        let pos_m = match box_l {
            Some(l) => [
                wrap_periodic(pos_raw[0], l),
                wrap_periodic(pos_raw[1], l),
                wrap_periodic(pos_raw[2], l),
            ],
            None => pos_raw,
        };
        let v_raw = pset.velocities_m_s[i].to_array();
        let v_pec_m_s = match (frame, payload.state.velocity_convention) {
            (CoordinateFrame::ComovingPeriodic, VelocityConventionV1::CanonicalComoving) => {
                // p_can = a^2 xdot = a v_pec  =>  v_pec = p_can / a.
                let inv_a = a.recip();
                [
                    norm_zero(v_raw[0] * inv_a),
                    norm_zero(v_raw[1] * inv_a),
                    norm_zero(v_raw[2] * inv_a),
                ]
            }
            _ => [
                norm_zero(v_raw[0]),
                norm_zero(v_raw[1]),
                norm_zero(v_raw[2]),
            ],
        };
        total_active_mass_kg += m;
        pts.push(ActiveParticle {
            id: pset.ids[i],
            mass_kg: m,
            pos_m,
            v_pec_m_s,
        });
    }
    // Sort by ParticleId defensively so ordering is strictly invariant to input permutation.
    pts.sort_unstable_by_key(|p| p.id);
    let active_particles = pts.len();

    let (mean_sep, l_link) = match box_l {
        Some(l) => {
            if active_particles == 0 {
                let empty_link = params.explicit_linking_length_m.unwrap_or(0.0);
                return seal_empty(payload, snapshot_payload_sha256, params, None, empty_link);
            }
            let d_bar = l / (active_particles as f64).cbrt();
            let link = params
                .explicit_linking_length_m
                .unwrap_or(params.linking_length_b * d_bar);
            (Some(d_bar), link)
        }
        None => {
            let link = params.explicit_linking_length_m.ok_or_else(|| {
                StructureError::InvalidParameters(
                    "isolated_cartesian snapshot requires explicit_linking_length_m (no periodic box mean separation)".to_owned(),
                )
            })?;
            if active_particles == 0 {
                return seal_empty(payload, snapshot_payload_sha256, params, None, link);
            }
            (None, link)
        }
    };

    // Run deterministic FoF linking via DSU.
    let mut dsu = Dsu::new(active_particles);
    match box_l {
        Some(l) => link_periodic_cells(&pts, l_link, l, &mut dsu),
        None => link_isolated_cells(&pts, l_link, &mut dsu),
    }

    // Group members by canonical root (smallest ParticleId index); since `i` ascends,
    // each member list is automatically sorted by strictly ascending `ParticleId`.
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..active_particles {
        let r = dsu.find(i);
        groups.entry(r).or_default().push(i);
    }

    // Cosmological background rates at epoch `a` (for Hubble flow & R_{Δc} proxy).
    let (h_inv_s, rho_crit_kg_m3, z_opt) = match frame {
        CoordinateFrame::ComovingPeriodic => {
            let h = hubble_rate(&payload.cosmology, payload.state.scale_factor)?;
            let rc = critical_density(h)?.as_kg_m3();
            (
                h.as_inv_seconds(),
                Some(rc),
                Some(norm_zero(a.recip() - 1.0)),
            )
        }
        CoordinateFrame::IsolatedCartesian => (0.0, None, None),
    };
    let pos_to_phys = match frame {
        CoordinateFrame::ComovingPeriodic => a,
        CoordinateFrame::IsolatedCartesian => 1.0,
    };
    let eps_phys = params.softening_m * pos_to_phys;
    let eps_phys_sq = eps_phys * eps_phys;

    let mut total_before_bound = 0usize;
    let mut halos: Vec<HaloRecord> = Vec::new();

    for members in groups.into_values() {
        let k = members.len();
        if k < params.min_particles {
            continue;
        }
        let mut mass_kg = 0.0_f64;
        for &idx in &members {
            mass_kg += pts[idx].mass_kg;
        }
        if mass_kg < params.min_mass_kg || mass_kg <= 0.0 {
            continue;
        }
        total_before_bound += 1;

        let (unwrapped, wraps_box) = match box_l {
            Some(l) => unwrap_group_periodic(&pts, &members, l, l_link),
            None => (
                members
                    .iter()
                    .map(|&idx| pts[idx].pos_m)
                    .collect::<Vec<_>>(),
                false,
            ),
        };

        // Mass-weighted center of mass and bulk peculiar velocity.
        let mut cm_num = [0.0_f64; 3];
        let mut v_num = [0.0_f64; 3];
        for (li, &idx) in members.iter().enumerate() {
            let m = pts[idx].mass_kg;
            let p = unwrapped[li];
            let v = pts[idx].v_pec_m_s;
            for ax in 0..3 {
                cm_num[ax] += m * p[ax];
                v_num[ax] += m * v[ax];
            }
        }
        let inv_m = mass_kg.recip();
        let cm_unw = [cm_num[0] * inv_m, cm_num[1] * inv_m, cm_num[2] * inv_m];
        let v_cm = [
            norm_zero(v_num[0] * inv_m),
            norm_zero(v_num[1] * inv_m),
            norm_zero(v_num[2] * inv_m),
        ];
        let cm_wrapped = match box_l {
            Some(l) => [
                wrap_periodic(cm_unw[0], l),
                wrap_periodic(cm_unw[1], l),
                wrap_periodic(cm_unw[2], l),
            ],
            None => [
                norm_zero(cm_unw[0]),
                norm_zero(cm_unw[1]),
                norm_zero(cm_unw[2]),
            ],
        };

        // Radii, peculiar velocity dispersion, and Hubble-flow-corrected kinetic energy.
        let mut dv_sq_mass = 0.0_f64;
        let mut kin_j = 0.0_f64;
        let mut max_r = 0.0_f64;
        let mut r_and_m: Vec<(f64, f64)> = Vec::with_capacity(k);
        let mut r_phys: Vec<[f64; 3]> = if k <= params.binding_exact_limit {
            Vec::with_capacity(k)
        } else {
            Vec::new()
        };

        for (li, &idx) in members.iter().enumerate() {
            let m = pts[idx].mass_kg;
            let dx = unwrapped[li][0] - cm_unw[0];
            let dy = unwrapped[li][1] - cm_unw[1];
            let dz = unwrapped[li][2] - cm_unw[2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            max_r = max_r.max(r);
            r_and_m.push((r, m));

            let rx = dx * pos_to_phys;
            let ry = dy * pos_to_phys;
            let rz = dz * pos_to_phys;
            if k <= params.binding_exact_limit {
                r_phys.push([rx, ry, rz]);
            }

            let dvx = pts[idx].v_pec_m_s[0] - v_cm[0];
            let dvy = pts[idx].v_pec_m_s[1] - v_cm[1];
            let dvz = pts[idx].v_pec_m_s[2] - v_cm[2];
            dv_sq_mass += m * (dvx * dvx + dvy * dvy + dvz * dvz);

            let ux = dvx + h_inv_s * rx;
            let uy = dvy + h_inv_s * ry;
            let uz = dvz + h_inv_s * rz;
            kin_j += 0.5 * m * (ux * ux + uy * uy + uz * uz);
        }

        // Half-mass radius (smallest r where cumulative mass >= 0.5 M).
        r_and_m.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));
        let half_target = 0.5 * mass_kg;
        let mut cum_m = 0.0_f64;
        let mut r_half = max_r;
        for (r, m) in r_and_m {
            cum_m += m;
            if cum_m >= half_target {
                r_half = r;
                break;
            }
        }

        let sigma_3d = norm_zero((dv_sq_mass * inv_m).sqrt());
        let sigma_1d = norm_zero(sigma_3d / 3.0_f64.sqrt());
        kin_j = norm_zero(kin_j);

        // Exact isolated Plummer-softened pairwise self-potential (if within size cap).
        let (pot_j, tot_j, virial_ratio, is_bound) = if k <= params.binding_exact_limit {
            let mut sum_inv_r = 0.0_f64;
            for i in 0..k {
                let mi = pts[members[i]].mass_kg;
                let ri = r_phys[i];
                let mut inner = 0.0_f64;
                for j in (i + 1)..k {
                    let rj = r_phys[j];
                    let dx = ri[0] - rj[0];
                    let dy = ri[1] - rj[1];
                    let dz = ri[2] - rj[2];
                    let d = (dx * dx + dy * dy + dz * dz + eps_phys_sq).sqrt();
                    if d > 0.0 {
                        inner += pts[members[j]].mass_kg / d;
                    }
                }
                sum_inv_r += mi * inner;
            }
            let u = norm_zero(-GRAVITATIONAL_CONSTANT_SI * sum_inv_r);
            let e = norm_zero(kin_j + u);
            let vr = if u.abs() > 0.0 {
                Some(norm_zero(2.0 * kin_j / u.abs()))
            } else {
                None
            };
            (Some(u), Some(e), vr, Some(e < 0.0))
        } else {
            (None, None, None, None)
        };

        if params.bound_only && is_bound != Some(true) {
            continue;
        }

        let (rvir_proper, rvir_com) = match rho_crit_kg_m3 {
            Some(rc) if rc > 0.0 => {
                let denom = (4.0 / 3.0) * std::f64::consts::PI * params.virial_overdensity * rc;
                let rp = norm_zero((mass_kg / denom).cbrt());
                (Some(rp), Some(norm_zero(rp / a)))
            }
            _ => (None, None),
        };

        let member_ids = if params.include_member_ids {
            Some(members.iter().map(|&idx| pts[idx].id).collect())
        } else {
            None
        };

        halos.push(HaloRecord {
            id: HaloId::new(0),
            particle_count: k,
            min_particle_id: pts[members[0]].id,
            mass_kg: norm_zero(mass_kg),
            center_of_mass_m: Vec3::try_new(cm_wrapped[0], cm_wrapped[1], cm_wrapped[2])?,
            bulk_peculiar_velocity_m_s: Vec3::try_new(v_cm[0], v_cm[1], v_cm[2])?,
            velocity_dispersion_3d_m_s: sigma_3d,
            velocity_dispersion_1d_m_s: sigma_1d,
            half_mass_radius_m: norm_zero(r_half),
            max_radius_m: norm_zero(max_r),
            virial_radius_proxy_proper_m: rvir_proper,
            virial_radius_proxy_comoving_m: rvir_com,
            kinetic_energy_j: kin_j,
            potential_energy_j: pot_j,
            total_energy_j: tot_j,
            virial_ratio,
            is_bound,
            wraps_box,
            member_ids,
        });
    }

    // Strict total deterministic ordering: mass desc, particle_count desc, min_particle_id asc.
    halos.sort_by(|x, y| {
        y.mass_kg
            .total_cmp(&x.mass_kg)
            .then_with(|| y.particle_count.cmp(&x.particle_count))
            .then_with(|| x.min_particle_id.cmp(&y.min_particle_id))
    });
    let mut bound_halo_count = 0usize;
    let mut unassessed_binding_count = 0usize;
    let mut halo_mass_sum = 0.0_f64;
    for (idx, h) in halos.iter_mut().enumerate() {
        h.id = HaloId::new(idx as u64);
        halo_mass_sum += h.mass_kg;
        match h.is_bound {
            Some(true) => bound_halo_count += 1,
            Some(false) => {}
            None => unassessed_binding_count += 1,
        }
    }
    let mass_fraction_in_halos = if total_active_mass_kg > 0.0 {
        norm_zero((halo_mass_sum / total_active_mass_kg).min(1.0))
    } else {
        0.0
    };

    let cat_payload = HaloCatalogPayloadV1 {
        universe_name: payload.metadata.universe_name.clone(),
        config_sha256: payload.metadata.config_sha256.clone(),
        snapshot_payload_sha256: snapshot_payload_sha256.to_owned(),
        step: payload.state.step.get(),
        scale_factor: a,
        redshift: z_opt,
        cosmic_time_s: payload.state.cosmic_time.map(|t| t.as_seconds()),
        coordinate_frame: frame,
        box_size_m: box_l,
        model_kind: ModelKind::EmpiricalFit,
        params: params.clone(),
        total_particles,
        active_particles,
        mean_interparticle_sep_m: mean_sep.map(norm_zero),
        linking_length_m: norm_zero(l_link),
        total_fof_groups_before_bound_filter: total_before_bound,
        bound_halo_count,
        unassessed_binding_count,
        mass_fraction_in_halos,
        halos,
    };

    HaloCatalogV1::seal(cat_payload)
}

fn seal_empty(
    payload: &SnapshotPayloadV1,
    snapshot_payload_sha256: &str,
    params: &FofParams,
    mean_sep: Option<f64>,
    linking_length_m: f64,
) -> Result<HaloCatalogV1, StructureError> {
    let frame = payload.state.coordinate_frame;
    let a = payload.state.scale_factor.get();
    let z_opt = match frame {
        CoordinateFrame::ComovingPeriodic => Some(norm_zero(a.recip() - 1.0)),
        CoordinateFrame::IsolatedCartesian => None,
    };
    HaloCatalogV1::seal(HaloCatalogPayloadV1 {
        universe_name: payload.metadata.universe_name.clone(),
        config_sha256: payload.metadata.config_sha256.clone(),
        snapshot_payload_sha256: snapshot_payload_sha256.to_owned(),
        step: payload.state.step.get(),
        scale_factor: a,
        redshift: z_opt,
        cosmic_time_s: payload.state.cosmic_time.map(|t| t.as_seconds()),
        coordinate_frame: frame,
        box_size_m: payload.state.box_size_m,
        model_kind: ModelKind::EmpiricalFit,
        params: params.clone(),
        total_particles: payload.particles.len(),
        active_particles: 0,
        mean_interparticle_sep_m: mean_sep,
        linking_length_m: norm_zero(linking_length_m),
        total_fof_groups_before_bound_filter: 0,
        bound_halo_count: 0,
        unassessed_binding_count: 0,
        mass_fraction_in_halos: 0.0,
        halos: Vec::new(),
    })
}
