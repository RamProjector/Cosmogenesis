//! Deterministic particle-overlap links between compatible FoF catalogs.
//!
//! This is a measured catalog-to-catalog relation, not an EPS merger tree and
//! not a continuous trajectory interpolator.
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};

use cosmogenesis_core::ParticleId;
use cosmogenesis_storage::{WriteOutcome, WritePolicy, hash_canonical_json, write_bytes_atomic};
use serde::{Deserialize, Serialize};

use crate::{HaloCatalogV1, StructureError};

/// Persisted schema version for this lineage format.
pub const HALO_LINEAGE_FORMAT_VERSION: u32 = 1;

/// Particle-overlap lineage history with catalog provenance and a canonical digest.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HaloLineageV1 {
    /// Serialized schema version.
    pub format_version: u32,
    /// Ordered input catalog provenance.
    pub catalogs: Vec<CatalogProvenance>,
    /// Stable lineage identity registry.
    pub lineages: Vec<LineageRecord>,
    /// Measured FoF halo states retained in history.
    pub snapshot_halos: Vec<SnapshotHaloRef>,
    /// All nonzero shared-membership edges.
    pub links: Vec<OverlapLink>,
    /// Merger, fragmentation, dropout and uncertainty records.
    pub events: Vec<LineageEvent>,
    /// Algorithm used to compute the digest.
    pub checksum_algorithm: String,
    /// Canonical JSON SHA-256 digest.
    pub lineage_sha256: String,
}

/// Catalog/snapshot identity and sampled epoch metadata.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CatalogProvenance {
    /// Simulation/run label from the FoF source payload.
    pub universe_name: String,
    /// Originating canonical configuration digest.
    pub config_sha256: String,
    /// Sealed FoF catalog checksum.
    pub catalog_sha256: String,
    /// Source snapshot payload checksum.
    pub snapshot_payload_sha256: String,
    /// Discrete simulation step.
    pub step: u64,
    /// Sampled cosmological scale factor.
    pub scale_factor: f64,
    /// Sampled redshift when defined.
    pub redshift: Option<f64>,
    /// Sampled cosmic time in seconds when present in the catalog.
    pub cosmic_time_s: Option<f64>,
}
/// Persistent halo-lineage identity.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LineageRecord {
    /// Persistent lineage identifier.
    pub id: u64,
    /// First sampled step assigned to this identity.
    pub first_step: u64,
}
/// Measured halo state from one FoF catalog.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SnapshotHaloRef {
    /// Index into ordered source catalogs.
    pub catalog_index: usize,
    /// Per-catalog FoF halo identity.
    pub halo_id: u64,
    /// Persistent halo identity across snapshots.
    pub lineage_id: u64,
    /// Measured FoF mass in kilograms.
    pub mass_kg: f64,
    /// Count of FoF member particles.
    pub particle_count: usize,
    /// Measured FoF center in the source coordinate convention.
    pub center_of_mass_m: [f64; 3],
    /// Proper virial-radius proxy where FoF computed it; never a measured SO fit.
    pub virial_radius_proxy_proper_m: Option<f64>,
    /// Measured physical peculiar velocity, if present.
    pub bulk_peculiar_velocity_m_s: Option<[f64; 3]>,
    /// Actual particle IDs in the FoF membership.
    pub member_ids: Vec<ParticleId>,
}
/// Directed overlap edge between two sampled FoF halo records.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OverlapLink {
    /// Progenitor catalog index.
    pub progenitor_catalog_index: usize,
    /// Per-catalog progenitor halo ID.
    pub progenitor_halo_id: u64,
    /// Descendant catalog index.
    pub descendant_catalog_index: usize,
    /// Per-catalog descendant halo ID.
    pub descendant_halo_id: u64,
    /// Number of identical IDs in the two memberships.
    pub shared_particles: usize,
    /// Shared count divided by progenitor membership count.
    pub progenitor_fraction: f64,
    /// Shared count divided by descendant membership count.
    pub descendant_fraction: f64,
    /// N_shared²/(N_progenitor × N_descendant), a ranking score.
    pub merit: f64,
    /// True where competing graph relationships complicate identity.
    pub uncertain: bool,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
/// Detected membership-graph event classification.
pub enum LineageEventKind {
    /// Multiple progenitors share particles with one descendant.
    Merger,
    /// One progenitor overlaps multiple detected descendant groups.
    Fragmentation,
    /// No halo detected in an intermediate sampled catalog.
    TemporaryDisappearance,
    /// Evidence does not justify a unique identity assignment.
    UncertainMatch,
}
/// A classified lineage transition with its sampled endpoints.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LineageEvent {
    /// Detected transition kind.
    pub kind: LineageEventKind,
    /// Earlier sampled simulation step.
    pub from_step: u64,
    /// Later sampled simulation step.
    pub to_step: u64,
    /// Source catalog-index and halo-ID pairs.
    pub progenitor_halos: Vec<(usize, u64)>,
    /// Destination catalog-index and halo-ID pairs.
    pub descendant_halos: Vec<(usize, u64)>,
    /// Interpretive qualification; not a claim of galaxy merger.
    pub note: String,
}

impl HaloLineageV1 {
    /// Build links between successive supplied catalogs. Inputs may be in any
    /// order; snapshots are sorted by step and same-step catalogs are rejected.
    pub fn build(catalogs: &[HaloCatalogV1]) -> Result<Self, StructureError> {
        if catalogs.is_empty() {
            return Err(bad("lineage needs at least one catalog"));
        }
        let mut ordered: Vec<&HaloCatalogV1> = catalogs.iter().collect();
        ordered.sort_by_key(|c| c.payload.step);
        if ordered
            .windows(2)
            .any(|w| w[0].payload.step == w[1].payload.step)
        {
            return Err(bad("duplicate catalog step"));
        }
        let reference = &ordered[0].payload;
        for c in &ordered {
            c.validate()?;
            let p = &c.payload;
            if p.params != reference.params
                || p.coordinate_frame != reference.coordinate_frame
                || p.box_size_m != reference.box_size_m
                || p.universe_name != reference.universe_name
                || p.config_sha256 != reference.config_sha256
                || p.total_particles != reference.total_particles
                || p.active_particles != reference.active_particles
            {
                return Err(bad(
                    "incompatible FoF configuration, simulation identity, particle counts, or coordinate domain; build separate lineages",
                ));
            }
            if !p.params.include_member_ids {
                return Err(bad("catalog omits member_ids"));
            }
            let mut seen = BTreeSet::new();
            for h in &p.halos {
                if !(h.mass_kg.is_finite() && h.mass_kg > 0.0) {
                    return Err(bad("non-positive or non-finite FoF halo mass"));
                }
                if h.particle_count == 0
                    || h.particle_count != h.member_ids.as_ref().map_or(0, Vec::len)
                {
                    return Err(bad("halo particle_count disagrees with membership"));
                }
                let members = h
                    .member_ids
                    .as_ref()
                    .ok_or_else(|| bad("halo omits member_ids"))?;
                for id in members {
                    if !seen.insert(*id) {
                        return Err(bad("particle ID appears in multiple halos in one snapshot"));
                    }
                }
            }
        }
        let mut output = Self {
            format_version: HALO_LINEAGE_FORMAT_VERSION,
            catalogs: ordered
                .iter()
                .map(|c| CatalogProvenance {
                    universe_name: c.payload.universe_name.clone(),
                    config_sha256: c.payload.config_sha256.clone(),
                    catalog_sha256: c.catalog_sha256.clone(),
                    snapshot_payload_sha256: c.payload.snapshot_payload_sha256.clone(),
                    step: c.payload.step,
                    scale_factor: c.payload.scale_factor,
                    redshift: c.payload.redshift,
                    cosmic_time_s: c.payload.cosmic_time_s,
                })
                .collect(),
            lineages: Vec::new(),
            snapshot_halos: Vec::new(),
            links: Vec::new(),
            events: Vec::new(),
            checksum_algorithm: "sha256-canonical-json".to_owned(),
            lineage_sha256: String::new(),
        };
        let mut next_id = 1u64;
        let mut previous: Vec<SnapshotHaloRef> = Vec::new();
        let mut previous_catalog_index = 0usize;
        for (ci, catalog) in ordered.iter().enumerate() {
            let mut current: Vec<SnapshotHaloRef> = catalog
                .payload
                .halos
                .iter()
                .map(|h| SnapshotHaloRef {
                    catalog_index: ci,
                    halo_id: h.id.get(),
                    lineage_id: 0,
                    mass_kg: h.mass_kg,
                    particle_count: h.particle_count,
                    center_of_mass_m: h.center_of_mass_m.to_array(),
                    virial_radius_proxy_proper_m: h.virial_radius_proxy_proper_m,
                    bulk_peculiar_velocity_m_s: Some(h.bulk_peculiar_velocity_m_s.to_array()),
                    member_ids: h.member_ids.clone().unwrap_or_default(),
                })
                .collect();
            current.sort_by_key(|h| h.halo_id);
            if current.is_empty() {
                if !previous.is_empty() {
                    output.events.push(LineageEvent {
                        kind: LineageEventKind::TemporaryDisappearance,
                        from_step: ordered[previous_catalog_index].payload.step,
                        to_step: catalog.payload.step,
                        progenitor_halos: previous.iter().map(|h| (h.catalog_index, h.halo_id)).collect(),
                        descendant_halos: vec![],
                        note: "no halos detected at this sampled catalog; prior lineages retained for a possible later re-detection".into(),
                    });
                }
                continue;
            }
            if ci == 0 || previous.is_empty() {
                for h in &mut current {
                    h.lineage_id = allocate(&mut next_id)?;
                    output.lineages.push(LineageRecord {
                        id: h.lineage_id,
                        first_step: catalog.payload.step,
                    });
                }
            } else {
                let mut pair_counts: BTreeMap<(usize, usize), usize> = BTreeMap::new();
                let mut prev_index: BTreeMap<ParticleId, usize> = BTreeMap::new();
                let mut curr_index: BTreeMap<ParticleId, usize> = BTreeMap::new();
                for (i, h) in previous.iter().enumerate() {
                    for id in &h.member_ids {
                        prev_index.insert(*id, i);
                    }
                }
                for (i, h) in current.iter().enumerate() {
                    for id in &h.member_ids {
                        curr_index.insert(*id, i);
                    }
                }
                for (id, pi) in &prev_index {
                    if let Some(ni) = curr_index.get(id) {
                        *pair_counts.entry((*pi, *ni)).or_default() += 1;
                    }
                }
                let mut pdeg = vec![0usize; previous.len()];
                let mut ndeg = vec![0usize; current.len()];
                for &(pi, ni) in pair_counts.keys() {
                    pdeg[pi] += 1;
                    ndeg[ni] += 1;
                }
                let mut best_by_child: Vec<Vec<(usize, usize)>> = vec![Vec::new(); current.len()];
                let mut best_by_parent: Vec<Vec<(usize, usize)>> = vec![Vec::new(); previous.len()];
                for (&(pi, ni), &shared) in &pair_counts {
                    let np = previous[pi].member_ids.len();
                    let nn = current[ni].member_ids.len();
                    let merit = (shared as f64).powi(2) / (np as f64 * nn as f64);
                    let uncertain = pdeg[pi] > 1 || ndeg[ni] > 1;
                    output.links.push(OverlapLink {
                        progenitor_catalog_index: previous[pi].catalog_index,
                        progenitor_halo_id: previous[pi].halo_id,
                        descendant_catalog_index: ci,
                        descendant_halo_id: current[ni].halo_id,
                        shared_particles: shared,
                        progenitor_fraction: shared as f64 / np as f64,
                        descendant_fraction: shared as f64 / nn as f64,
                        merit,
                        uncertain,
                    });
                    best_by_child[ni].push((pi, shared));
                    best_by_parent[pi].push((ni, shared));
                }
                for v in &mut best_by_child {
                    v.sort_by(|a, b| {
                        b.1.cmp(&a.1)
                            .then_with(|| previous[a.0].halo_id.cmp(&previous[b.0].halo_id))
                    });
                }
                for v in &mut best_by_parent {
                    v.sort_by(|a, b| {
                        b.1.cmp(&a.1)
                            .then_with(|| current[a.0].halo_id.cmp(&current[b.0].halo_id))
                    });
                }
                // A unique strongest child inherits its parent's lineage. Other
                // split descendants receive new identities but keep every edge.
                // Equal strongest overlaps remain explicitly unresolved.
                for ni in 0..current.len() {
                    if let Some(&(pi, score)) = best_by_child[ni].first() {
                        let child_tied = best_by_child[ni].get(1).is_some_and(|x| x.1 == score);
                        let parent_children = &best_by_parent[pi];
                        let parent_tied = parent_children
                            .get(1)
                            .is_some_and(|x| x.1 == parent_children[0].1);
                        let is_parent_main_child =
                            parent_children.first().is_some_and(|x| x.0 == ni);
                        if !child_tied && !parent_tied && is_parent_main_child {
                            current[ni].lineage_id = previous[pi].lineage_id;
                        }
                    }
                    if current[ni].lineage_id == 0 {
                        let id = allocate(&mut next_id)?;
                        current[ni].lineage_id = id;
                        output.lineages.push(LineageRecord {
                            id,
                            first_step: catalog.payload.step,
                        });
                    }
                }
                for (pi, children) in best_by_parent.iter().enumerate() {
                    if children.len() > 1 {
                        output.events.push(LineageEvent {kind:LineageEventKind::Fragmentation,from_step:ordered[previous_catalog_index].payload.step,to_step:catalog.payload.step,
                        progenitor_halos:vec![(previous[pi].catalog_index,previous[pi].halo_id)],descendant_halos:children.iter().map(|(ni,_)|(ci,current[*ni].halo_id)).collect(),note:"FoF membership split across multiple detected groups; not a physical destruction claim".into()});
                    }
                }
                for (ni, parents) in best_by_child.iter().enumerate() {
                    if parents.len() > 1 {
                        output.events.push(LineageEvent {kind:LineageEventKind::Merger,from_step:ordered[previous_catalog_index].payload.step,to_step:catalog.payload.step,
                        progenitor_halos:parents.iter().map(|(pi,_)|(previous[*pi].catalog_index,previous[*pi].halo_id)).collect(),descendant_halos:vec![(ci,current[ni].halo_id)],note:"multiple detected progenitor memberships contribute; this does not assert a galaxy merger".into()});
                    }
                    if parents.len() > 1 && parents[0].1 == parents[1].1 {
                        output.events.push(LineageEvent {kind:LineageEventKind::UncertainMatch,from_step:ordered[previous_catalog_index].payload.step,to_step:catalog.payload.step,
                        progenitor_halos:parents.iter().map(|(pi,_)|(previous[*pi].catalog_index,previous[*pi].halo_id)).collect(),descendant_halos:vec![(ci,current[ni].halo_id)],note:"equal strongest shared-particle counts; no progenitor identity forced".into()});
                    }
                }
            }
            output.snapshot_halos.extend(current.clone());
            previous = current;
            previous_catalog_index = ci;
        }
        output.links.sort_by_key(|l| {
            (
                l.descendant_catalog_index,
                l.descendant_halo_id,
                l.progenitor_catalog_index,
                l.progenitor_halo_id,
            )
        });
        output.seal()?;
        Ok(output)
    }
    /// Recomputes the digest after canonical serialization.
    pub fn seal(&mut self) -> Result<(), StructureError> {
        self.lineage_sha256.clear();
        self.lineage_sha256 =
            hash_canonical_json(self, "halo lineage").map_err(|e| bad(e.to_string()))?;
        Ok(())
    }
    /// Saves the lineage using atomic storage writes.
    pub fn save_atomic(
        &self,
        path: &Path,
        policy: WritePolicy,
    ) -> Result<WriteOutcome, StructureError> {
        let bytes = serde_json::to_vec_pretty(self).map_err(|e| bad(e.to_string()))?;
        let backup = write_bytes_atomic(path, &bytes, policy).map_err(|e| bad(e.to_string()))?;
        Ok(WriteOutcome {
            path: path.to_path_buf(),
            backup_path: backup,
            bytes_written: bytes.len(),
            payload_sha256: self.lineage_sha256.clone(),
        })
    }
    /// Loads and verifies a persisted lineage record.
    pub fn load(path: &Path) -> Result<Self, StructureError> {
        let raw = fs::read(path).map_err(|e| bad(e.to_string()))?;
        let mut v: Self = serde_json::from_slice(&raw).map_err(|e| bad(e.to_string()))?;
        if v.format_version != HALO_LINEAGE_FORMAT_VERSION {
            return Err(bad("unsupported lineage format version"));
        }
        let expected = v.lineage_sha256.clone();
        v.lineage_sha256.clear();
        let actual = hash_canonical_json(&v, "halo lineage").map_err(|e| bad(e.to_string()))?;
        v.lineage_sha256 = expected.clone();
        if actual != expected {
            return Err(bad("lineage checksum mismatch"));
        }
        Ok(v)
    }
}
fn allocate(next: &mut u64) -> Result<u64, StructureError> {
    let n = *next;
    *next = next
        .checked_add(1)
        .ok_or_else(|| bad("lineage ID exhausted"))?;
    Ok(n)
}
fn bad(s: impl Into<String>) -> StructureError {
    StructureError::InvalidParameters(s.into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::load_halo_catalog;
    use cosmogenesis_core::{HaloId, ParticleId};

    fn source() -> HaloCatalogV1 {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../runs/structure_resolution/planck16/halos_z0_b02_min10.json");
        load_halo_catalog(&root).expect("checked-in FoF catalog")
    }
    fn catalog(step: u64, groups: &[&[u64]]) -> HaloCatalogV1 {
        let mut c = source();
        c.payload.step = step;
        c.payload.scale_factor = 1.0 + step as f64 * 0.001;
        c.payload.redshift = Some(1.0 / c.payload.scale_factor - 1.0);
        c.payload.halos.clear();
        for (i, ids) in groups.iter().enumerate() {
            let mut h = source().payload.halos[0].clone();
            h.id = HaloId::new(i as u64);
            h.member_ids = Some(ids.iter().copied().map(ParticleId::new).collect());
            h.particle_count = ids.len();
            h.min_particle_id = ParticleId::new(*ids.iter().min().unwrap_or(&0));
            c.payload.halos.push(h);
        }
        c.payload.total_fof_groups_before_bound_filter = c.payload.halos.len();
        c.payload.bound_halo_count = c.payload.halos.len();
        c.payload.unassessed_binding_count = 0;
        HaloCatalogV1::seal(c.payload).unwrap()
    }
    #[test]
    fn measured_data_builds_and_retains_empty_epoch_disappearance_then_redetection() {
        let base = source();
        let mut base = base;
        base.payload.step = 109;
        base = HaloCatalogV1::seal(base.payload).unwrap();
        let mut empty = base.clone();
        empty.payload.step = 144;
        empty.payload.scale_factor = 1.0 / 3.0;
        empty.payload.redshift = Some(2.0);
        empty.payload.halos.clear();
        empty = HaloCatalogV1::seal(empty.payload).unwrap();
        let later = catalog(201, &[&[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]]);
        let result = HaloLineageV1::build(&[later, empty, base]).unwrap();
        assert_eq!(result.catalogs.len(), 3);
        assert!(
            result
                .events
                .iter()
                .any(|e| e.kind == LineageEventKind::TemporaryDisappearance)
        );
        assert!(!result.snapshot_halos.is_empty());
    }
    #[test]
    fn many_to_many_merger_and_fragmentation_are_explicit_and_scored() {
        let a = catalog(10, &[&[1, 2, 3, 4], &[5, 6, 7, 8]]);
        let b = catalog(20, &[&[1, 2, 5, 6], &[3, 4, 7, 8]]);
        let result = HaloLineageV1::build(&[a.clone(), b]).unwrap();
        assert_eq!(result.links.len(), 4);
        assert!(
            result
                .links
                .iter()
                .all(|e| e.shared_particles == 2 && (e.merit - 0.25).abs() < 1e-12 && e.uncertain)
        );
        assert!(
            result
                .events
                .iter()
                .any(|e| e.kind == LineageEventKind::Merger)
        );
        assert!(
            result
                .events
                .iter()
                .any(|e| e.kind == LineageEventKind::Fragmentation)
        );
        assert!(
            result
                .events
                .iter()
                .any(|e| e.kind == LineageEventKind::UncertainMatch)
        );
        let parents: BTreeSet<u64> = result.snapshot_halos[..2]
            .iter()
            .map(|h| h.lineage_id)
            .collect();
        assert!(
            result.snapshot_halos[2..]
                .iter()
                .all(|h| !parents.contains(&h.lineage_id))
        );
    }
    #[test]
    fn split_keeps_main_descendant_identity_and_assigns_new_branch_identity() {
        let a = catalog(10, &[&[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]]);
        let b = catalog(20, &[&[1, 2, 3, 4, 5, 6], &[7, 8, 9]]);
        let out = HaloLineageV1::build(&[a, b]).unwrap();
        assert_eq!(out.links.len(), 2);
        assert_eq!(
            out.snapshot_halos[0].lineage_id,
            out.snapshot_halos[1].lineage_id
        );
        assert_ne!(
            out.snapshot_halos[0].lineage_id,
            out.snapshot_halos[2].lineage_id
        );
        assert!(
            out.events
                .iter()
                .any(|e| e.kind == LineageEventKind::Fragmentation)
        );
    }

    #[test]
    fn unambiguous_continuation_score_and_identity_are_stable() {
        let a = catalog(10, &[&[1, 2, 3, 4]]);
        let b = catalog(20, &[&[1, 2, 3, 4, 5, 6]]);
        let out = HaloLineageV1::build(&[b.clone(), a.clone()]).unwrap();
        assert_eq!(out.links.len(), 1);
        assert!((out.links[0].merit - 2.0 / 3.0).abs() < 1e-12);
        assert_eq!(
            out.snapshot_halos[0].lineage_id,
            out.snapshot_halos[1].lineage_id
        );
        let out2 = HaloLineageV1::build(&[a, b]).unwrap();
        assert_eq!(out, out2);
    }
    #[test]
    fn rejects_duplicate_particle_membership_and_incompatible_definitions() {
        let a = catalog(10, &[&[1, 2, 3], &[3, 4, 5]]);
        assert!(HaloLineageV1::build(&[a]).is_err());
        let a = catalog(10, &[&[1, 2, 3]]);
        let mut b = catalog(20, &[&[1, 2, 3]]);
        b.payload.params.min_particles += 1;
        let b = HaloCatalogV1::seal(b.payload).unwrap();
        assert!(HaloLineageV1::build(&[a, b]).is_err());
        let a = catalog(30, &[&[1, 2, 3]]);
        let mut b = catalog(40, &[&[1, 2, 3]]);
        b.payload.config_sha256 = "f".repeat(64);
        let b = HaloCatalogV1::seal(b.payload).unwrap();
        assert!(HaloLineageV1::build(&[a, b]).is_err());
    }
    #[test]
    fn empty_and_nonoverlap_catalogs_keep_prior_identity_as_history_only() {
        let a = catalog(10, &[&[1, 2, 3, 4]]);
        let empty = catalog(20, &[]);
        let b = catalog(30, &[&[20, 21, 22, 23]]);
        let out = HaloLineageV1::build(&[a, empty, b]).unwrap();
        assert_eq!(out.links.len(), 0);
        assert_eq!(out.lineages.len(), 2);
        assert!(
            out.events
                .iter()
                .any(|e| e.kind == LineageEventKind::TemporaryDisappearance)
        );
    }
    #[test]
    fn invalid_mass_and_missing_membership_are_rejected() {
        let mut bad_mass = catalog(10, &[&[1, 2, 3]]);
        bad_mass.payload.halos[0].mass_kg = f64::NAN;
        let bad_mass = HaloCatalogV1::seal(bad_mass.payload).unwrap();
        assert!(HaloLineageV1::build(&[bad_mass]).is_err());
        let mut missing = catalog(10, &[&[1, 2, 3]]);
        missing.payload.params.include_member_ids = false;
        missing.payload.halos[0].member_ids = None;
        let missing = HaloCatalogV1::seal(missing.payload).unwrap();
        assert!(HaloLineageV1::build(&[missing]).is_err());
    }
    #[test]
    fn mass_growth_is_retained_without_changing_snapshot_record_identity() {
        let a = catalog(10, &[&[1, 2, 3, 4]]);
        let mut b = catalog(20, &[&[1, 2, 3, 4, 5, 6]]);
        b.payload.halos[0].mass_kg *= 2.0;
        let b = HaloCatalogV1::seal(b.payload).unwrap();
        let out = HaloLineageV1::build(&[a, b]).unwrap();
        assert_eq!(
            out.snapshot_halos[0].lineage_id,
            out.snapshot_halos[1].lineage_id
        );
        assert!(out.snapshot_halos[1].mass_kg > out.snapshot_halos[0].mass_kg);
    }

    #[test]
    fn save_reload_preserves_identity_edges_and_provenance() {
        let out =
            HaloLineageV1::build(&[catalog(10, &[&[1, 2, 3]]), catalog(20, &[&[1, 2, 3, 4]])])
                .unwrap();
        let path = std::env::temp_dir().join(format!(
            "cosmogenesis-lineage-{}-{}.json",
            std::process::id(),
            out.lineage_sha256
        ));
        out.save_atomic(&path, WritePolicy::Overwrite).unwrap();
        let loaded = HaloLineageV1::load(&path).unwrap();
        let _ = fs::remove_file(&path);
        assert_eq!(loaded, out);
    }
}
