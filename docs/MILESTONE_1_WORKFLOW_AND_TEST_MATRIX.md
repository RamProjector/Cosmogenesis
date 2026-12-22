# Milestone 1 post-snapshot workflow and test coverage

## Reproducible post-snapshot Path A workflow

Path A is an **offline postprocessing** route, not live coupling inside the N-body timestep loop. Catalogs must share simulation/config identity, FoF parameters, particle counts and coordinate domain, and include complete memberships.

From the repository root, with Rust dependencies available:

```bash
scripts/run_path_a_viewer.sh \
  runs/stage_d/planck16 \
  /tmp/cosmogenesis-path-a \
  configs/planck_lcdm_box.toml \
  runs/stage_d/planck16/z0.json \
  8787
```

The script runs the existing `build_particle_history` example, which reads these seven files in order: `halos_z20_b02_min10.json`, `halos_z10_b02_min10.json`, `halos_z5_b02_min10.json`, `halos_z2_b02_min10.json`, `halos_z1_b02_min10.json`, `halos_z0.5_b02_min10.json`, `halos_z0_b02_min10.json`. It writes `halo-lineage.json` and `path-a-galaxies.json`, prints each input path/step/redshift/halo count plus generated halo-state/link/event and galaxy-state counts, then launches the existing viewer with the matching current snapshot and persisted histories. Change the current snapshot argument to another sampled epoch only when its provenance exactly matches the lineage catalog; `--from` is the current viewer state, not a source for rebuilding history. The viewer can then be browsed at the selected port.

Expected properties of the checked-in sample: seven catalogs with halo counts `0, 0, 0, 0, 5, 12, 23` at redshift `20, 10, 5, 2, 1, 0.5, 0`; 40 recorded halo states are derived from the nonempty catalogs. No missing high-redshift state is imputed. Motion is host-FoF-center tracking at sampled states with available peculiar velocity; no interpolated position is claimed as simulated.

## Galaxy state semantics added for viewer honesty

Path A emits a model record only for a lineage sample with valid positive finite halo mass, valid positive finite proper virial-radius proxy, and a redshift. It labels the record state as one of:

- `initialized_zero_baryon_model`: the SAM state is initialized but currently has no modeled gas or stars; not evidence for a luminous galaxy.
- `modeled_gas_reservoirs_no_stellar_content`: SAM gas is present but modeled stellar mass is zero; not a detected luminous object.
- `modeled_stellar_content`: modeled stellar mass is positive; still a semi-analytic prediction, not observed light or resolved baryons.

Missing host prerequisites produce no galaxy-model state; the FoF halo remains inspectable. The existing SAM assumptions, including accretion from positive measured halo mass growth multiplied by configured baryon fraction and single-zone prescriptions, remain in force.

## Coverage matrix (current code/tests; fresh execution status is in `MILESTONE_1_VALIDATION.md`)

| Required behavior | Existing/new coverage | Test assertion / evidence | Status |
|---|---|---|---|
| Valid particle-derived host | `path_a::tests::particle_derived_galaxies_use_real_hosts_and_saved_sampled_states` | Output host IDs, catalog index, mass and position map to actual lineage state | Covered |
| Stable galaxy identity | Same-lineage grouping tests and history round-trip | ID is lineage-keyed and unchanged across samples/save-load | Covered |
| Correct lineage association | Path A host mapping and observation adapter test | `host_lineage_id` equals source lineage ID; host record is parent | Covered |
| Correct snapshot-local host | Adapter/history test | Catalog index + FoF record ID match sample epoch | Covered |
| Positive halo mass growth | Existing actual-catalog evolution path | Model evolves over positive time and positive ΔM; exact growth gas inputs not exposed as a direct assertion | Partial; add explicit synthetic test |
| Zero/negative mass growth | Existing implementation clamps accretion to `max(ΔM,0)` | No negative accretion passed to SAM; not isolated by direct test | Partial; add explicit synthetic test |
| Invalid host mass | Lineage builder rejects nonpositive/nonfinite mass (`lineage` invalid-data test) | Build errors before SAM | Covered at lineage gate |
| Missing/invalid virial radius | `unavailable_host_radius_or_velocity_remains_unavailable` | No Path A record for lineage when radius missing | Covered; add explicit nonfinite/zero variants if test matrix requires each boundary |
| Missing redshift | Implementation skips SAM host; no focused test yet | No record should be emitted | Missing focused test |
| Missing cosmic timestamp | Implementation preserves state but does not evolve without positive timed interval; no focused assertion yet | Verify state remains defined and no false SFR/timestep claim | Missing focused test |
| Position and velocity consistency | Sampled host state test | Exact equality to FoF COM and peculiar velocity | Covered |
| Coordinate conversion / expansion | `comoving_conversion_is_not_a_physical_update_or_hubble_velocity` | `x_phys=a x_com`; no Hubble velocity added | Covered; no independent orbital dynamics in M1 |
| Save/reload integrity/provenance | Galaxy history checksum round-trip; lineage digest source validation in viewer | Equality and digest tie | Covered |
| Merger/fragmentation / gaps | `lineage::tests` synthetic graph tests | Multi-edge merger, fragmentation, ambiguity, gap/re-detection preserved | Covered; see lineage 9-test suite |
| Galaxy merger after halo merger | SAM Path A does not call `merge_galaxies`; viewer identity keyed per lineage | No fabricated galaxy merger; no explicit dedicated integration assertion yet | Partial |
| Thread independence | Path A loops deterministically, no parallel iterator/task API; overlap build uses ordered collections | Not applicable: current Path A and lineage build are single-threaded | N/A, not missing concurrency test |
| Viewer selection/trajectory | Existing viewer app tests plus stored browser evidence | Separate Galaxy object; sampled trajectory endpoint says no interpolation | Prior evidence; rerun required after state-label source change |

This matrix identifies targeted closure tests still needed. It is not a claim that every row passed in this session.
