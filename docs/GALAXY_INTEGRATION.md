# Milestone 1 — particle-derived galaxy integration

## Implemented adapter (in progress, not gate-complete)

`crates/cosmogenesis-universe/src/path_a.rs` adds `evolve_particle_galaxies` over `HaloLineageV1`. It is separate from `HaloStructureOperator`/`HaloDelta`, which remain statistical EPS Path B. The adapter iterates each persistent halo identity through actual sampled FoF states and reuses `cosmogenesis_galaxies::evolve_galaxy` with existing `Galaxy`, `HostHalo`, `GalaxyParams`, and IMF-yield enrichment model.

Host mass is converted from kg to solar masses; the catalog's proper virial-radius proxy is converted to kpc; redshift and cosmic time come from catalog provenance. The adapter rejects/omits invalid host inputs (non-positive/non-finite mass, unavailable/invalid radius or redshift) rather than manufacturing a default host. Semi-analytic baryon accretion is configured baryon fraction times positive sampled halo mass growth. The first detected sample creates an empty SAM state: absent prehistory does not get backfilled with invented growth. A missing cosmic timestamp does not trigger an evolution step. Host mass decrease does not create negative gas accretion.

Galaxy identity is deterministically keyed by persistent halo lineage ID. Halo merger events remain halo events: no `merge_galaxies` call is made, and no instantaneous galaxy merger, satellite population, offset, orbit, or morphology is synthesized. A central galaxy's sampled position follows the FoF mass-weighted COM, explicitly a halo-tracking approximation, not a resolved baryonic center or potential minimum. Peculiar velocity is copied from the FoF host where available.

`ParticleGalaxyHistoryV1` is versioned, content-digested, atomically saveable/loadable, and retains sampled states plus its source lineage digest. The `build_particle_history` example writes the two history files from seven compatible catalogs:

```sh
cargo run -p cosmogenesis-universe --example build_particle_history -- \
  runs/stage_d/planck16 /tmp/cosmogenesis-m1-history
```

`attach_particle_galaxies` appends only states matching the export's current snapshot provenance, adds a valid FoF parent reference, and labels Path A, central class, position provenance, sampled epoch, and source hashes. Snapshot matching prefers the exact snapshot digest and otherwise requires unique config digest + step + exact scale factor. The existing `ObjectRecord`/viewer scene path accepts these records without conflating them with EPS galaxies. Path A uses a reserved category-scoped Galaxy ID range beginning at 2^52, still within JavaScript's exact-integer range; collisions or unsafe overflow are rejected.

The viewer accepts the pair with `--halo-lineage <file> --path-a-galaxies <file>`. It attaches the current sampled galaxy state on startup/refresh when the live export matches a saved catalog. The inspector's “Load saved samples” action calls read-only `GET /api/trajectory?category=galaxy&id=…` and lists only recorded sample times and positions; the response explicitly says interpolation is none. Other categories and unrecorded IDs return an error; no curve or intermediate physics is generated.

## Tests currently present

- Actual checked-in seven-catalog build and Path A adapter execution.
- Host record, position provenance, sampled position update and peculiar velocity equality with actual FoF records.
- Invalid/missing host radius does not create a galaxy; missing velocity remains unavailable.
- Coordinate conversion `x_proper = a x_comoving`; no Hubble velocity is added.
- Versioned galaxy history save/reload and digest verification.
- Observation-export attachment checks actual FoF parent and approximation/source labels.
- Viewer app loads persisted records and includes current Path A galaxies; trajectory JSON exposes actual samples only.
- Viewer scene regression checks separate Galaxy identity, spatial placement and record provenance.

## Limitations / remaining work

The adapter is a library pathway over exported catalogs, not an online coupling inside the N-body step loop. The viewer can show a saved history only when the caller builds and passes both files. It updates only at available catalog samples; no intermediate physical states are calculated. In the supplied set z=20,10,5,2 have zero detected halos; first host detections occur at z=1.0, 0.5 and 0.0. The SAM cannot claim a galaxy formation time earlier than the first eligible sampled host state. Hydro remains a no-op and baryons are approximate SAM reservoirs. No satellite/subhalo system is provided.
