# Science Dependency Graph — Phase 0 Ground Truth

**Date:** 2026-12-19 · **Repo:** `55a776b`. Every edge below was verified by reading `Cargo.toml` dependency lists and `use` statements (executed `grep`); edges claimed in prior conversation that could not be verified are marked `UNVERIFIED` (none survived into this graph).

## 1. Crate dependency graph (compile-time, verified from Cargo.toml)

```
core ◄── cosmology ◄── matter
  ▲          ▲           ▲
  │          │           │
storage ─────┤           │
  ▲          │           │
  │          │           │
initial-conditions ──────┘        (uses cosmology params, core units)
  ▲
gravity ──► core, cosmology (drift/kick quadrature)
  ▲
engine ──► storage, gravity, cosmology, initial-conditions, core
  ▲            (optional) structure (PeriodicHaloDetection / detect_halos)
structure ──► core, cosmology (growth for EPS), storage (catalog schema)
  ▲
stars ──► core, cosmology, storage
galaxies ──► core, storage, stars? (reads shared state; direct dep verified in Cargo.toml)
geology ──► core, storage
planetary ──► core, storage
  ▲
universe ──► engine, structure, galaxies, stars, planetary, geology, storage, core
  ▲
viewer ──► universe, viz, storage
viz ──► core (no science imports)
cli ──► engine, storage, cosmology, initial-conditions, structure, universe, core
```

**Verified fact:** `cosmogenesis-universe` is the only crate that imports the subgrid layer (`galaxies`, `planetary`, `geology`, `stars`). Nothing below it knows about galaxies/planets. `viz` and `viewer` never feed data back into the engine (one-way, read-only).

## 2. Runtime data-flow graph (what actually consumes what)

```
[TOML config] --load_and_validate_config--> SimConfig
    │
    ├─► generate_initial_conditions ──► SnapshotEnvelopeV1 (IC, z_init)
    │        │
    │        ├─ transfer.rs: EisensteinHu98 (ω_b, ω_cdm, T_cmb, N_eff, Y_p)
    │        ├─ sigma8 normalization → primordial amplitude
    │        ├─ grf.rs: Hermitian GRF (ChaCha20, mode-keyed phases)
    │        └─ zeldovich3d.rs: 1LPT displacement + velocity = -H(a) f(a) D(a) s
    │
    ├─► Simulation::run
    │        ├─ timestep propose (fixed_dln_a | fixed_dt | adaptive CFL)
    │        ├─ solver.evaluate  ←── IsolatedDirect | Ewald | PM | P³M
    │        ├─ KDK kick/drift (comoving quadrature from cosmology crate)
    │        ├─ diagnostics (Layzer–Irvine, energy, NGP overdensity)
    │        ├─ events (TimestepClamped, HaloDetected, …) → EventLogV1
    │        └─ checkpoints → SnapshotEnvelopeV1 (0-ULP resume)
    │
    ├─► [universe_evolution] (optional) ──► UniverseCoupler
    │        ├─ HaloStructureOperator: EPS Monte-Carlo trees per host seed
    │        │      input: PowerLawVariance{σ8², m0=8e12, slope=1.0}  ← NOT the IC P(k)
    │        │      (optional ParkinsonCalibration — exists, default None)
    │        ├─ GalaxyOperator: one galaxy per host slot, HaloId::new(i+1)
    │        ├─ StellarPopulation: IMF + tracks + yields + winds
    │        ├─ PlanetaryOperator: MMSN disk → planetesimals → planets
    │        └─ ObservationOperator → ObservationExportV1
    │               (hosts/galaxies/planets: SpatialInfo::unplaced() + spatial_notes)
    │
    └─► structure (independent path)
             ├─ FoF (find_halos_in_snapshot) → HaloCatalogV1 (per snapshot only)
             └─ clustering: P(k) CIC ± interlaced → PowerSpectrumV1

FoF centers ──► observation.rs FofCenterOfMass ──► viewer placement (HALOS category)
EPS hosts   ──► observation.rs unplaced ──► viewer shows them as unplaced records
```

## 3. Broken / missing edges (science-chain gaps)

| Missing edge | Should connect | Current state | Phase |
| --- | --- | --- | --- |
| particle field → halo histories | FoF catalogs across snapshots (ID/membership linking) | absent — no cross-snapshot tracker in tree | 4 |
| halo histories → galaxies | `GalaxyOperator` host input | synthetic `HaloId::new(i+1)` + EPS trees | 4–7 |
| realized P(k) → tree variance | `MergerTreeConfig.variance` | `PowerLawVariance slope=1.0` placeholder | 1–2 |
| galaxies → particle field (spatial) | galaxy positions to FofCenterOfMass | `unplaced()` honest placeholder | 7–8 |
| hydro → particle field | `OperatorKind::Hydro` | enum name only, no-op | 6 |
| zoom levels → IC generator | nested grids | absent | 5 |
| P(k)_cross / r(k) | `clustering.rs` | absent (s3 SUPPORTING only) | 2–3 |

## 4. Consequence note (why the ordering matters)

The tree-variance edge (realized P(k) → EPS) is upstream of every subgrid claim: until it exists, galaxy counts, stellar masses, and planetary yields are draws from a **statistical** model whose input spectrum is not the simulated universe's spectrum (F9 in SCIENCE_ARCHITECTURE_AUDIT). The cross-snapshot edge (particle → halo history) is upstream of §6.2/§6.3 and is why the current merger trees must be labelled Monte-Carlo, never "measured". These two edges are the smallest scientifically meaningful first moves; everything in Phase 5+ (zoom, hydro, feedback) builds on top of them.
