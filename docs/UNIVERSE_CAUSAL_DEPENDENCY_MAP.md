# COSMOGENESIS — Causal Dependency Map

**Source audit:** 2026-12-16. Solid lines below describe implemented data dependencies; dotted lines are desired but not currently functional.

```text
Reference cosmology (FLRW; homogeneous radiation + Λ assumptions)
    ↓
EH98 analytic transfer + σ8 + deterministic Gaussian modes
    ↓ 1LPT / Zel'dovich at finite z_i
Collisionless particle state (periodic comoving box)
    ↓ KDK + Ewald / PM / P³M
Snapshot particles → per-snapshot FoF memberships and halo summaries
    ↓ shared ParticleId overlap, among supplied compatible catalog epochs
Sampled halo lineages (many-to-many links; event annotations)
    ↓ measured halo mass/redshift/radius/time samples
Path A central single-zone semi-analytic reservoirs (model labels + provenance)
    ↓ observation adapter / viewer (read-only sampled states)

Desired, not connected production path:
FoF/gravity → gas hydro → cooling/chemistry/radiation → star formation/feedback
→ stellar populations and yields → baryon/metal return → galaxy evolution
→ host-linked stars/disks → planetary formation → interior/geology
```

## What is causal today

- Initial particles are made from the configured transfer/statistical IC pathway, not hand-positioned galaxy sprites. The project models a finite numerical volume.
- Gravity evolves particle state independently of camera/rendering.
- FoF uses evolved particles at snapshots; lineage requires compatible catalog membership IDs. It links only supplied epochs and keeps ambiguity/events rather than interpolating physical trajectories.
- Path A consumes those sampled host values and runs a semi-analytic model. It does not consume resolved gas, does not create satellites or galaxy mergers, and only reports sampled host-centre tracking.
- The viewer displays/export records from engine/catalog/model pathways; visual presence is not proof of a resolved object.

## Missing causal edges

1. No functioning gas solver receives halo environments or evolves gas state.
2. No cooling/chemistry/radiative-transfer path evolves that gas.
3. Existing star/stellar-population modules are not shown to originate from a functioning gas-star-formation chain.
4. Path A is an offline post-snapshot pipeline, not the live N-body loop.
5. No verified path connects a specific formed star to a planetary disk, planet, or geological history.
6. A semi-analytic SMBH reservoir is not a causal black-hole seed/accretion/AGN gas-feedback implementation.

Each new edge needs an explicit input schema, conservation/provenance rules, output fidelity label, persisted identity, tests, and independent reference acceptance before it can be called connected.
