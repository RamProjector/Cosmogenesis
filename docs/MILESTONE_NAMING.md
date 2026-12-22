# Milestone naming and compatibility policy

**Effective:** 2026-12-16. This policy replaces alphabetic stage labels in current planning and user-facing summaries. Historical reports keep their original titles where needed for evidence provenance.

## Current descriptive milestone names

| Name | Scope and acceptance boundary |
|---|---|
| Lattice and baseline cosmology | Background model, units, basic particle initialization, and baseline checks. |
| Cosmological initial conditions and collisionless dynamics | Transfer/initial-condition generation, collisionless integration, halo finding, and power diagnostics. |
| Interactive CPU-rendered viewer | Read-only presentation, navigation, inspection, and live synchronization. UI quality does not certify physical accuracy. |
| Structure formation and resolution validation | Evolved structure, mass/spatial/force resolution, controls, convergence, and evidence-backed scientific limits. |
| Application hardening and distribution | Packaging, restart/recovery, usability, security, and release reproducibility. |

These names describe project areas, not claims that their acceptance gates passed. The authoritative research sequence is the numbered priority/work-package roadmap in `UNIVERSE_IMPLEMENTATION_ROADMAP.md`; keep direct/resolved, effective/subgrid, and statistical outputs distinct.

## Retired labels and identifiers

Alphabetic `Stage A` through `Stage E` are not current public milestone names. They may appear in historical quotations or in stable implementation identifiers such as `stage_d` paths, filenames, test targets, and artifact manifests. Such identifiers are compatibility data, not endorsed taxonomy. Preserve old paths until a versioned migration supplies aliases/readers and updates all fixtures, scripts, docs, and artifact provenance atomically.

Likewise, use descriptive capability/work-package names in new docs instead of introducing new alphabetic stages. The lexical audit still finds 191 explicit `Stage A`–`Stage E` mentions across 85 source, test, and historical-document files; these mostly point to old directive sections and prior validation records. Current README and roadmap section headings have been changed to descriptive terms. The remaining references are retained only where they identify historical requirements/evidence; continue removing them as those files are edited, but do not rewrite archived claims in a way that obscures provenance. Add a historical qualifier when a remaining mention could be mistaken for the current taxonomy.

## UI review artifact policy

Production UI source belongs under `crates/cosmogenesis-viewer/`; the optional Playwright review harness belongs under `tests/viewer/ui_review_session.py`. It writes generated screenshots/transcripts to `/tmp/cosmogenesis-ui-review` by default. Persistent screenshot/report bundles require an explicit review purpose and approval. The former `reports/ui/` evidence directory was removed at user request; historical UI test counts in documents are reported history, not present artifact proof.
