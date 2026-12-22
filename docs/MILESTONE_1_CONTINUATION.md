# Milestone 1 continuation record

**Historical resume:** current workspace at recorded local HEAD `4291ee5b6672db36a4030e21ba8e5a18ddf8c318` on branch `main`; parent implementation commit `c4dfeb2`; stabilization baseline `f1f79b3`. No remote Git actions.

> **Evidence refresh (2026-12-16):** Relevant targeted release suites now pass: cosmology/IC/gravity/engine 123 passed + 1 ignored; structure 39; universe 19; viewer UI consistency 19. The compiled particle-history example ran on the seven checked-in catalog epochs (40 halo states, 17 links, 3 events, 40 sampled Path A states). This does not supersede the open full-workspace, formatting/Clippy, six-resolution M1 acceptance, or complete M1 matrix gates. See `UNIVERSE_VALIDATION_MATRIX.md`.

## Already implemented (do not restart)

The c4dfeb2 change added particle-ID inverted-index FoF overlap lineage with persistent IDs, many-to-many links/events and persistence; separate particle-derived central SAM Path A and sampled galaxy-state history; observation export attachment; viewer load/inspection/trajectory endpoint; fixtures, tests and benchmark example. Current M1 report and validation log describe those results. Research docs/QA packages and M1 source reports are retained. By user request, generated UI screenshots, transcripts, summaries, and fixtures formerly under `reports/ui/` were removed; the optional session harness was moved to `tests/viewer/ui_review_session.py`. HEAD already contains c4dfeb2; no attempt to reapply it. This historical resume note no longer prohibits the requested cleanup.

## Known remaining gates from current M1 validation

- Complete the broader galaxy and milestone acceptance matrix; specifically strengthen missing-property/missing-input and identity/trajectory persistence coverage where tests do not yet exercise those cases.
- Re-run full workspace, formatting, strict clippy, six-resolution UI and fresh extraction after any additional source edits.
- Performance report has only new-pathway measurements (no comparable pre-change lineage/Path A baseline); do not claim a speedup.
- Online/live N-body lineage generation is not wired; current Path A consumes saved compatible catalogs. The catalog fixture has sparse nonempty states (z=1, 0.5, 0); no continuous physical trajectory or satellites are available.
- Keep claims and M1 completion state aligned; milestone remains in progress.

## Validation evidence already recorded (historical, not rerun on resume)

`docs/MILESTONE_1_VALIDATION.md` records 352 passed, 0 failed, 2 ignored across workspace tests; fmt/clippy pass; targeted lineage 9, FoF 11, Path A 6, viewer and checkpoint identity tests; 180 UI interactions across six viewports; browser Path A inspector smoke; benchmark and fresh package extraction check. These are prior recorded results, not results of the current resume session.

## Historical resume action and test attempts (superseded where noted above)

At that earlier resume point, inspection found stale status prose and the lineage status was corrected in `HALO_LINEAGE_DESIGN.md`. A workspace test and targeted lineage compile timed out during dependency compilation; a prior `cargo fmt --all --check` attempt lacked `cargo-fmt`. Those historical failures explain why the original validation report did not claim fresh results. The targeted release results in the 2026-12-16 refresh above supersede the old statement that no fresh tests had run; no full workspace/format/Clippy result is claimed. Package/extraction checks described in the older run log remain historical evidence only.
