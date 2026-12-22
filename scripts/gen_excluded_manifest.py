#!/usr/bin/env python3
"""Generates runs/structure_resolution/artifacts/excluded_from_arena.json.

Describes every scientific artifact that is EXCLUDED from the Arena source
package (Phase 3): relative path, size, SHA-256, experiment, configuration,
seed, and reproduction command. On-disk artifacts are hashed directly;
artifacts preserved only in the user backup are carried forward from
runs/structure_resolution/artifacts/manifest.json with their recorded hashes. Re-run this
script at any time to regenerate the manifest.
"""
import hashlib
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STAGE = os.path.join(ROOT, "runs", "structure_resolution")
CLI = "./target/debug/cosmogenesis   # or $CARGO_TARGET_DIR/debug/cosmogenesis"
SEED = "202604"

# Minimal representative fixture set kept inside the Arena package (the files
# the test suite reads). Everything else under runs/ is excluded.
FIXTURES = {
    "runs/structure_resolution/artifacts/manifest.json",
    "runs/structure_resolution/artifacts/excluded_from_arena.json",
    "runs/structure_resolution/planck16/z0.json",
    "runs/structure_resolution/planck16/z2.json",
    "runs/structure_resolution/planck16/z5.json",
    "runs/structure_resolution/control_zero/pklog_z0_g16.json",
    "runs/structure_resolution/control_zero/pklog_init_g16.json",
    "runs/structure_resolution/control_zero/halos.json",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def describe(rel):
    if rel.startswith("runs/demo/"):
        return ("phase_demo", "configs/planck_lcdm_box.toml (demo defaults)",
                f"{CLI} run --config <demo config> --out runs/demo")
    if "control_zero" in rel:
        return ("stage_d_zero_control",
                "configs/experiments/structure_resolution/control_zero.toml",
                f"{CLI} run --config configs/experiments/structure_resolution/control_zero.toml --steps 201 --out runs/structure_resolution/control_zero")
    if "pklog" in rel:
        return ("stage_d_planck16_power", "configs/planck_lcdm_box.toml",
                f"{CLI} power-spectrum runs/structure_resolution/planck16/<checkpoint>.json --grid 16 --bins 8 --json")
    if "halos" in rel or "halo_events" in rel:
        return ("stage_d_planck16_halos", "configs/planck_lcdm_box.toml",
                f"{CLI} halos runs/structure_resolution/planck16/z0.json --linking-length-b 0.2 --min-particles <m> --output <path> --overwrite")
    if "events" in rel:
        return ("stage_d_planck16_events", "configs/planck_lcdm_box.toml",
                f"{CLI} run --config configs/planck_lcdm_box.toml --steps 201 --checkpoint-every 32 --out runs/structure_resolution/planck16")
    return ("stage_d_planck16", "configs/planck_lcdm_box.toml",
            f"{CLI} run --config configs/planck_lcdm_box.toml --steps 201 --checkpoint-every 32 --out runs/structure_resolution/planck16")


entries = []
# 1. on-disk artifacts under runs/ not in the fixture set
for dirpath, _dirs, files in os.walk(os.path.join(ROOT, "runs")):
    for name in sorted(files):
        full = os.path.join(dirpath, name)
        rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
        if rel in FIXTURES:
            continue
        exp, cfg, regen = describe(rel)
        entries.append({
            "path": rel,
            "status": "excluded_from_arena_package (present in workspace)",
            "bytes": os.path.getsize(full),
            "sha256": sha256(full),
            "experiment": exp,
            "configuration": cfg,
            "seed": SEED,
            "reproduction": regen,
        })

# 2. backed-up artifacts (removed from disk in the storage cleanup; hashes and
#    regen commands were recorded first) — identified for exclusion traceability.
manifest_path = os.path.join(STAGE, "artifacts", "manifest.json")
with open(manifest_path) as f:
    m = json.load(f)
for e in m["entries"]:
    if not e.get("local_only"):
        continue
    if os.path.isfile(os.path.join(ROOT, e["path"])):
        continue  # already covered above if still on disk
    entries.append({
        "path": e["path"],
        "status": "excluded_from_arena_package (user backup only; hash recorded)",
        "bytes": e["bytes"],
        "sha256": e["sha256"],
        "experiment": e.get("note", ""),
        "configuration": e.get("config", ""),
        "seed": e.get("seed", ""),
        "reproduction": e.get("regen", ""),
    })

out = os.path.join(STAGE, "artifacts", "excluded_from_arena.json")
doc = {
    "schema": "cosmogenesis.arena_excluded_artifacts.v1",
    "purpose": ("Identifies the local scientific evidence excluded from the "
                "Arena source package. The package keeps only the minimal "
                "representative test fixtures; every artifact below remains "
                "available in the workspace or the user backup with its "
                "SHA-256 and reproduction command."),
    "fixture_set_kept_in_package": sorted(FIXTURES),
    "entries": entries,
}
with open(out, "w") as f:
    json.dump(doc, f, indent=1)
print(f"excluded manifest: {len(entries)} entries -> {os.path.relpath(out, ROOT)}")
sys.exit(0)
