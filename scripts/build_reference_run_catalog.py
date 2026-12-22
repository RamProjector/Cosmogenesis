#!/usr/bin/env python3
"""Build a compact, derived catalog of archived EH98/CAMB/CLASS runs.

Raw CSV curves and per-run JSON provenance remain untouched. This catalog is
only a navigational summary; it is regenerated from metadata with
`python scripts/build_reference_run_catalog.py`.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path("reports/reference/eh98_camb")
OUTPUT = ROOT / "REFERENCE_RUN_CATALOG.csv"
FIELDS = [
    "run_id", "format", "reference", "reference_version", "k_samples",
    "max_abs_EH98_over_reference_Pk_relative",
    "max_abs_CLASS_over_CAMB_Pk_relative",
    "max_abs_EH98_over_CLASS_Pk_relative",
    "max_abs_CLASS_over_CAMB_H_relative",
    "max_abs_CLASS_over_CAMB_chi_relative_z_gt_0",
    "max_abs_CLASS_over_CAMB_growth_relative",
    "max_abs_D_A_identity_residual_Mpc", "pk_precision_per_decade",
    "bao_precision_per_decade", "metadata_json", "metadata_sha256",
    "pk_curve_csv", "background_csv", "interpretation",
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    rows: list[dict[str, object]] = []
    for path in sorted(ROOT.glob("*.json")):
        data = json.loads(path.read_text())
        fmt = data.get("format", "")
        if fmt == "cosmogenesis.ic_field_diagnostics.v1":
            continue
        comparison = data.get("comparison", {})
        class_data = data.get("class", {})
        parameters = class_data.get("parameters", {})
        reference = data.get("reference", {})
        outputs = data.get("outputs", {})
        csv_path = data.get("csv_path", "")
        if fmt == "cosmogenesis.class_eh98_camb_reference.v1":
            ref_name, ref_version = "CAMB", "2.0.5"
            eh98_ref = None
            class_camb = comparison.get("max_abs_CLASS_over_CAMB_Pk_relative")
            eh98_class = comparison.get("max_abs_EH98_over_CLASS_Pk_relative")
            sample_count = comparison.get("k_samples")
            pk_curve = outputs.get("pk_csv", "")
            background = outputs.get("background_csv", "")
        elif fmt == "cosmogenesis.eh98_camb_linear_pk_comparison.v1":
            ref_name = reference.get("code", "")
            ref_version = reference.get("version", "")
            eh98_ref = comparison.get("max_abs_relative_residual")
            class_camb = eh98_class = None
            sample_count = comparison.get("samples")
            pk_curve = csv_path
            background = ""
        elif fmt == "cosmogenesis.class_curvature_geometry.v1":
            ref_name, ref_version = "CLASS geometry identity", data.get("class_version", "")
            eh98_ref = class_camb = eh98_class = None
            sample_count = data.get("rows")
            pk_curve = ""
            background = "reports/reference/eh98_camb/class_curvature_geometry_v3.4.5.csv"
        elif fmt == "cosmogenesis.flrw_background_growth_camb_comparison.v1":
            ref_name, ref_version = "CAMB background", "2.0.5"
            eh98_ref = class_camb = eh98_class = None
            sample_count = None
            pk_curve = ""
            background = data.get("csv_path", data.get("output_csv", ""))
        else:
            continue
        rows.append({
            "run_id": path.stem,
            "format": fmt,
            "reference": ref_name,
            "reference_version": ref_version,
            "k_samples": sample_count,
            "max_abs_EH98_over_reference_Pk_relative": eh98_ref,
            "max_abs_CLASS_over_CAMB_Pk_relative": class_camb,
            "max_abs_EH98_over_CLASS_Pk_relative": eh98_class,
            "max_abs_CLASS_over_CAMB_H_relative": comparison.get("max_abs_CLASS_over_CAMB_H_relative"),
            "max_abs_CLASS_over_CAMB_chi_relative_z_gt_0": comparison.get("max_abs_CLASS_over_CAMB_chi_relative_z_gt_0"),
            "max_abs_CLASS_over_CAMB_growth_relative": comparison.get("max_abs_CLASS_over_CAMB_growth_k001_relative"),
            "max_abs_D_A_identity_residual_Mpc": data.get("max_abs_D_A_identity_residual_Mpc"),
            "pk_precision_per_decade": parameters.get("k_scalar_k_per_decade_for_pk"),
            "bao_precision_per_decade": parameters.get("k_scalar_k_per_decade_for_bao"),
            "metadata_json": str(path),
            "metadata_sha256": sha256(path),
            "pk_curve_csv": pk_curve,
            "background_csv": background,
            "interpretation": data.get("classification", "diagnostic only; see metadata caveat"),
        })
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"cataloged {len(rows)} runs -> {OUTPUT}")


if __name__ == "__main__":
    main()
