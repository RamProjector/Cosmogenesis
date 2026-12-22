#!/usr/bin/env python3
"""Finite-grid geometry check of pinned CLASS radial/transverse distances.

Research diagnostic only; checks CLASS's radial chi and angular-distance APIs
against the FLRW S_k(chi) identity for open, flat, and closed trial cosmologies.
It is not a COSMOGENESIS science-acceptance test.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import platform
import sys
from pathlib import Path
from urllib.parse import unquote, urlparse

COMMIT = "9c8c7f6fa9db61d82859cd381b62ecfd360eb554"
C_KM_S = 299_792.458
CURVATURES = (-0.01, 0.0, 0.01)
REDSHIFTS = (0.5, 1.0, 2.0, 3.0)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def transverse_distance(chi_mpc: float, omega_k: float, h0: float) -> float:
    """FLRW D_M = S_k(chi), using H0/c to form the curvature scale."""
    if omega_k == 0.0:
        return chi_mpc
    beta = math.sqrt(abs(omega_k)) * h0 / C_KM_S  # Mpc^-1
    argument = beta * chi_mpc
    if omega_k > 0.0:  # open, negatively curved spatial slices
        return math.sinh(argument) / beta
    return math.sin(argument) / beta  # closed, positively curved slices


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--class-source", type=Path, required=True)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    args = parser.parse_args()
    source = args.class_source.resolve()
    csv_path = args.csv.resolve()
    metadata_path = args.metadata.resolve()
    if csv_path == metadata_path:
        parser.error("--csv and --metadata must name different files")
    if not args.class_source.is_dir():
        raise SystemExit(f"CLASS source checkout not found: {source}")
    if any(path.is_relative_to(source) for path in (csv_path, metadata_path)):
        parser.error("output files must not be placed inside the pinned CLASS source checkout")
    import subprocess
    revision = subprocess.run(["git", "-C", str(source), "rev-parse", "HEAD"], capture_output=True, text=True)
    if revision.returncode or revision.stdout.strip() != COMMIT:
        raise SystemExit(f"CLASS checkout must be pinned at {COMMIT}; got {revision.stdout.strip() or revision.stderr.strip()}")
    wrapper = source / "python/classy/classy.py"
    if not wrapper.is_file():
        raise SystemExit(f"missing CLASS wrapper source: {wrapper}")
    try:
        import classy
        from classy import Class
        dist = importlib.metadata.distribution("classy")
        direct_url = json.loads(dist.read_text("direct_url.json") or "{}")
        installed_source = Path(unquote(urlparse(direct_url.get("url", "")).path)).resolve()
    except (ImportError, importlib.metadata.PackageNotFoundError, json.JSONDecodeError, OSError, ValueError) as exc:
        raise SystemExit(f"cannot verify installed pinned CLASS: {exc}") from exc
    if classy.__version__ != "v3.4.5" or installed_source != source:
        raise SystemExit(f"expected classy v3.4.5 from {source}; got {classy.__version__} from {installed_source}")

    rows: list[dict[str, float]] = []
    max_abs_identity = 0.0
    for omega_k in CURVATURES:
        cosmo = Class()
        try:
            cosmo.set({"h": 0.674, "Omega_b": 0.0493, "Omega_cdm": 0.2657,
                       "Omega_k": omega_k, "T_cmb": 2.72548, "Neff": 3.046,
                       "N_ncdm": 0, "output": "mPk", "P_k_max_1/Mpc": 0.1,
                       "z_max_pk": max(REDSHIFTS) + 1})
            cosmo.compute()
            h0 = float(cosmo.get_current_derived_parameters(["H0"])["H0"])
            for z in REDSHIFTS:
                chi = float(cosmo.comoving_distance(z))
                d_m = transverse_distance(chi, omega_k, h0)
                d_a = float(cosmo.angular_distance(z))
                d_a_expected = d_m / (1.0 + z)
                residual = d_a - d_a_expected
                if not all(math.isfinite(value) for value in (chi, d_m, d_a, residual)):
                    raise SystemExit(f"non-finite distance returned for Omega_k={omega_k}, z={z}")
                max_abs_identity = max(max_abs_identity, abs(residual))
                rows.append({"Omega_k": omega_k, "redshift": z, "H0_km_s_Mpc": h0,
                             "chi_CLASS_radial_Mpc": chi, "D_M_Sk_chi_Mpc": d_m,
                             "D_A_CLASS_Mpc": d_a, "D_A_expected_D_M_over_1pz_Mpc": d_a_expected,
                             "absolute_D_A_identity_residual_Mpc": residual})
        finally:
            cosmo.struct_cleanup()
            cosmo.empty()

    if max_abs_identity > 1e-8:
        raise SystemExit(f"distance identity residual exceeds diagnostic guard: {max_abs_identity:g} Mpc")
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    metadata = {"format": "cosmogenesis.class_curvature_geometry.v1",
                "classification": "finite-grid API identity diagnostic; not a scientific acceptance test",
                "class_version": classy.__version__, "class_commit": COMMIT,
                "class_source": str(source), "installed_source": str(installed_source),
                "wrapper_source_sha256": sha256(wrapper), "curvatures": list(CURVATURES),
                "redshifts": list(REDSHIFTS), "rows": len(rows),
                "max_abs_D_A_identity_residual_Mpc": max_abs_identity,
                "units": {"chi": "Mpc", "D_M": "Mpc", "D_A": "Mpc", "H0": "km/s/Mpc"},
                "formula": "D_M=S_k(chi), D_A=D_M/(1+z); beta=sqrt(abs(Omega_k))*H0/c",
                "environment": {"python": sys.version.split()[0], "platform": platform.platform()},
                "csv_sha256": sha256(args.csv)}
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print(f"CLASS {classy.__version__}: {len(rows)} rows; max |D_A - S_k(chi)/(1+z)|={max_abs_identity:.4g} Mpc")
    print(f"wrote {csv_path} and {metadata_path}")


if __name__ == "__main__":
    main()
