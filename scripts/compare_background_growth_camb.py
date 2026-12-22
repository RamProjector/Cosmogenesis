#!/usr/bin/env python3
"""Compare COSMOGENESIS FLRW H(z), D(z)/D(0) against CAMB 2.0.5.

The Rust CLI is the project-side oracle (cosmology subcommand). CAMB is an
optional independent reference. Growth from CAMB is inferred from linear total
matter P(k,z)/P(k,0) at several k; the k-spread is reported as a diagnostic,
not hidden. No observational likelihood or acceptance threshold is implied.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import re
import subprocess
import sys
import tomllib
from pathlib import Path

Z_GRID = (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0)
GROWTH_K_MPC_INV = (0.001, 0.01, 0.1)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def cli_values(cli: Path, config: Path, z: float) -> tuple[float, float, float]:
    proc = subprocess.run(
        [str(cli), "cosmology", str(config), "--z", str(z)],
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode:
        raise SystemExit(f"COSMOGENESIS cosmology command failed at z={z}: {proc.stderr.strip()}")
    h_match = re.search(r"H\(a\)\s*:\s*([0-9.eE+-]+) km s\^-1 Mpc\^-1", proc.stdout)
    d_match = re.search(r"linear_growth D/D0\s*:\s*([0-9.eE+-]+)", proc.stdout)
    chi_match = re.search(r"comoving_dist chi\(z\):\s*([0-9.eE+-]+) Mpc", proc.stdout)
    if not h_match or not d_match or not chi_match:
        raise SystemExit(f"could not parse H(a), growth, or radial comoving distance from COSMOGENESIS output at z={z}")
    h_val, d_val, chi_val = float(h_match.group(1)), float(d_match.group(1)), float(chi_match.group(1))
    if not (math.isfinite(h_val) and h_val > 0 and math.isfinite(d_val) and d_val > 0 and math.isfinite(chi_val) and chi_val >= 0):
        raise SystemExit(f"non-finite/invalid COSMOGENESIS output at z={z}")
    return h_val, d_val, chi_val


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--cli", type=Path, default=Path("target/release/cosmogenesis"))
    p.add_argument("--csv", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    args = p.parse_args()
    if not args.cli.exists():
        raise SystemExit(f"COSMOGENESIS CLI not found: {args.cli}; build with cargo build --release -p cosmogenesis-cli")
    try:
        config = tomllib.loads(args.config.read_text())
        import camb
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise SystemExit(f"failed to read config: {exc}") from exc
    except ImportError as exc:
        raise SystemExit("CAMB is optional; install scripts/reference-requirements.txt") from exc
    if not isinstance(config, dict) or not isinstance(config.get("cosmology"), dict) or not isinstance(config.get("initial_conditions"), dict):
        raise SystemExit("config must contain [cosmology] and [initial_conditions] tables")
    cosmo = config["cosmology"]
    try:
        h0 = float(cosmo["h0_km_s_mpc"])
        h = h0 / 100.0
        omega_b = float(cosmo["omega_b"])
        omega_c = float(cosmo["omega_c"])
        omega_k = float(cosmo.get("omega_k", 0.0))
        tcmb = float(cosmo["t_cmb_0_k"])
        n_eff = float(cosmo["n_eff"])
        n_s = float(config["initial_conditions"]["n_s"])
    except (KeyError, TypeError, ValueError) as exc:
        raise SystemExit(f"config missing or invalid required comparison parameter: {exc}") from exc
    if not all(math.isfinite(v) for v in (h0, h, omega_b, omega_c, omega_k, tcmb, n_eff, n_s)) or h0 <= 0 or h <= 0 or tcmb <= 0 or n_eff < 0:
        raise SystemExit("config contains non-finite or physically invalid background parameters")

    project = {z: cli_values(args.cli, args.config, z) for z in Z_GRID}
    pars = camb.CAMBparams()
    pars.set_cosmology(
        H0=h0,
        ombh2=omega_b * h * h,
        omch2=omega_c * h * h,
        omk=omega_k,
        mnu=0.0,
        nnu=n_eff,
        TCMB=tcmb,
        num_massive_neutrinos=0,
    )
    # P(k,z) is used only for scale-dependent growth ratios; its primordial
    # amplitude cancels. Keep calculation linear and request all z values.
    pars.InitPower.set_params(As=2.1e-9, ns=n_s)
    # CAMB expects earliest-to-latest output ordering (largest z first).
    pars.set_matter_power(redshifts=sorted(Z_GRID, reverse=True), kmax=max(GROWTH_K_MPC_INV) / h * 1.2, nonlinear=False)
    results = camb.get_results(pars)
    camb_h = {z: float(results.hubble_parameter(z)) for z in Z_GRID}
    camb_chi = {z: float(results.comoving_radial_distance(z)) for z in Z_GRID}
    if any(not (math.isfinite(v) and v > 0.0) for v in camb_h.values()):
        raise SystemExit("CAMB returned invalid H(z)")
    if any(not (math.isfinite(v) and v >= 0.0) for v in camb_chi.values()):
        raise SystemExit("CAMB returned invalid radial comoving distance")
    interp = results.get_matter_power_interpolator(
        nonlinear=False,
        hubble_units=False,
        k_hunit=False,
        log_interp=True,
    )
    camb_p = {z: [float(interp.P(z, k)) for k in GROWTH_K_MPC_INV] for z in Z_GRID}
    if any(len(values) != len(GROWTH_K_MPC_INV) or any(not (math.isfinite(v) and v > 0.0) for v in values) for values in camb_p.values()):
        raise SystemExit("CAMB returned invalid linear P(k,z) values")
    p0 = camb_p[0.0]

    rows = []
    for z in Z_GRID:
        h_project, d_project, chi_project = project[z]
        d_by_k = [math.sqrt(pk / pk0) for pk, pk0 in zip(camb_p[z], p0)]
        d_camb = d_by_k[1]  # k=0.01 Mpc^-1; spread over all listed k is retained.
        rows.append({
            "redshift": z,
            "H_project_km_s_Mpc": h_project,
            "H_CAMB_km_s_Mpc": camb_h[z],
            "H_relative_project_over_CAMB_minus_1": h_project / camb_h[z] - 1.0,
            "chi_project_Mpc": chi_project,
            "chi_CAMB_radial_Mpc": camb_chi[z],
            "chi_relative_project_over_CAMB_minus_1": (chi_project / camb_chi[z] - 1.0) if camb_chi[z] > 0.0 else None,
            "D_project_over_D0": d_project,
            "D_CAMB_from_P_at_k_0p01_over_D0": d_camb,
            "growth_relative_project_over_CAMB_k0p01_minus_1": d_project / d_camb - 1.0,
            "CAMB_growth_min_over_k": min(d_by_k),
            "CAMB_growth_max_over_k": max(d_by_k),
        })
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    args.metadata.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with args.csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    h_res = [r["H_relative_project_over_CAMB_minus_1"] for r in rows]
    chi_res = [r["chi_relative_project_over_CAMB_minus_1"] for r in rows if r["chi_relative_project_over_CAMB_minus_1"] is not None]
    d_res = [r["growth_relative_project_over_CAMB_k0p01_minus_1"] for r in rows]
    metadata = {
        "format": "cosmogenesis.flrw_background_growth_camb_comparison.v1",
        "classification": "independent numerical reference comparison; not observational validation or acceptance pass",
        "reference": {"code": "CAMB", "version": str(camb.__version__), "linear_matter_power": True},
        "project": {
            "code": "COSMOGENESIS Rust CLI cosmology subcommand",
            "cli_path": str(args.cli),
            "config_path": str(args.config),
            "config_sha256": sha256(args.config),
            "H_growth_source": "stdout parsed from one CLI invocation per redshift",
        },
        "cosmology": {
            "H0_km_s_Mpc": h0,
            "h": h,
            "Omega_b": omega_b,
            "Omega_c": omega_c,
            "Omega_k": omega_k,
            "T_CMB_K": tcmb,
            "N_eff_massless": n_eff,
            "massive_neutrinos": 0,
            "growth_k_Mpc_inv": list(GROWTH_K_MPC_INV),
            "redshifts": list(Z_GRID),
        },
        "comparison": {
            "H_relative_definition": "H_project/H_CAMB-1",
            "chi_relative_definition": "chi_project/chi_CAMB_radial-1; z=0 omitted because both are zero",
            "max_abs_chi_relative_residual_z_gt_0": max(abs(x) for x in chi_res),
            "D_CAMB_definition": "sqrt(P_CAMB(k,z)/P_CAMB(k,0)); linear total matter spectrum",
            "D_project_definition": "CLI linear_growth D/D0",
            "max_abs_H_relative_residual": max(abs(x) for x in h_res),
            "max_abs_growth_relative_residual_at_k0p01": max(abs(x) for x in d_res),
            "growth_k_spread_reported_in_csv": True,
            "acceptance_threshold": None,
            "caveat": "Numerical cross-check only; low-z growth and background conventions are compared at listed redshifts. No inference about model truth.",
        },
        "csv_path": str(args.csv),
        "environment": {"python": sys.version.split()[0], "platform": platform.platform()},
    }
    args.metadata.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print(f"CAMB {camb.__version__}; z samples={len(rows)}")
    print(f"max |H relative residual|={max(abs(x) for x in h_res)*100:.6g}%")
    print(f"max |chi relative residual, z>0|={max(abs(x) for x in chi_res)*100:.6g}%")
    print(f"max |growth relative residual at k=0.01|={max(abs(x) for x in d_res)*100:.6g}%")
    print(f"CSV: {args.csv}\nmetadata: {args.metadata}")


if __name__ == "__main__":
    main()
