#!/usr/bin/env python3
"""Generate the DFT-D3 oracle records from the pinned reference program.

Runs dftd3 1.7.0's public Python interface (an oracle only; no source of it
is read) on the four committed fixtures for the 13 shipped families, in both
damping forms, and writes the zero-damping energies and gradients, the
Becke-Johnson energies and gradients, and both dampings' analytic Hessians.
The records are immutable data: CI consumes the committed JSON and the
generated header, never a live reference program.

Usage:
    python tools/oracle/run_dftd3_oracles.py --fixtures tests/data/dispersion_fixtures.json \
        --out-dir tests/data/oracles
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

FAMILIES = ("b3lyp", "pbe", "pbe0", "bp86", "blyp", "revpbe", "pbesol", "b97d", "tpss",
            "bpbe", "bhandhlyp", "b3pw91", "hf")
FIXTURES = ("h2o", "benzene", "csf", "ar3_equilateral")


def provenance(arguments: argparse.Namespace) -> dict:
    import dftd3

    return {
        "program": "dftd3",
        "program_version": dftd3.__version__,
        "interface": "dftd3.interface.DispersionModel; ZeroDampingParam; RationalDampingParam",
        "calls": "get_dispersion(param, grad=True); get_hessian(param)",
        "generatedUtc": datetime.datetime.now(datetime.UTC).isoformat(),
        "host": f"{platform.system()} {platform.release()} {platform.machine()}",
        "python": platform.python_version(),
        "fixturesSha256": hashlib.sha256(arguments.fixtures.read_bytes()).hexdigest(),
        "units": "Hartree, Hartree/Bohr, Hartree/Bohr^2; coordinates in Bohr",
    }


def load_fixtures(path: Path) -> dict:
    document = json.loads(path.read_text(encoding="utf-8"))
    return {molecule["name"]: molecule for molecule in document["molecules"]}


def model_for(fixtures: dict, name: str):
    from dftd3.interface import DispersionModel

    molecule = fixtures[name]
    numbers = np.array([atom["z"] for atom in molecule["atoms"]], dtype=np.int32)
    positions = np.array([atom["position"] for atom in molecule["atoms"]], dtype=float)
    return DispersionModel(numbers, positions)


def write(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document, indent=1), encoding="utf-8")
    print(f"wrote {path} ({len(document['systems'])} systems)")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    arguments = parser.parse_args()

    from dftd3.interface import RationalDampingParam, ZeroDampingParam

    fixtures = load_fixtures(arguments.fixtures)
    common = provenance(arguments)

    zero_systems = []
    bj_systems = []
    hessian_systems = []

    for fixture in FIXTURES:
        model = model_for(fixtures, fixture)

        for family in FAMILIES:
            zero = model.get_dispersion(ZeroDampingParam(method=family), grad=True)
            zero_systems.append({
                "family": family,
                "fixture": fixture,
                "energy": float(zero["energy"]),
                "gradient": np.array(zero["gradient"]).tolist(),
            })

            bj = model.get_dispersion(RationalDampingParam(method=family), grad=True)
            bj_systems.append({
                "family": family,
                "fixture": fixture,
                "energy": float(bj["energy"]),
                "gradient": np.array(bj["gradient"]).tolist(),
            })

            zero_hessian = model.get_hessian(ZeroDampingParam(method=family))
            bj_hessian = model.get_hessian(RationalDampingParam(method=family))
            hessian_systems.append({
                "family": family,
                "fixture": fixture,
                "zero_hessian": np.array(zero_hessian["hessian"]).tolist(),
                "bj_hessian": np.array(bj_hessian["hessian"]).tolist(),
            })

    write(arguments.out_dir / "dftd3_1.7.0_zero.json",
          {"schema": 1, "provenance": common, "systems": zero_systems})
    write(arguments.out_dir / "dftd3_1.7.0_bj.json",
          {"schema": 1, "provenance": common, "systems": bj_systems})
    write(arguments.out_dir / "dftd3_1.7.0_derivatives.json",
          {"schema": 1, "provenance": common, "systems": hessian_systems})


if __name__ == "__main__":
    main()
