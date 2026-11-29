#!/usr/bin/env python3
"""Builds the D3(BJ) oracle reference for the shipped functional families.

Runs dftd3's public Python interface (an oracle only) on four fixtures for the
13 D3 families the library ships, and writes energies for every pair and
gradients for water.

    PYTHONPATH=... python3 d3_bj_oracle.py --fixtures ... --out ...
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


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()

    import dftd3
    from dftd3.interface import DispersionModel, RationalDampingParam

    document = json.loads(arguments.fixtures.read_text(encoding="utf-8"))
    fixtures = {molecule["name"]: molecule for molecule in document["molecules"]}

    systems = []
    for fixture in FIXTURES:
        molecule = fixtures[fixture]
        numbers = np.array([a["z"] for a in molecule["atoms"]], dtype=np.int32)
        positions = np.array([a["position"] for a in molecule["atoms"]], dtype=float)
        model = DispersionModel(numbers, positions)

        for functional in FAMILIES:
            result = model.get_dispersion(RationalDampingParam(method=functional), grad=True)
            systems.append({
                "functional": functional,
                "fixture": fixture,
                "energy": float(result["energy"]),
                "atomCount": len(numbers),
                "gradient": (np.array(result["gradient"]).tolist()
                             if fixture == "h2o" else None),
            })

    record = {
        "provenance": {
            "program": "dftd3",
            "version": dftd3.__version__,
            "interface": "dftd3.interface.DispersionModel and RationalDampingParam",
            "calls": "get_dispersion(RationalDampingParam(method=...), grad=True)",
            "generatedUtc": datetime.datetime.now(datetime.UTC).isoformat(),
            "host": f"{platform.system()} {platform.release()} {platform.machine()}",
            "python": platform.python_version(),
            "fixturesSha256": hashlib.sha256(arguments.fixtures.read_bytes()).hexdigest(),
            "units": "Hartree, Hartree/Bohr",
        },
        "systems": systems,
    }
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text(json.dumps(record, indent=1), encoding="utf-8")
    print(f"wrote {arguments.out} ({len(systems)} systems)")


if __name__ == "__main__":
    main()
