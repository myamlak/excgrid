#!/usr/bin/env python3
"""Generate the DFT-D4 per-atom properties oracle record.

Runs dftd4 4.3.1's public Python interface (an oracle only; no source of it
is read) on every committed fixture, charged ones included, and records the
per-atom coordination numbers, partial charges and C6 coefficients together
with the polarizabilities, for the X-T1 comparison:
1e-8 e per charge, 1e-10 per coordination number, exact fixture and charge.

Usage:
    python tools/oracle/run_dftd4_properties.py --fixtures tests/data/dispersion_fixtures.json \
        --out tests/data/oracles/dftd4_4.3.1_properties.json
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import platform
from pathlib import Path

import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()

    import dftd4
    from dftd4.interface import DispersionModel

    document = json.loads(arguments.fixtures.read_text(encoding="utf-8"))

    systems = []
    for molecule in document["molecules"]:
        numbers = np.array([atom["z"] for atom in molecule["atoms"]], dtype=np.int32)
        positions = np.array([atom["position"] for atom in molecule["atoms"]], dtype=float)
        model = DispersionModel(numbers, positions, charge=float(molecule["charge"]))
        properties = model.get_properties()
        systems.append({
            "fixture": molecule["name"],
            "charge": float(molecule["charge"]),
            "atomicNumbers": numbers.tolist(),
            "coordinationNumbers": np.array(properties["coordination numbers"]).tolist(),
            "partialCharges": np.array(properties["partial charges"]).tolist(),
            "c6": np.array(properties["c6 coefficients"]).tolist(),
            "polarizabilities": np.array(properties["polarizabilities"]).tolist(),
        })

    record = {
        "schema": 1,
        "provenance": {
            "program": "dftd4",
            "program_version": dftd4.__version__,
            "interface": "dftd4.interface.DispersionModel; get_properties",
            "generatedUtc": datetime.datetime.now(datetime.UTC).isoformat(),
            "host": f"{platform.system()} {platform.release()} {platform.machine()}",
            "python": platform.python_version(),
            "fixturesSha256": hashlib.sha256(arguments.fixtures.read_bytes()).hexdigest(),
            "units": "charges in e; coordinates in Bohr; C6 in atomic units",
        },
        "systems": systems,
    }
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text(json.dumps(record, indent=1), encoding="utf-8")
    print(f"wrote {arguments.out} ({len(systems)} systems)")


if __name__ == "__main__":
    main()
