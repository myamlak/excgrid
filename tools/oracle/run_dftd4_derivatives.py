#!/usr/bin/env python3
"""Generate the DFT-D4 energy, gradient and Hessian oracle records.

Runs dftd4 4.3.1's public Python interface (an oracle only) on every
committed fixture: the dispersion energy and gradient with the three-body
term on and off, and, for the derivative fixtures, a numerical Hessian taken
as the finite difference of the oracle's own analytic gradient at two step
sizes with a Richardson extrapolation.  The Hessian is thus a converged
derivative of an external gradient, not an analytic program Hessian; both
step sizes and their disagreement are recorded.

Usage:
    python tools/oracle/run_dftd4_derivatives.py --fixtures tests/data/dispersion_fixtures.json \
        --out tests/data/oracles/dftd4_4.3.1_derivatives.json
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

HESSIAN_FIXTURES = ("h2o", "benzene", "csf", "h3o+", "acetate-")
STEPS = (1.0e-3, 5.0e-4)


def gradient_of(model, numbers, positions, charge, atm: bool) -> np.ndarray:
    from dftd4.interface import DampingParam, DispersionModel

    displaced = DispersionModel(numbers, positions, charge=charge)
    result = displaced.get_dispersion(DampingParam(method="pbe", atm=atm), grad=True)
    return np.array(result["gradient"], dtype=float)


def numerical_hessian(numbers, positions, charge, step: float) -> np.ndarray:
    coordinates = 3 * len(numbers)
    hessian = np.zeros((coordinates, coordinates))
    flat = positions.reshape(-1)

    for index in range(coordinates):
        plus = flat.copy()
        plus[index] += step
        minus = flat.copy()
        minus[index] -= step
        plus_gradient = gradient_of(None, numbers, plus.reshape(-1, 3), charge, True)
        minus_gradient = gradient_of(None, numbers, minus.reshape(-1, 3), charge, True)
        hessian[:, index] = (plus_gradient.reshape(-1) - minus_gradient.reshape(-1)) / (
            2.0 * step)

    return hessian


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()

    import dftd4
    from dftd4.interface import DampingParam, DispersionModel

    document = json.loads(arguments.fixtures.read_text(encoding="utf-8"))

    systems = []
    hessians = []

    for molecule in document["molecules"]:
        numbers = np.array([atom["z"] for atom in molecule["atoms"]], dtype=np.int32)
        positions = np.array([atom["position"] for atom in molecule["atoms"]], dtype=float)
        charge = float(molecule["charge"])
        model = DispersionModel(numbers, positions, charge=charge)

        entry = {"fixture": molecule["name"], "charge": charge}
        for label, atm in (("atm_off", False), ("atm_on", True)):
            result = model.get_dispersion(DampingParam(method="pbe", atm=atm), grad=True)
            entry[f"{label}_energy"] = float(result["energy"])
            entry[f"{label}_gradient"] = np.array(result["gradient"]).tolist()
        systems.append(entry)

        if molecule["name"] in HESSIAN_FIXTURES:
            coarse = numerical_hessian(numbers, positions, charge, STEPS[0])
            fine = numerical_hessian(numbers, positions, charge, STEPS[1])
            # Richardson: the (h, h/2) pair extrapolated to second order.
            richardson = (4.0 * fine - coarse) / 3.0
            hessians.append({
                "fixture": molecule["name"],
                "charge": charge,
                "steps": list(STEPS),
                "step_disagreement": float(np.max(np.abs(fine - coarse))),
                "hessian": richardson.tolist(),
            })

    record = {
        "schema": 1,
        "provenance": {
            "program": "dftd4",
            "program_version": dftd4.__version__,
            "interface": "dftd4.interface.DispersionModel; DampingParam; get_dispersion",
            "hessian": ("finite difference of the oracle's analytic gradient at steps "
                        + " and ".join(str(step) for step in STEPS)
                        + " Bohr, Richardson-extrapolated; numerical, not analytic"),
            "generatedUtc": datetime.datetime.now(datetime.UTC).isoformat(),
            "host": f"{platform.system()} {platform.release()} {platform.machine()}",
            "python": platform.python_version(),
            "fixturesSha256": hashlib.sha256(arguments.fixtures.read_bytes()).hexdigest(),
            "units": "Hartree, Hartree/Bohr, Hartree/Bohr^2; coordinates in Bohr",
        },
        "systems": systems,
        "hessians": hessians,
    }
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    arguments.out.write_text(json.dumps(record, indent=1), encoding="utf-8")
    print(f"wrote {arguments.out} ({len(systems)} systems, {len(hessians)} Hessians)")


if __name__ == "__main__":
    main()
