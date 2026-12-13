#!/usr/bin/env python3
"""Reference D4 Hessians for the D4 frequency measurement.

Compares the excgrid analytic D4 Hessian (via the d4_probe binary) with a
finite-difference Hessian of the dftd4 4.3.1 analytic gradient, on the
dispersion-bound dimers of the public fixture set.  The FD ladder uses the
steps of the public oracle record (1e-3 and 5e-4 Bohr, Richardson).

Run in an environment with dftd4, numpy and the built d4_probe binary:

    python3 reference_hessians.py <excgrid>/tests/data/dispersion_fixtures.json [SYSTEM ...]

The record is written to the sibling `records/` directory.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

PROBE = Path(__file__).with_name("d4_probe")
OUT = Path(__file__).resolve().parent.parent / "records" / "reference_hessians.json"

METHOD = "pbe"


def fixture(name: str, fixtures: Path) -> dict:
    document = json.loads(fixtures.read_text(encoding="utf-8"))
    for molecule in document["molecules"]:
        if molecule["name"] == name:
            return molecule
    raise KeyError(name)


def geometry_text(molecule: dict) -> str:
    lines = []
    for atom in molecule["atoms"]:
        z = atom["z"]
        x, y, zz = atom["position"]
        lines.append(f"{z} {x:.17g} {y:.17g} {zz:.17g}")
    return "\n".join(lines) + "\n"


def probe_hessian(molecule: dict) -> dict:
    text = geometry_text(molecule)
    result = subprocess.run(
        [str(PROBE), METHOD, str(molecule["charge"]), "2", "1"],
        input=text, text=True, capture_output=True, check=True,
    )
    return json.loads(result.stdout)


def dftd4_hessian(molecule: dict, step: float) -> dict:
    from dftd4.interface import DampingParam, DispersionModel

    numbers = np.array([atom["z"] for atom in molecule["atoms"]], dtype=np.int32)
    positions = np.array([atom["position"] for atom in molecule["atoms"]], dtype=float)
    charge = float(molecule["charge"])

    def gradient(xyz: np.ndarray) -> tuple[float, np.ndarray]:
        model = DispersionModel(numbers, xyz, charge=charge)
        result = model.get_dispersion(DampingParam(method=METHOD), grad=True)
        return float(result["energy"]), np.array(result["gradient"], dtype=float).reshape(-1)

    nat = positions.shape[0]
    hessian = np.zeros((3 * nat, 3 * nat))
    energy0, _ = gradient(positions)
    for i in range(3 * nat):
        displaced = positions.copy()
        displaced[i // 3, i % 3] += step
        e_plus, g_plus = gradient(displaced.reshape(nat, 3))
        displaced = positions.copy()
        displaced[i // 3, i % 3] -= step
        e_minus, g_minus = gradient(displaced.reshape(nat, 3))
        hessian[:, i] = (g_plus - g_minus) / (2.0 * step)
    return {"energy": energy0, "hessian": hessian.tolist()}


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: reference_hessians.py FIXTURES_JSON [SYSTEM ...]")
    fixtures = Path(sys.argv[1])
    names = sys.argv[2:] or ["s22_methane_dimer", "s22_water_dimer"]
    record = {"method": METHOD, "systems": []}
    for name in names:
        molecule = fixture(name, fixtures)
        analytic = probe_hessian(molecule)
        coarse = dftd4_hessian(molecule, 1.0e-3)
        fine = dftd4_hessian(molecule, 5.0e-4)
        h_coarse = np.array(coarse["hessian"])
        h_fine = np.array(fine["hessian"])
        h_rich = (4.0 * h_fine - h_coarse) / 3.0
        h_exc = np.array(analytic["hessian"]).reshape(3 * len(molecule["atoms"]), -1)
        diff = np.abs(h_exc - h_rich)
        step_disagreement = np.abs(h_fine - h_coarse).max()
        print(
            f"{name}: nat={len(molecule['atoms'])} "
            f"max|excgrid-dftd4|={diff.max():.3e} "
            f"step disagreement={step_disagreement:.3e} "
            f"energy excgrid={analytic['energy']:.12f} dftd4={coarse['energy']:.12f}"
        )
        record["systems"].append({
            "name": name,
            "charge": molecule["charge"],
            "atoms": molecule["atoms"],
            "analytic": {"energy": analytic["energy"], "hessian": analytic["hessian"],
                         "gradient": analytic["gradient"]},
            "dftd4": {"energy": coarse["energy"], "hessian": h_rich.tolist(),
                      "step_disagreement": float(step_disagreement)},
            "max_difference": float(diff.max()),
        })
    OUT.write_text(json.dumps(record, indent=1), encoding="utf-8")
    print(f"record in {OUT}")


if __name__ == "__main__":
    main()
