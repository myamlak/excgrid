#!/usr/bin/env python3
"""D4 contribution to the harmonic frequencies of dispersion-bound dimers.

Reads the D4 Hessians from `reference_hessians.json` (excgrid analytic against
dftd4's finite-difference reference), adds a PySCF PBE Hessian at the same
geometry, projects out the rigid translations and rotations, and reports the
D4 contribution to each vibrational mode from both D4 Hessians.  The
difference between the two columns is the agreement of the analytic Hessian
with the reference program in a frequency observable.

The geometry is the published fixture geometry, not a PBE stationary point, so
the absolute frequencies are reported at that geometry; the D4 contribution and
its excgrid-against-reference difference are the quantities of interest.

Run on the machine with PySCF.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RECORD = HERE.parent / "records" / "reference_hessians.json"
OUT = HERE.parent / "records" / "frequency_record.json"

# sqrt(Eh / (bohr^2 amu)) / (2 pi c) in cm^-1
FREQ_FACTOR = 5140.51


def dft_hessian(atoms: list[dict], basis: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    from pyscf import dft, gto

    atom = [(a["z"], tuple(a["position"])) for a in atoms]
    mol = gto.M(atom=atom, basis=basis, unit="Bohr", verbose=0)
    mf = dft.RKS(mol)
    mf.xc = "pbe"
    mf.grids.level = 1
    mf.max_memory = 20000
    mf.conv_tol = 1e-12
    mf.kernel()
    hess = np.array(mf.Hessian().kernel())
    nat = len(atoms)
    # PySCF returns (nat, nat, 3, 3); reorder to (3 nat, 3 nat).
    hess = hess.transpose(0, 2, 1, 3).reshape(3 * nat, 3 * nat)
    masses = np.array(mol.atom_mass_list(isotope_avg=True))
    coords = np.array([a["position"] for a in atoms], dtype=float)
    return 0.5 * (hess + hess.T), masses, coords


def mass_weight(hessian: np.ndarray, masses: np.ndarray) -> np.ndarray:
    m = np.repeat(masses, 3)
    return hessian / np.sqrt(np.outer(m, m))


def rigid_basis(coords: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Mass-weighted translations and rotations, orthonormal columns (3N x 6)."""
    nat = coords.shape[0]
    m = np.repeat(masses, 3)
    com = (masses[:, None] * coords).sum(axis=0) / masses.sum()
    rel = coords - com
    vectors = []
    for axis in range(3):
        vec = np.zeros((nat, 3))
        vec[:, axis] = 1.0
        vectors.append(vec.reshape(-1))
    for axis in range(3):
        e = np.zeros(3)
        e[axis] = 1.0
        vec = np.cross(e, rel)
        vectors.append(vec.reshape(-1))
    basis = np.array(vectors).T  # 3N x 6, mass-weighted below
    basis = basis * np.sqrt(m)[:, None]
    q, _ = np.linalg.qr(basis)
    # Keep the columns that are not numerically dependent; translations and
    # rotations span up to six for a non-linear molecule.
    return q


def analyse(hessian_dft, hessian_d4, masses, coords):
    m = np.repeat(masses, 3)
    h_mw = mass_weight(hessian_dft + hessian_d4, masses)
    q = rigid_basis(coords, masses)
    projector = np.eye(h_mw.shape[0]) - q @ q.T
    h_proj = projector @ h_mw @ projector
    w, modes = np.linalg.eigh(h_proj)
    # Drop the six rigid directions (the projector leaves six near-zero modes).
    order = np.argsort(np.abs(w))
    vibrational = order[6:]
    w = w[vibrational]
    modes = modes[:, vibrational]
    nu = np.sign(w) * np.sqrt(np.abs(w)) * FREQ_FACTOR
    d4_mw = mass_weight(hessian_d4, masses)
    d4_proj = np.einsum("ia,ij,ja->a", modes, d4_mw, modes)
    dnu = np.where(nu != 0.0, d4_proj * FREQ_FACTOR**2 / (2.0 * nu), 0.0)
    return nu, dnu


def main() -> None:
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    basis = "6-31g"
    wanted = set(sys.argv[1:])
    out = {"basis": basis, "method": "pbe", "systems": []}
    for system in record["systems"]:
        if wanted and system["name"] not in wanted:
            continue
        atoms = system["atoms"]
        nat = len(atoms)
        h_exc = np.array(system["analytic"]["hessian"]).reshape(3 * nat, 3 * nat)
        h_ref = np.array(system["dftd4"]["hessian"]).reshape(3 * nat, 3 * nat)
        h_dft, masses, coords = dft_hessian(atoms, basis)
        h_exc = 0.5 * (h_exc + h_exc.T)
        h_ref = 0.5 * (h_ref + h_ref.T)

        nu, dnu_exc = analyse(h_dft, h_exc, masses, coords)
        _, dnu_ref = analyse(h_dft, h_ref, masses, coords)
        order = np.argsort(nu)
        print(f"== {system['name']} (PBE/{basis} + D4, {nat} atoms)")
        print(f"{'mode':>4} {'nu/cm-1':>9} {'D4 exc':>9} {'D4 ref':>9} {'diff':>9}")
        for rank, idx in enumerate(order[:12]):
            print(f"{rank+1:4d} {nu[idx]:9.2f} {dnu_exc[idx]:9.4f} {dnu_ref[idx]:9.4f} "
                  f"{dnu_exc[idx]-dnu_ref[idx]:9.2e}")
        print(f"max |D4 contribution| = {np.abs(dnu_exc).max():.3f} cm-1; "
              f"max |exc-ref| = {np.abs(dnu_exc-dnu_ref).max():.3e} cm-1")

        out["systems"].append({
            "name": system["name"], "basis": basis,
            "atoms": atoms,
            "frequencies": nu.tolist(),
            "d4_contribution": dnu_exc.tolist(),
            "d4_contribution_reference": dnu_ref.tolist(),
            "max_d4_contribution": float(np.abs(dnu_exc).max()),
            "max_d4_difference": float(np.abs(dnu_exc - dnu_ref).max()),
        })
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"record in {OUT}")


if __name__ == "__main__":
    main()
