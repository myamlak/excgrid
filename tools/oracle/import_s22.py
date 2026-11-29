#!/usr/bin/env python3
"""Imports the S22 benchmark geometries into the fixture data.

The coordinates are the Benchmark Energy and Geometry Database's S22 dataset
(Jurecka, Sponer, Cerny, Hobza, Phys. Chem. Chem. Phys. 8 (2006) 1985), which
publishes one xyz file per complex.  This script converts the database's
Angstrom coordinates to Bohr, records each file's SHA-256 and writes
tests/data/s22_geometries.json, which build_fixtures.py merges into the
fixture set.  Run once per download; the imported file is committed, so the
fixture build does not need network access.

    python tools/oracle/import_s22.py --downloads <directory>

The input directory holds the database's temp/<id>.xyz files (ids 81-102).
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "tests" / "data" / "s22_geometries.json"
ANGSTROM_PER_BOHR = 0.529177210903
RETRIEVED = "2026-11-29"
SOURCE = ("Benchmark Energy and Geometry Database, dataset id 4, "
          "S22 - benchmark noncovalent complexes (Jurecka, Sponer, Cerny, Hobza, "
          "Phys. Chem. Chem. Phys. 8 (2006) 1985)")
URL = "http://www.begdb.org/index.php?action=oneDataset&id=4"

SYMBOLS = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17,
    "Ar": 18,
}

# BEGDB molecule id -> fixture name.
NAMES = {
    81: "s22_ammonia_dimer",
    82: "s22_water_dimer",
    83: "s22_benzene_methane",
    84: "s22_formic_acid_dimer",
    85: "s22_formamide_dimer",
    86: "s22_uracil_dimer_hbond",
    87: "s22_pyridoxine_aminopyridine",
    88: "s22_adenine_thymine_wc",
    89: "s22_methane_dimer",
    90: "s22_ethene_dimer",
    91: "s22_benzene_dimer_parallel",
    92: "s22_pyrazine_dimer",
    93: "s22_uracil_dimer_stack",
    94: "s22_indole_benzene_stack",
    95: "s22_adenine_thymine_stack",
    96: "s22_ethene_ethyne",
    97: "s22_benzene_water",
    98: "s22_benzene_ammonia",
    99: "s22_benzene_hcn",
    100: "s22_benzene_dimer_t",
    101: "s22_indole_benzene_t",
    102: "s22_phenol_dimer",
}


def parse_xyz(path: Path) -> list[dict]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0].split()[0])
    atoms = []

    # Line 1 is the atom count and line 2 the comment (often empty), so the
    # atoms start at line 3 whatever the comment holds.
    for line in lines[2:]:
        parts = line.split()
        if len(parts) < 4:
            continue
        symbol = parts[0]
        if symbol not in SYMBOLS:
            raise SystemExit(f"{path}: element {symbol} is not in the fixture table")
        atoms.append({"z": SYMBOLS[symbol],
                      "position": [float(value) / ANGSTROM_PER_BOHR for value in parts[1:4]]})

    if len(atoms) != count:
        raise SystemExit(f"{path}: header says {count} atoms, parsed {len(atoms)}")

    return atoms


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--downloads", type=Path, required=True)
    arguments = parser.parse_args()

    molecules = []
    for identifier, name in sorted(NAMES.items()):
        path = arguments.downloads / f"s22_{identifier}.xyz"
        if not path.exists():
            raise SystemExit(f"missing downloaded file {path}")
        atoms = parse_xyz(path)
        molecules.append({
            "name": name,
            "begdbId": identifier,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "charge": 0,
            "note": f"BEGDB S22 complex {identifier}",
            "atoms": atoms,
        })

    document = {
        "provenance": {
            "source": SOURCE,
            "url": URL,
            "retrieved": RETRIEVED,
            "units": "Bohr",
            "conversion": "the database's Angstrom coordinates divided by 0.529177210903",
            "files": "one temp/<id>.xyz per complex; each molecule records the file's SHA-256",
        },
        "molecules": molecules,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {OUTPUT} ({len(molecules)} complexes)")


if __name__ == "__main__":
    main()
