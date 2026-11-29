#!/usr/bin/env python3
"""Builds the dispersion fixture set.

The source of record is tests/data/dispersion_fixtures.json: every geometry is
listed there in Bohr, with its atom order fixed by the listing. This script
constructs that file from standard experimental bond lengths and angles, and
generates the C++ header the tests consume from it.

    python tools/oracle/build_fixtures.py

The geometries are not optimised here; they are the published equilibrium
structures, which is all a dispersion check needs (the reference programs read
the same coordinates).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "dispersion_fixtures.json"
HEADER = ROOT / "tests" / "fixtures" / "dispersion_fixtures.hpp"

# The Bohr conversion the library itself uses (tests/d4_test.cpp).
ANGSTROM_PER_BOHR = 0.529177210903


def unit(alpha_degrees: float, phi_degrees: float) -> tuple[float, float, float]:
    """A unit vector at polar angle alpha from +z and azimuth phi from +x."""
    a = math.radians(alpha_degrees)
    p = math.radians(phi_degrees)
    return (math.sin(a) * math.cos(p), math.sin(a) * math.sin(p), math.cos(a))


def scaled(vector: tuple[float, float, float], length: float) -> tuple[float, float, float]:
    return (vector[0] * length, vector[1] * length, vector[2] * length)


def add(origin: tuple[float, float, float],
        offset: tuple[float, float, float]) -> tuple[float, float, float]:
    return (origin[0] + offset[0], origin[1] + offset[1], origin[2] + offset[2])


def angle_degrees(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    dot = sum(x * y for x, y in zip(a, b))
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(x * x for x in b))
    return math.degrees(math.acos(max(-1.0, min(1.0, dot / (na * nb)))))


def diatomic(first: int, second: int, distance: float) -> list[dict]:
    return [
        {"z": first, "position": [0.0, 0.0, 0.0]},
        {"z": second, "position": [0.0, 0.0, distance]},
    ]


def bent(center: int, hydrogen: int, distance: float, angle: float) -> list[dict]:
    """A bent AH2: the two A-H bonds make the given H-A-H angle."""
    half = math.radians(angle / 2.0)
    return [
        {"z": center, "position": [0.0, 0.0, 0.0]},
        {"z": hydrogen, "position": [distance * math.sin(half), distance * math.cos(half), 0.0]},
        {"z": hydrogen, "position": [-distance * math.sin(half), distance * math.cos(half), 0.0]},
    ]


def pyramidal(center: int, hydrogen: int, distance: float, angle: float) -> list[dict]:
    """A pyramidal AH3 with the given H-A-H angle, C3 axis along +z."""
    cos_alpha_squared = (2.0 * math.cos(math.radians(angle)) + 1.0) / 3.0
    alpha = math.degrees(math.acos(math.sqrt(cos_alpha_squared)))
    return [{"z": center, "position": [0.0, 0.0, 0.0]}] + [
        {"z": hydrogen, "position": list(scaled(unit(alpha, 120.0 * k), distance))}
        for k in range(3)
    ]


def tetrahedral(center: int, hydrogen: int, distance: float) -> list[dict]:
    """AH4: the four tetrahedral bond directions, at the given bond length."""
    third = distance / math.sqrt(3.0)
    return [{"z": center, "position": [0.0, 0.0, 0.0]}] + [
        {"z": hydrogen, "position": [sign_x * third, sign_y * third, sign_z * third]}
        for sign_x, sign_y, sign_z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    ]


def methyl_with_substituent(carbon: int, substituent: int, substituent_distance: float,
                            hydrogen_distance: float) -> list[dict]:
    """CH3-X: X on +z, the three C-H bonds at the tetrahedral angle to C-X."""
    atoms = [{"z": carbon, "position": [0.0, 0.0, 0.0]},
             {"z": substituent, "position": [0.0, 0.0, substituent_distance]}]
    for k in range(3):
        atoms.append({"z": 1, "position": list(
            scaled(unit(109.4712206, 120.0 * k), hydrogen_distance))})
    return atoms


def methanethiol() -> list[dict]:
    """CH3-SH: C-S on +z, S-H at the C-S-H angle from S-C."""
    r_cs, r_sh, r_ch = 1.8189, 1.3359, 1.0870
    atoms = [{"z": 6, "position": [0.0, 0.0, 0.0]},
             {"z": 16, "position": [0.0, 0.0, r_cs]}]
    for k in range(3):
        atoms.append({"z": 1, "position": list(
            scaled(unit(109.4712206, 120.0 * k), r_ch))})
    # C-S-H = 96 degrees, measured from the S->C direction (-z).
    direction = (math.sin(math.radians(96.0)), 0.0, -math.cos(math.radians(96.0)))
    atoms.append({"z": 1, "position": add((0.0, 0.0, r_cs), scaled(direction, r_sh))})
    return atoms


def methanol() -> list[dict]:
    """CH3-OH: C-O on +z, O-H at the C-O-H angle from O-C."""
    r_co, r_oh, r_ch = 1.4210, 0.9451, 1.0940
    atoms = [{"z": 6, "position": [0.0, 0.0, 0.0]},
             {"z": 8, "position": [0.0, 0.0, r_co]}]
    for k in range(3):
        atoms.append({"z": 1, "position": list(
            scaled(unit(109.4712206, 60.0 + 120.0 * k), r_ch))})
    direction = (math.sin(math.radians(108.5)), 0.0, -math.cos(math.radians(108.5)))
    atoms.append({"z": 1, "position": add((0.0, 0.0, r_co), scaled(direction, r_oh))})
    return atoms


def ethane() -> list[dict]:
    r_cc, r_ch = 1.5351, 1.0940
    atoms = [{"z": 6, "position": [0.0, 0.0, -r_cc / 2.0]},
             {"z": 6, "position": [0.0, 0.0, r_cc / 2.0]}]
    for k in range(3):
        atoms.append({"z": 1, "position": add((0.0, 0.0, -r_cc / 2.0),
                                              scaled(unit(109.4712206, 120.0 * k), r_ch))})
    for k in range(3):
        atoms.append({"z": 1, "position": add((0.0, 0.0, r_cc / 2.0),
                                              scaled(unit(70.5287794, 60.0 + 120.0 * k), r_ch))})
    return atoms


def ethene() -> list[dict]:
    r_cc, r_ch, angle = 1.3387, 1.0870, 121.3
    atoms = [{"z": 6, "position": [0.0, 0.0, -r_cc / 2.0]},
             {"z": 6, "position": [0.0, 0.0, r_cc / 2.0]}]
    for sign in (-1.0, 1.0):
        atoms.append({"z": 1, "position": [sign * r_ch * math.sin(math.radians(angle)), 0.0,
                                           -r_cc / 2.0 + r_ch * math.cos(math.radians(angle))]})
        atoms.append({"z": 1, "position": [sign * r_ch * math.sin(math.radians(angle)), 0.0,
                                           r_cc / 2.0 - r_ch * math.cos(math.radians(angle))]})
    return atoms


def ethyne() -> list[dict]:
    r_cc, r_ch = 1.2033, 1.0625
    return [{"z": 1, "position": [0.0, 0.0, -r_cc / 2.0 - r_ch]},
            {"z": 6, "position": [0.0, 0.0, -r_cc / 2.0]},
            {"z": 6, "position": [0.0, 0.0, r_cc / 2.0]},
            {"z": 1, "position": [0.0, 0.0, r_cc / 2.0 + r_ch]}]


def carbon_dioxide() -> list[dict]:
    r_co = 1.1600
    return [{"z": 8, "position": [0.0, 0.0, -r_co]},
            {"z": 6, "position": [0.0, 0.0, 0.0]},
            {"z": 8, "position": [0.0, 0.0, r_co]}]


def benzene() -> list[dict]:
    r_cc, r_ch = 1.3970, 1.0840
    atoms = []
    for k in range(6):
        angle = math.radians(60.0 * k)
        atoms.append({"z": 6, "position": [r_cc * math.cos(angle), r_cc * math.sin(angle),
                                           0.0]})
    for k in range(6):
        angle = math.radians(60.0 * k)
        atoms.append({"z": 1, "position": [(r_cc + r_ch) * math.cos(angle),
                                           (r_cc + r_ch) * math.sin(angle), 0.0]})
    return atoms


def hydronium() -> list[dict]:
    r_oh, angle = 0.9800, 113.0
    cos_alpha_squared = (2.0 * math.cos(math.radians(angle)) + 1.0) / 3.0
    alpha = math.degrees(math.acos(math.sqrt(cos_alpha_squared)))
    return [{"z": 8, "position": [0.0, 0.0, 0.0]}] + [
        {"z": 1, "position": list(scaled(unit(alpha, 120.0 * k), r_oh))} for k in range(3)
    ]


def argon_trimer(layout: str) -> list[dict]:
    side = 3.8
    if layout == "equilateral":
        return [{"z": 18, "position": [0.0, 0.0, 0.0]},
                {"z": 18, "position": [side, 0.0, 0.0]},
                {"z": 18, "position": [side / 2.0, side * math.sqrt(3.0) / 2.0, 0.0]}]
    return [{"z": 18, "position": [0.0, 0.0, 0.0]},
            {"z": 18, "position": [0.0, 0.0, side]},
            {"z": 18, "position": [0.0, 0.0, 2.0 * side]}]


def acetate() -> list[dict]:
    """CH3-COO-: the C-C bond on +z, the two C-O bonds at 120 degrees from it."""
    r_cc, r_co, r_ch = 1.52, 1.25, 1.09
    atoms = [{"z": 6, "position": [0.0, 0.0, 0.0]},
             {"z": 6, "position": [0.0, 0.0, r_cc]}]
    for phi in (0.0, 180.0):
        direction = (math.sin(math.radians(120.0)) * math.cos(math.radians(phi)),
                     math.sin(math.radians(120.0)) * math.sin(math.radians(phi)),
                     -math.cos(math.radians(120.0)))
        atoms.append({"z": 8, "position": add((0.0, 0.0, r_cc), scaled(direction, r_co))})
    for k in range(3):
        atoms.append({"z": 1, "position": list(
            scaled(unit(109.4712206, 120.0 * k), r_ch))})
    return atoms


# name, charge, note, atoms-in-Angstrom. The order of this list is the order of
# the fixture set; the order of the atoms is the order every consumer uses.
MOLECULES = [
    ("h2", 0, "H-H 0.74144 A", diatomic(1, 1, 0.74144)),
    ("hf", 0, "H-F 0.9168 A", diatomic(1, 9, 0.9168)),
    ("hcl", 0, "H-Cl 1.2745 A", diatomic(1, 17, 1.2745)),
    ("h2s", 0, "S-H 1.3359 A, H-S-H 92.1 deg", bent(16, 1, 1.3359, 92.1)),
    ("h2o", 0, "O-H 0.9584 A, H-O-H 104.45 deg", bent(8, 1, 0.9584, 104.45)),
    ("nh3", 0, "N-H 1.0124 A, H-N-H 106.67 deg", pyramidal(7, 1, 1.0124, 106.67)),
    ("ch4", 0, "C-H 1.0870 A, tetrahedral", tetrahedral(6, 1, 1.0870)),
    ("ch3f", 0, "C-F 1.3828 A, C-H 1.0870 A",
     methyl_with_substituent(6, 9, 1.3828, 1.0870)),
    ("ch3cl", 0, "C-Cl 1.7810 A, C-H 1.0870 A",
     methyl_with_substituent(6, 17, 1.7810, 1.0870)),
    ("ch3sh", 0, "C-S 1.8189 A, S-H 1.3359 A, C-S-H 96.0 deg", methanethiol()),
    ("ch3oh", 0, "C-O 1.4210 A, O-H 0.9451 A, C-O-H 108.5 deg", methanol()),
    ("c2h6", 0, "C-C 1.5351 A, C-H 1.0940 A, staggered", ethane()),
    ("c2h4", 0, "C=C 1.3387 A, C-H 1.0870 A, H-C-C 121.3 deg", ethene()),
    ("c2h2", 0, "C#C 1.2033 A, C-H 1.0625 A, linear", ethyne()),
    ("co2", 0, "C=O 1.1600 A, linear", carbon_dioxide()),
    ("n2", 0, "N-N 1.09769 A", diatomic(7, 7, 1.09769)),
    ("o2", 0, "O-O 1.20752 A", diatomic(8, 8, 1.20752)),
    ("f2", 0, "F-F 1.41193 A", diatomic(9, 9, 1.41193)),
    ("cl2", 0, "Cl-Cl 1.98716 A", diatomic(17, 17, 1.98716)),
    ("benzene", 0, "C-C 1.3970 A, C-H 1.0840 A, planar ring", benzene()),
    ("h3o+", 1, "O-H 0.9800 A, H-O-H 113.0 deg, total charge +1", hydronium()),
    ("oh-", -1, "O-H 0.9640 A, total charge -1", diatomic(8, 1, 0.9640)),
    ("nh4+", 1, "N-H 1.0310 A, tetrahedral, total charge +1", tetrahedral(7, 1, 1.0310)),
    ("acetate-", -1, "C-C 1.5200 A, C-O 1.2500 A, C-H 1.0900 A, total charge -1",
     acetate()),
    ("rbh", 0, "Rb-H 2.3670 A", diatomic(37, 1, 2.3670)),
    ("agcl", 0, "Ag-Cl 2.2810 A", diatomic(47, 17, 2.2810)),
    ("hi", 0, "H-I 1.6090 A", diatomic(1, 53, 1.6090)),
    ("csf", 0, "Cs-F 2.3450 A", diatomic(55, 9, 2.3450)),
    ("au2", 0, "Au-Au 2.4720 A", diatomic(79, 79, 2.4720)),
    ("pbh4", 0, "Pb-H 1.7500 A, tetrahedral", tetrahedral(82, 1, 1.7500)),
    ("ar3_equilateral", 0, "Ar-Ar 3.8 A, equilateral triangle", argon_trimer("equilateral")),
    ("ar3_linear", 0, "Ar-Ar 3.8 A, collinear", argon_trimer("linear")),
]


def check(name: str, atoms: list[dict]) -> None:
    for i, a in enumerate(atoms):
        for j, b in enumerate(atoms[i + 1:], start=i + 1):
            distance = math.dist(a["position"], b["position"])
            if distance < 0.5:
                raise SystemExit(f"{name}: atoms {i} and {j} are {distance:.3f} A apart")
    # The construction angles, spot-checked where the list names one.
    if name == "h2o":
        assert abs(angle_degrees(atoms[1]["position"], atoms[2]["position"]) - 104.45) < 1e-9
    if name == "nh3":
        for i in range(1, 4):
            for j in range(i + 1, 4):
                a = [x - y for x, y in zip(atoms[i]["position"], atoms[0]["position"])]
                b = [x - y for x, y in zip(atoms[j]["position"], atoms[0]["position"])]
                assert abs(angle_degrees(a, b) - 106.67) < 1e-6, (name, angle_degrees(a, b))
    if name == "c2h6":
        assert abs(math.dist(atoms[0]["position"], atoms[1]["position"]) - 1.5351) < 1e-12
    if name == "h3o+":
        for i in range(1, 4):
            for j in range(i + 1, 4):
                assert abs(angle_degrees(atoms[i]["position"], atoms[j]["position"]) - 113.0) < 1e-6


def main() -> None:
    molecules = []

    for name, charge, note, atoms in MOLECULES:
        check(name, atoms)
        molecules.append({
            "name": name,
            "charge": charge,
            "note": note,
            "atoms": [{"z": atom["z"],
                       "position": [value / ANGSTROM_PER_BOHR for value in atom["position"]]}
                      for atom in atoms],
        })

    # The S22 complexes are imported from the benchmark database by
    # tools/oracle/import_s22.py, already in Bohr; merged here so the fixture
    # set and its generated header carry one order.
    s22_path = ROOT / "tests" / "data" / "s22_geometries.json"
    s22_provenance = None

    if s22_path.exists():
        imported = json.loads(s22_path.read_text(encoding="utf-8"))
        s22_provenance = imported["provenance"]

        for molecule in imported["molecules"]:
            molecules.append({
                "name": molecule["name"],
                "charge": molecule["charge"],
                "note": f"BEGDB S22 complex {molecule['begdbId']}, "
                        f"sha256 {molecule['sha256']}",
                "atoms": molecule["atoms"],
            })

    document = {
        "provenance": {
            "description": "Dispersion fixture geometries for finite-difference and "
                           "reference-program checks",
            "units": "Bohr",
            "atom_order": "each molecule lists its atoms in the fixed order every consumer uses",
            "construction": "standard experimental bond lengths and angles, named per molecule; "
                            "this file is the source of record",
            "s22": s22_provenance,
        },
        "molecules": molecules,
    }

    DATA.parent.mkdir(parents=True, exist_ok=True)
    DATA.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")

    HEADER.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "// Generated by tools/oracle/build_fixtures.py from tests/data/dispersion_fixtures.json.",
        "// The JSON file is the source of record; regenerate rather than hand-edit.",
        "#pragma once",
        "",
        "#include <array>",
        "#include <cstddef>",
        "#include <iterator>",
        "#include <string_view>",
        "#include <vector>",
        "",
        "namespace excgrid::test {",
        "",
        "/// One fixture atom: its element and its position in Bohr.",
        "struct FixtureAtom {",
        "    int atomicNumber;",
        "    std::array<double, 3> position;",
        "};",
        "",
        "/// One fixture molecule: a fixed name, its total charge and its atoms in fixed order.",
        "struct DispersionFixture {",
        "    std::string_view name;",
        "    int charge;",
        "    std::vector<FixtureAtom> atoms;",
        "};",
        "",
    ]

    for molecule in molecules:
        symbol = molecule["name"].replace("+", "Plus").replace("-", "Minus")
        variable = "k" + symbol.title().replace("_", "")
        atoms = ", ".join(
            "{%d, {%.17g, %.17g, %.17g}}" % (atom["z"], *atom["position"])
            for atom in molecule["atoms"])
        lines.append(f"inline constexpr FixtureAtom {variable}Atoms[] = {{{atoms}}};")
        lines.append("")

    lines.append("/// The fixture set, in the documented order.")
    lines.append("inline std::vector<DispersionFixture> DispersionFixtures() {")
    lines.append("    return {")

    for molecule in molecules:
        symbol = molecule["name"].replace("+", "Plus").replace("-", "Minus")
        variable = "k" + symbol.title().replace("_", "")
        lines.append(f'        {{"{molecule["name"]}", {molecule["charge"]},')
        lines.append(f"         std::vector<FixtureAtom>(std::begin({variable}Atoms),")
        lines.append(f"                             std::end({variable}Atoms))}},")

    lines += [
        "    };",
        "}",
        "",
        "} // namespace excgrid::test",
        "",
    ]

    HEADER.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {DATA.relative_to(ROOT)} ({len(molecules)} molecules)")
    print(f"wrote {HEADER.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
