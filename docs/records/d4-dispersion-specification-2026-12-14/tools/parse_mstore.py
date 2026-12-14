#!/usr/bin/env python3
"""Parse the molecular collections out of mstore's Fortran sources.

mstore v0.4.0 (github.com/grimme-lab/mstore) embeds each collection in a
Fortran module: a list of `new_record("name", subroutine)` entries and one
subroutine per structure with an atom-count parameter, a symbol list and a
(3, nat) coordinate array in Bohr, filled column-major by `reshape`.

This module extracts `{name: {"symbols": [...], "positions": [[x,y,z],...],
"nat": n, "charge": q, "uhf": u}}` for a collection file.  The charge and
spin are the values each record passes to the structure constructor (zero
when absent): il16 stores neutral ion pairs with +1/-1 ions, rc21 radical
cations at +1, upu23 anions at -1.  The `--selftest` mode checks a few known
entries against the Fortran source (heavy28 first records, the record list
matching the subroutines, atom counts, and the charges of il16, rc21 and
upu23).  `--charges` dumps the total charge and spin of every record in every
collection as JSON, the table both programs must use for the Task D runs.

Usage:
    python -I tools/parse_mstore.py --collection heavy28 <path-to-src/mstore>
    python -I tools/parse_mstore.py --charges <path-to-src/mstore>
    python -I tools/parse_mstore.py --selftest <path-to-src/mstore>
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

COLLECTIONS = ["heavy28", "il16", "mb16_43", "f_block",
               "amino20x4", "upu23", "but14diol", "rc21",
               "polyalanine", "amylose"]

_ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
    "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb "
    "Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re "
    "Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es "
    "Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()


def parse_collection(text: str) -> dict:
    records = {}
    for match in re.finditer(
            r"subroutine\s+(\w+)\(self\)(.*?)end subroutine\s+\1", text, re.S):
        name, body = match.group(1), match.group(2)
        nat_match = re.search(r"nat\s*=\s*(\d+)", body)
        if not nat_match:
            continue
        nat = int(nat_match.group(1))
        head = body.split("xyz", 1)[0]
        symbols = re.findall(r'"([A-Za-z]{1,3})"', head)
        if not symbols:
            # some records list atomic numbers instead of symbols
            num_block = re.search(r"num\(nat\)\s*=\s*\[&?(.*?)\]", head, re.S)
            if num_block:
                zs = [int(z) for z in re.findall(r"\b(\d{1,3})\b",
                                                num_block.group(1))]
                symbols = [_ELEMENTS[z] for z in zs]
        xyz_block = re.search(
            r"xyz\(3,\s*nat\)\s*=\s*reshape\(\s*\[(.*?)\]\s*,\s*&?\s*shape",
            body, re.S)
        if xyz_block is None:
            xyz_block = re.search(r"xyz\(3,\s*nat\)\s*=\s*reshape\(\s*\[(.*?)\]",
                                  body, re.S)
        if xyz_block is None:
            raise ValueError(f"{name}: no xyz reshape block")
        numbers = [float(x) for x in
                   re.findall(r"([-+]?\d+\.\d+)_wp", xyz_block.group(1))]
        if len(symbols) != nat or len(numbers) != 3 * nat:
            raise ValueError(
                f"{name}: nat={nat}, symbols={len(symbols)}, "
                f"coordinates={len(numbers)}")
        positions = [numbers[i:i + 3] for i in range(0, 3 * nat, 3)]
        charge_match = re.search(
            r"parameter\s*::\s*charge\s*=\s*([-+]?\d+(?:\.\d*)?)", body)
        uhf_match = re.search(
            r"parameter\s*::\s*uhf\s*=\s*(\d+)", body)
        records[name] = {"nat": nat, "symbols": symbols,
                         "positions": positions,
                         "charge": float(charge_match.group(1))
                         if charge_match else 0.0,
                         "uhf": int(uhf_match.group(1)) if uhf_match else 0}
    return records


def record_list(text: str) -> list[str]:
    block = text.split("records = [", 1)[1].split("]", 1)[0]
    return re.findall(r'new_record\("([^"]+)"', block)


def selftest(root: Path) -> None:
    path = root / "heavy28.f90"
    text = path.read_text(encoding="utf-8")
    records = parse_collection(text)
    listed = record_list(text)
    assert listed, "no record list parsed"
    missing = [n for n in listed if n not in records]
    assert not missing, f"listed but not defined: {missing[:3]}"
    bih3 = records["bih3"]
    assert bih3["nat"] == 4
    assert bih3["symbols"] == ["Bi", "H", "H", "H"], bih3["symbols"]
    assert abs(bih3["positions"][0][0] - 0.00000000025) < 1e-15
    assert abs(bih3["positions"][0][1] - 1.4460443115) < 1e-12
    assert abs(bih3["positions"][1][0] - 2.71450823725) < 1e-12
    assert bih3["charge"] == 0.0 and bih3["uhf"] == 0
    il16 = parse_collection((root / "il16.f90").read_text(encoding="utf-8"))
    assert il16["il008"]["charge"] == 0.0
    assert il16["il008A"]["charge"] == 1.0 and il16["il008B"]["charge"] == -1.0
    rc21 = parse_collection((root / "rc21.f90").read_text(encoding="utf-8"))
    assert rc21["case_1e"]["charge"] == 1.0
    upu23 = parse_collection((root / "upu23.f90").read_text(encoding="utf-8"))
    assert upu23["upu0a"]["charge"] == -1.0
    # every collection parses
    for name in COLLECTIONS:
        p = root / f"{name}.f90"
        if not p.is_file():
            raise AssertionError(f"missing collection file {p}")
        recs = parse_collection(p.read_text(encoding="utf-8"))
        assert recs, f"{name}: no records"
        print(f"{name:10s} {len(recs):4d} records, "
              f"{sum(r['nat'] for r in recs.values()):6d} atoms")
    print(f"selftest ok: heavy28 record list and bih3 geometry match the source")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", help="path to mstore's src/mstore directory")
    parser.add_argument("--collection", help="collection name to dump as JSON")
    parser.add_argument("--charges", action="store_true",
                        help="dump the total charge (and uhf) of every record "
                             "in every collection as JSON")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    root = Path(args.root)
    if args.selftest:
        selftest(root)
        return 0
    if args.charges:
        import json
        table = {}
        for name in COLLECTIONS:
            path = root / f"{name}.f90"
            if not path.is_file():
                continue
            recs = parse_collection(path.read_text(encoding="utf-8"))
            table[name] = {rec: {"charge": r["charge"], "uhf": r["uhf"],
                                 "nat": r["nat"]}
                           for rec, r in sorted(recs.items())}
        print(json.dumps(table, indent=1))
        return 0
    if args.collection:
        text = (root / f"{args.collection}.f90").read_text(encoding="utf-8")
        records = parse_collection(text)
        import json
        print(json.dumps(records, indent=1))
        return 0
    parser.error("pass --selftest or --collection")
    return 2


if __name__ == "__main__":
    sys.exit(main())
