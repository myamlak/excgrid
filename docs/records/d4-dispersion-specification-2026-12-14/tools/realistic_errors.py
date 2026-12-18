#!/usr/bin/env python3
"""Error aggregation over the mstore test collection for the D4 convention variants.

Reads one energies file produced elsewhere (the fixed build, the `papers`
variant, the single-convention ablations, and the dftd4 4.3.1 reference; all
at the same mstore v0.4.0 geometries, PBE-D4 with ATM on, energies in Hartree)
and computes, per mstore collection and per variant, the quantities the paper
reports, all in kcal/mol relative to the reference:

  - conformer sets (but14diol, upu23, amino20x4): the energy relative to the
    lowest conformer of the group, compared with the reference's relative
    energy.  amino20x4 groups by the prefix before the first underscore (one
    group per amino acid); the other sets are one group each.
  - complexes (heavy28, il16): the interaction energy E(complex) minus the
    monomer energies, where the monomers are separate records.  heavy28 names
    a heterodimer "<monomer>_<monomer>" and a homodimer "<monomer>_2"; il16
    names a pair "<pair>" with the ions "<pair>A"/"<pair>B".  The bare
    monomer records are partners, not scored rows.  A complex whose monomers
    are not records is scored as an absolute per-atom difference instead.
  - everything else (mb16_43, f_block, rc21): the absolute D4 energy
    difference per atom.

A variant may cover fewer records than the reference; only the records present
in both are scored, and each variant's N is reported.

The input format is::

    {"method": "pbe-d4, ATM on", "three_body": true,
     "charges": {"<collection>": {"<record>": <total charge>, ...}, ...},
     "energies": {"dftd4-4.3.1": {"<collection>": {"<record>": {
                      "energy": <Eh>, "charge": q, "uhf": u, "nat": n}, ...}},
                  "fixed": {...}, "papers": {...}, "<ablation>": {...}}}

A flat legacy shape is also accepted: a "variants" block of plain Hartree
floats instead of the "energies" block of record objects.

The `charges` block and every per-record `charge` field are checked against
mstore's own record charges when the `--charges` table is given (il16 stores
neutral ion pairs with +1/-1 ions, rc21 mixes 0 and +1, upu23 is -1
throughout; everything else 0).  The atom counts for the per-atom quantities
come from the same table (`--charges`, produced by `parse_mstore.py
--charges`); it also supplies nat.

The output is measurements/realistic_errors.json with, per set and variant,
N, MAD and max, and the dominant convention per set (the ablation whose
reversion gives the largest MAD).

Usage:
    python -I tools/realistic_errors.py --energies <energies.json> \
        --charges <charges.json> --out measurements/realistic_errors.json
    python -I tools/realistic_errors.py --selftest

`--charges` is the JSON {"<collection>": {"<record>": {"charge": q,
"uhf": u, "nat": n}}} from `parse_mstore.py --charges`; it may be omitted
only if every set is conformer or complex.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HARTREE_TO_KCAL = 627.5094740631
REFERENCE = "dftd4-4.3.1"
LISTED_VARIANT = "papers"
CONFORMER_SETS = {"but14diol": "all", "upu23": "all", "amino20x4": "prefix"}
COMPLEX_SETS = {"heavy28", "il16"}


def _cal(eh: float) -> float:
    return eh * HARTREE_TO_KCAL


def _conformer_groups(collection: str, records: list[str]) -> dict[str, list[str]]:
    if CONFORMER_SETS.get(collection, "all") == "prefix":
        groups: dict[str, list[str]] = {}
        for name in records:
            groups.setdefault(name.split("_", 1)[0], []).append(name)
        return groups
    return {collection: sorted(records)}


def _monomer_names(collection: str, names: list[str]) -> set[str]:
    """The records of a complex set that are monomers of other records."""
    parts: set[str] = set()
    if collection == "heavy28":
        for name in names:
            if name.endswith("_2"):
                parts.add(name[:-2])
            elif "_" in name:
                parts.update(name.split("_"))
    elif collection == "il16":
        for name in names:
            if name.endswith(("A", "B")):
                parts.add(name)
    return parts


def _monomers(collection: str, name: str, records: set[str]) -> list[str] | None:
    if collection == "heavy28":
        if name.endswith("_2"):
            part = name[:-2]
            return [part, part] if part in records else None
        parts = name.split("_")
        if len(parts) == 2 and all(p in records for p in parts):
            return parts
        return None
    if collection == "il16":
        pair = [name + "A", name + "B"]
        if all(p in records for p in pair):
            return pair
        return None
    return None


def _per_atom(collection: str, name: str, delta_eh: float,
              table: dict[str, dict[str, dict]]) -> float:
    try:
        n = table[collection][name]["nat"]
    except KeyError as exc:
        raise KeyError(
            f"{collection}:{name}: no atom count for the per-atom quantity"
        ) from exc
    return _cal(delta_eh) / n


def _record_quantities(collection: str, records: dict[str, float],
                       variable: dict[str, float],
                       table: dict[str, dict[str, dict]]) -> dict[str, dict]:
    """One quantity per record present in both maps, kcal/mol vs the reference.

    The quantity is the variant-minus-reference difference of the reported
    observable: the conformer-relative energy, the interaction energy, or the
    per-atom energy.
    """
    names = sorted(set(records) & set(variable))
    out: dict[str, dict] = {}
    if collection in CONFORMER_SETS:
        for group in _conformer_groups(collection, names).values():
            ref_min = min(records[n] for n in group)
            var_min = min(variable[n] for n in group)
            for n in group:
                out[n] = {"quantity": _cal((variable[n] - var_min)
                                           - (records[n] - ref_min)),
                          "kind": "conformer-relative"}
        return out
    if collection in COMPLEX_SETS:
        present = set(records) & set(variable)
        monomers_of = _monomer_names(collection, sorted(present))
        for n in names:
            if n in monomers_of:
                continue
            monomers = _monomers(collection, n, present)
            if monomers is not None:
                ref_int = records[n] - sum(records[m] for m in monomers)
                var_int = variable[n] - sum(variable[m] for m in monomers)
                out[n] = {"quantity": _cal(var_int - ref_int),
                          "kind": "interaction"}
            else:
                out[n] = {"quantity": _per_atom(collection, n,
                                                variable[n] - records[n], table),
                          "kind": "per-atom"}
        return out
    for n in names:
        out[n] = {"quantity": _per_atom(collection, n,
                                        variable[n] - records[n], table),
                  "kind": "per-atom"}
    return out


def _verify_charges(energies: dict, table: dict[str, dict[str, dict]]) -> None:
    charges = energies.get("charges")
    if charges:
        for collection, records in charges.items():
            for name, q in records.items():
                try:
                    expected = table[collection][name]["charge"]
                except KeyError as exc:
                    raise KeyError(
                        f"charges: {collection}:{name} is not in the table") from exc
                value = q["charge"] if isinstance(q, dict) else q
                if abs(float(value) - expected) > 1e-9:
                    raise ValueError(
                        f"charges: {collection}:{name} is {value}, "
                        f"mstore says {expected}")

def _normalize(energies: dict,
               table: dict[str, dict[str, dict]]) -> dict[str, dict[str, dict[str, float]]]:
    """Variant -> collection -> record -> energy (Hartree).

    Accepts the agreed excgrid shape (an "energies" block whose records are
    {"energy", "charge", "uhf", "nat"} objects) and the flat legacy shape
    (a "variants" block of plain floats).  A per-record charge field is
    checked against the mstore table when present.
    """
    raw = energies.get("energies", energies.get("variants"))
    if not isinstance(raw, dict):
        raise KeyError("energies file has neither an energies nor a variants block")
    normalized: dict[str, dict[str, dict[str, float]]] = {}
    for variant, collections in raw.items():
        normalized[variant] = {}
        for collection, records in collections.items():
            flat: dict[str, float] = {}
            for name, value in records.items():
                if isinstance(value, dict):
                    flat[name] = float(value["energy"])
                    if "charge" in value:
                        try:
                            expected = table[collection][name]["charge"]
                        except KeyError as exc:
                            raise KeyError(
                                f"record charge: {collection}:{name} is not in "
                                "the table") from exc
                        if abs(float(value["charge"]) - expected) > 1e-9:
                            raise ValueError(
                                f"record charge: {collection}:{name} is "
                                f"{value['charge']}, mstore says {expected}")
                else:
                    flat[name] = float(value)
            normalized[variant][collection] = flat
    return normalized


def aggregate(energies: dict, table: dict[str, dict[str, dict]]) -> dict:
    _verify_charges(energies, table)
    variants = _normalize(energies, table)
    reference = variants[REFERENCE]
    result = {"method": energies.get("method", ""),
              "reference": REFERENCE, "sets": {}, "dominant": {}}
    for collection in sorted(reference):
        records = reference[collection]
        shape = ("conformer" if collection in CONFORMER_SETS
                 else "complex" if collection in COMPLEX_SETS
                 else "absolute")
        set_entry: dict = {"shape": shape, "n": len(records), "variants": {}}
        for variant in variants:
            if variant == REFERENCE or collection not in variants[variant]:
                continue
            per_record = _record_quantities(collection, records,
                                            variants[variant][collection], table)
            values = [row["quantity"] for row in per_record.values()]
            kinds = {row["kind"] for row in per_record.values()}
            if len(kinds) != 1:
                raise ValueError(f"{collection}:{variant}: mixed quantities {kinds}")
            set_entry["variants"][variant] = {
                "kind": kinds.pop(),
                "n": len(values),
                "mad": sum(abs(v) for v in values) / len(values),
                "max": max(abs(v) for v in values),
            }
        ablations = [v for v in set_entry["variants"]
                     if v not in (LISTED_VARIANT, "fixed")]
        if ablations:
            dominant = max(ablations,
                           key=lambda v: set_entry["variants"][v]["mad"])
            set_entry["dominant_convention"] = dominant
            result["dominant"][collection] = dominant
        result["sets"][collection] = set_entry
    return result


SET_NAMES = {
    "heavy28": "Heavy-element dimers",
    "il16": "Ionic liquids",
    "mb16_43": "Artificial molecules",
    "f_block": "f-block compounds",
    "amino20x4": "Amino-acid conformers",
    "upu23": "Dinucleotide conformers",
    "but14diol": "Butane-1,4-diol conformers",
    "rc21": "Radical-cation reactions",
}
KIND_NAMES = {
    "interaction": "interaction",
    "conformer-relative": "conformer",
    "per-atom": "per atom",
}
RULE_NAMES = {
    "ablate-cap": "cap",
    "ablate-counts": "counting coordination number",
    "ablate-clip": "zero clip",
    "ablate-xelement": "partner parameters",
    "ablate-charge": "neutral partner reference",
    "ablate-precision": "data precision",
}


def latex_table(result: dict) -> str:
    """The Letter's table as LaTeX, from the aggregated record."""
    def _cal(x):
        value = 1000.0 * x
        return f"{value:.2f}" if value < 1.0 else f"{value:.1f}"

    lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Mean and largest absolute change of D4 energies on the",
        r"\textsc{mstore} sets, in cal/mol, when conventions 1 and 3--6 are omitted",
        r"together. The variant without these conventions also uses reference data rounded to seven",
        r"decimals, which changes the entries by less than $2\times10^{-4}$\,cal/mol. For",
        r"dimers and ionic liquids the quantity is the interaction energy, for",
        r"conformers the energy relative to the lowest conformer, and for the other",
        r"sets the change of each total energy divided by its number of atoms. $N$ is",
        r"the number of values: an interaction energy needs the complex and its",
        r"fragments, some of which are shared, so the 38 dimer structures yield 28 values and the 48 ionic-liquid",
        r"structures yield 16. The last column names the convention whose omission",
        r"changes the set most (names as in Table~\ref{tab:conventions}).}",
        r"\label{tab:realistic}",
        r"\small",
        r"\begin{tabular}{llrrrl}",
        r"\toprule",
        r"Set & Quantity & $N$ & Mean & Max & Main convention \\",
        r"\midrule",
    ]
    for collection in SET_NAMES:
        entry = result["sets"].get(collection)
        if not entry:
            continue
        row = entry["variants"].get(LISTED_VARIANT)
        if not row:
            continue
        dominant = RULE_NAMES.get(entry.get("dominant_convention", ""), "--")
        lines.append(
            f"{SET_NAMES[collection]} & {KIND_NAMES[row['kind']]} & "
            f"{row['n']} & {_cal(row['mad'])} & {_cal(row['max'])} & {dominant} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(lines) + "\n"


def _selftest() -> None:
    ref = {
        "but14diol": {"b1": -100.0, "b2": -100.002, "b3": -99.999},
        "heavy28": {"bih3": -10.0, "h2o": -1.0, "bih3_h2o": -11.01,
                    "bih3_2": -20.002},
        "il16": {"il1": -50.0, "il1A": -20.0, "il1B": -29.99},
        "f_block": {"LaCl3": -5.0},
    }
    table = {
        "but14diol": {n: {"charge": 0.0, "uhf": 0, "nat": 16}
                      for n in ("b1", "b2", "b3")},
        "heavy28": {"bih3": {"charge": 0.0, "uhf": 0, "nat": 4},
                    "h2o": {"charge": 0.0, "uhf": 0, "nat": 3},
                    "bih3_h2o": {"charge": 0.0, "uhf": 0, "nat": 7},
                    "bih3_2": {"charge": 0.0, "uhf": 0, "nat": 8}},
        "il16": {"il1": {"charge": 0.0, "uhf": 0, "nat": 30},
                 "il1A": {"charge": 1.0, "uhf": 0, "nat": 10},
                 "il1B": {"charge": -1.0, "uhf": 0, "nat": 20}},
        "f_block": {"LaCl3": {"charge": 0.0, "uhf": 1, "nat": 4}},
    }
    variants = {
        REFERENCE: ref,
        "fixed": ref,
        "papers": {
            "but14diol": {"b1": -100.0, "b2": -100.002, "b3": -99.999},
            "heavy28": {"bih3": -10.0, "h2o": -1.0, "bih3_h2o": -11.002,
                        "bih3_2": -20.0},
            "il16": {"il1": -50.0, "il1A": -20.0, "il1B": -29.99},
            "f_block": {"LaCl3": -5.0},
        },
        "no_cap": {
            "but14diol": {"b1": -100.0, "b2": -100.0, "b3": -100.0},
            "heavy28": {"bih3": -10.0, "h2o": -1.0, "bih3_h2o": -11.01,
                    "bih3_2": -20.002},
            "il16": {"il1": -50.0, "il1A": -20.0, "il1B": -29.99},
            "f_block": {"LaCl3": -5.0},
        },
    }
    result = aggregate({"method": "pbe-d4, ATM on", "variants": variants}, table)

    conf = result["sets"]["but14diol"]["variants"]["no_cap"]
    # Reference relative energies: b1 +2, b2 0, b3 +3 mEh; the variant's are
    # all 0.  Differences -2, 0, -3 mEh give MAD 5/3 mEh and max 3 mEh.
    assert abs(conf["mad"] - (5e-3 / 3) * HARTREE_TO_KCAL) < 1e-9, conf
    assert abs(conf["max"] - 3e-3 * HARTREE_TO_KCAL) < 1e-9, conf
    assert conf["kind"] == "conformer-relative"

    inter = result["sets"]["heavy28"]["variants"]["papers"]
    # Two scored complexes (the bare monomers are partners, not rows): the
    # reference interactions are -10 and -2 mEh, the variant's -2 and 0 mEh,
    # so the differences are +8 and +2 mEh.
    assert inter["kind"] == "interaction"
    assert inter["n"] == 2, inter
    assert abs(inter["max"] - 8e-3 * HARTREE_TO_KCAL) < 1e-9, inter
    assert abs(inter["mad"] - 5e-3 * HARTREE_TO_KCAL) < 1e-9, inter

    # The fixed variant reproduces the reference everywhere.
    for set_entry in result["sets"].values():
        fixed = set_entry["variants"]["fixed"]
        assert abs(fixed["mad"]) < 1e-12 and abs(fixed["max"]) < 1e-12

    assert result["dominant"]["but14diol"] == "no_cap"
    assert abs(result["sets"]["f_block"]["variants"]["papers"]["max"]) < 1e-12

    # A charges block that disagrees with mstore is refused.
    bad = {"method": "pbe", "variants": variants,
           "charges": {"il16": {"il1A": 0.0}}}
    try:
        aggregate(bad, table)
    except ValueError:
        pass
    else:
        raise AssertionError("a wrong charge was accepted")
    good = {"method": "pbe", "variants": variants,
            "charges": {"il16": {"il1A": 1.0, "il1B": -1.0}}}
    aggregate(good, table)

    # The agreed excgrid shape: nested energies with a per-record charge.
    def _nest(flat):
        return {c: {n: {"energy": e, "charge": table[c][n]["charge"],
                        "uhf": table[c][n]["uhf"], "nat": table[c][n]["nat"]}
                    for n, e in recs.items()}
                for c, recs in flat.items()}

    nested = {"method": "pbe-d4, ATM on",
              "energies": {v: _nest(f) for v, f in variants.items()}}
    nested_result = aggregate(nested, table)
    assert abs(nested_result["sets"]["but14diol"]["variants"]["no_cap"]["mad"]
               - conf["mad"]) < 1e-12
    bad_nested = json.loads(json.dumps(nested))
    bad_nested["energies"]["papers"]["il16"]["il1A"]["charge"] = 0.0
    try:
        aggregate(bad_nested, table)
    except ValueError:
        pass
    else:
        raise AssertionError("a wrong per-record charge was accepted")
    print("selftest ok: conformer/interaction/per-atom aggregation and the "
          "dominant-convention rule")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--energies", help="energies JSON (see the docstring)")
    parser.add_argument("--charges", help="the parse_mstore.py --charges table")
    parser.add_argument("--out", default="measurements/realistic_errors.json")
    parser.add_argument("--table", default=None,
                        help="write the Letter's table LaTeX to this path")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)
    if args.selftest:
        _selftest()
        return 0
    if not args.energies:
        parser.error("pass --energies or --selftest")
    energies = json.load(open(args.energies, encoding="utf-8"))
    table = json.load(open(args.charges, encoding="utf-8")) if args.charges else {}
    result = aggregate(energies, table)
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=1)
        handle.write("\n")
    if args.table:
        Path(args.table).write_text(latex_table(result), encoding="utf-8")
    for collection, entry in result["sets"].items():
        row = entry["variants"].get(LISTED_VARIANT)
        if row:
            print(f"{collection:10s} n={row['n']:3d} {row['kind']:18s} "
                  f"papers MAD {row['mad']:8.3f} max {row['max']:8.3f} kcal/mol")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
