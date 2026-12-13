#!/usr/bin/env python3
"""Generate src/d4_reference.inc from the published D4 reference-state data.

Each entry carries one reference molecule A_m X_n and the terms equation 5 of
Caldeweyher et al., J. Chem. Phys. 150 (2019) 154122 needs to reduce its
polarizability to a single atom's.  Numbers only: no source code is reproduced.

The data come from the reference implementation's 4.3.1 tag, not its main
branch: main carries post-4.3.1 changes to the reference model.

Each entry also carries the coordination number the reference program bins its
Gaussian counts by (its `refcn` column, distinct from the weighting `refcovcn`
above), because the count rule reads that column and not the weighting one.

Usage:  python tools/gen_d4_reference.py            # writes src/d4_reference.inc
        python tools/gen_d4_reference.py --check    # verifies the committed file
"""

import argparse
import pathlib
import re
import sys
import urllib.request

SOURCE = "https://raw.githubusercontent.com/dftd4/dftd4/v4.3.1/src/dftd4/reference.inc"
ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTPUT = ROOT / "src" / "d4_reference.inc"
OUTPUT_VARIANTS = ROOT / "src" / "d4_reference_variants.inc"

MAX_ELEMENT = 86
N_FREQUENCIES = 23

SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
           "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
           "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl "
           "Mc Lv Ts Og").split()
Z_OF_SYMBOL = {symbol: index + 1 for index, symbol in enumerate(SYMBOLS)}


def fetch(url):
    with urllib.request.urlopen(url, timeout=120) as response:
        return response.read().decode("utf-8", errors="replace")


def scalars(text, name):
    # The source omits the `_wp` suffix on two entries, so it is optional here.
    pattern = r"data\s+%s\s*\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*/\s*([-\d.eE+]+)(?:_wp)?" % name
    return {(int(m.group(1)), int(m.group(2))): float(m.group(3))
            for m in re.finditer(pattern, text)}


def systems(text):
    pattern = r"data\s+refsys\s*\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*/\s*(\d+)"
    return {(int(m.group(1)), int(m.group(2))): int(m.group(3))
            for m in re.finditer(pattern, text)}


def alphas(text):
    pattern = r"data\s+alphaiw\s*\(:,(\d+),\s*(\d+)\)\s*/(.*?)/"
    out = {}

    for m in re.finditer(pattern, text, re.S):
        values = [float(v) for v in re.findall(r"([-\d.]+)_wp", m.group(3))]
        if len(values) != N_FREQUENCIES:
            raise SystemExit("state (%s,%s): %d frequencies, expected %d"
                             % (m.group(1), m.group(2), len(values), N_FREQUENCIES))
        out[(int(m.group(1)), int(m.group(2)))] = values

    return out


def names(text):
    """Each state's reference system, by the formula the data names it by."""
    out = {}
    current = None

    for line in text.split("\n"):
        header = re.match(r"\s*!\s*REF\s+(\S+)", line)
        if header:
            current = header.group(1)

        state = re.match(r"\s*data\s+alphaiw\s*\(:,\s*(\d+),\s*(\d+)\)", line)
        if state and current is not None:
            out[(int(state.group(1)), int(state.group(2)))] = current

    return out


def formula_atoms(name):
    """The atom counts a reference system's formula name states."""
    return {symbol: int(count or 1)
            for symbol, count in re.findall(r"([A-Z][a-z]?)(\d*)", name) if symbol}


def only_other(atoms, symbol):
    others = [other for other in atoms if other != symbol]
    if len(others) != 1:
        return None
    return others[0]


def secondary(text):
    """The secondary reference systems, by their own index.

    Each is where the subtraction of equation 5 takes one atom's polarizability from.
    """
    charge = {int(m.group(1)): float(m.group(2))
              for m in re.finditer(r"data\s+secq\s*\(\s*(\d+)\s*\)\s*/\s*([-\d.eE+]+)(?:_wp)?", text)}
    scale = {int(m.group(1)): float(m.group(2))
             for m in re.finditer(r"data\s+sscale\s*\(\s*(\d+)\s*\)\s*/\s*([-\d.eE+]+)(?:_wp)?", text)}
    alpha = {}

    for m in re.finditer(r"data\s+secaiw\s*\(:,\s*(\d+)\)\s*/(.*?)/", text, re.S):
        values = [float(v) for v in re.findall(r"([-\d.]+)_wp", m.group(2))]
        if len(values) != N_FREQUENCIES:
            raise SystemExit("secondary system %s: %d frequencies, expected %d"
                             % (m.group(1), len(values), N_FREQUENCIES))
        alpha[int(m.group(1))] = values

    out = []

    for index in sorted(alpha):
        if index not in charge or index not in scale:
            raise SystemExit("secondary system %d carries no charge or scale" % index)
        out.append({"index": index, "charge": charge[index], "scale": scale[index],
                    "alpha": alpha[index]})

    return out


def parse(text):
    # The model applies the classical (`cls`) charge set; the source's other five sets are unused here.
    charge = scalars(text, "clsq")
    cn = scalars(text, "refcovcn")
    binningCn = scalars(text, "refcn")
    system = systems(text)
    alpha = alphas(text)
    name = names(text)
    share = scalars(text, "ascale")
    hcount = scalars(text, "hcount")
    xcharge = scalars(text, "clsh")

    for table, label in ((share, "ascale"), (hcount, "hcount"), (xcharge, "clsh")):
        missing = sorted(state for state in alpha if state not in table)
        if missing:
            raise SystemExit("%s is missing for %s" % (label, missing[:4]))

    elements = []

    for z in range(1, MAX_ELEMENT + 1):
        states = sorted(i for (i, zz) in cn if zz == z)
        if not states:
            raise SystemExit("element %d carries no reference states" % z)
        if states != list(range(1, len(states) + 1)):
            raise SystemExit("element %d reference indices are not 1..n" % z)

        # The data's last element has no reference polarizabilities, so the table stops there.
        if any((i, z) not in alpha for i in states):
            if z != MAX_ELEMENT:
                raise SystemExit("element %d is incomplete but is not the last" % z)
            break

        rows = []
        for i in states:
            atoms = formula_atoms(name[(i, z)])
            symbol = SYMBOLS[z - 1]
            if symbol not in atoms:
                raise SystemExit("state (%d,%d) is named %s, which holds no %s"
                                 % (i, z, name[(i, z)], symbol))

            own = atoms[symbol]
            others = sum(count for other, count in atoms.items() if other != symbol)

            # The published share is 1/m of the named molecule; anything else means name and numbers disagree.
            if abs(share[(i, z)] * own - 1.0) > 1e-6:
                raise SystemExit("state (%d,%d) is named %s with %d %s but its share is %.8f"
                                 % (i, z, name[(i, z)], own, symbol, share[(i, z)]))

            other = only_other(atoms, symbol)

            # The atom count is carried as published, not enforced; a mismatch goes into the row's note.
            note = ""

            if others == 0:
                if abs(hcount[(i, z)]) > 1e-9:
                    note = " (published count %.4f of no other atom)" % hcount[(i, z)]
            elif other is not None and abs(hcount[(i, z)] - others) > 1e-9:
                note = " (published count %.4f of %d)" % (hcount[(i, z)], others)

            rows.append({
                "system": system[(i, z)],
                "cn": cn[(i, z)],
                "binCN": binningCn[(i, z)],
                "charge": charge[(i, z)],
                "alpha": alpha[(i, z)],
                "name": name[(i, z)],
                "scale": share[(i, z)],
                "xCount": hcount[(i, z)],
                "xCharge": xcharge[(i, z)],
                # The reference program scales the subtraction term with the
                # secondary system's own index used as an atomic number, not
                # with the element the formula names.  A bare-atom state's
                # xCount is zero, so its value is unused either way.
                "xElement": system[(i, z)],
                "other": other,
                "note": note,
            })
        elements.append(rows)

    return elements


def emit(elements, refs):
    out = []
    add = out.append
    add("// Generated by tools/gen_d4_reference.py from the published DFT-D4")
    add("// reference-state data; do not edit by hand.  Numeric values only, from")
    add("// Caldeweyher, Ehlert, Hansen, Neugebauer, Spicher, Bannwarth, Grimme,")
    add("// J. Chem. Phys. 150 (2019) 154122 (the model), as carried by the")
    add("// reference implementation's generated data (see THIRD_PARTY_NOTICES.md).")
    add("//")
    add("// Self-sufficient: clang-format's include sort may place this file ahead")
    add("// of the consumer's headers, so it carries its own includes.")
    add("")
    add("#include <array>")
    add("#include <cstddef>")
    add("")
    add("namespace excgrid::d4tables {")
    add("")
    add("// The number of frequencies each reference polarizability is given at,")
    add("// which is the model's Casimir-Polder grid size.")
    add("constexpr std::size_t kReferenceFrequencies = %d;" % N_FREQUENCIES)
    add("")
    add("// The largest atomic number the published reference data covers: its")
    add("// last element has no reference polarizabilities, so the table stops")
    add("// one short of the parameter tables' own range.")
    add("constexpr int kReferenceMaxElement = %d;" % len(elements))
    add("")
    add("// One reference system of an element, as the published data carries it:")
    add("// the molecule a state of the element is drawn from, and the terms the")
    add("// model's equation 5 needs to reduce that molecule's polarizability to")
    add("// the element's own atom.  The polarizabilities are the MOLECULE's, so")
    add("// they are m times too large until the reduction is applied.")
    add("struct ElementReference {")
    add("    int system; ///< The reference system the state is taken from.")
    add("    double coordinationNumber; ///< Its reference coordination number (the weighting CN).")
    add("    double binningCoordinationNumber; ///< The CN the reference program bins its counts by.")
    add("    double charge; ///< Its reference partial charge.")
    add("    int xElement; ///< The secondary system's index, used as an atomic number; 0 for none.")
    add("    double xScale; ///< That element's share of the molecule, its own 1/m.")
    add("    double xCount; ///< How many of its atoms the molecule carries.")
    add("    double xCharge; ///< The charge each of those atoms carries in it.")
    add("    double xReferenceCharge; ///< The program's reference charge for it, always 0.")
    add("    std::array<double, kReferenceFrequencies> xAlpha; ///< Its polarizabilities there.")
    add("    double scale; ///< This element's own share of the molecule, 1/m.")
    add("    std::array<double, kReferenceFrequencies> alpha; ///< The molecule's alpha(iw).")
    add("};")
    add("")
    add("// The reference states of each element, flat: element z's row of")
    add("// kReferenceCount[z] states starts at kReferenceOffset[z].")
    counts = ", ".join(str(len(rows)) for rows in elements)
    add("inline constexpr int kReferenceCount[] = {%s};" % counts)
    add("")

    offsets = []
    running = 0
    for rows in elements:
        offsets.append(running)
        running += len(rows)
    add("inline constexpr int kReferenceOffset[] = {%s};" % ", ".join(str(o) for o in offsets))
    add("")
    add("// One entry per element and reference state, in element order and, within")
    add("// an element, in the source's own reference order.")
    add("inline constexpr ElementReference kElementReference[] = {")
    for z, rows in enumerate(elements, start=1):
        for i, r in enumerate(rows, start=1):
            values = ", ".join("%.7f" % v for v in r["alpha"])
            partner = next(entry for entry in refs if entry["index"] == r["system"])
            add("    // Z = %d, reference %d: %s%s" % (z, i, r["name"], r["note"]))
            add("    {%d, %.17g, %.17g, %.17g, %d, %.8f, %.7f, %.8f, %.8f," % (
                r["system"], r["cn"], r["binCN"], r["charge"], r["xElement"],
                partner["scale"], r["xCount"], r["xCharge"], 0.0))
            xvalues = ", ".join("%.7f" % v for v in partner["alpha"])
            add("     {")
            add("         %s," % xvalues)
            add("     },")
            add("     %.8f, {" % r["scale"])
            add("         %s," % values)
            add("     }},")
    add("};")
    add("")
    add("} // namespace excgrid::d4tables")
    add("")
    return "\n".join(out)


def emit_variants(elements, refs):
    """The per-row overrides a measurement build selects one at a time.

    A normal build never reads these arrays.  They carry what a build with
    EXCGRID_D4_CONVENTIONS set to "papers" or to one "ablate-*" value needs:
    the values each reverted convention read before the 0.26.0 correction, at
    the precision that correction's predecessor emitted.
    """
    out = []
    add = out.append
    add("// Generated by tools/gen_d4_reference.py alongside src/d4_reference.inc;")
    add("// do not edit by hand.  One entry per reference state, in the order of")
    add("// kElementReference.  These arrays serve measurement builds that select")
    add("// a reverted convention with EXCGRID_D4_CONVENTIONS; a normal build")
    add("// reads none of them.")
    add("")
    add("#include <array>")
    add("#include <cstddef>")
    add("")
    add("namespace excgrid::d4tables {")
    add("")
    total = sum(len(rows) for rows in elements)

    def array(name, description, element_type, fmt, value):
        add("// %s" % description)
        add("inline constexpr std::array<%s, %d> %s = {" % (element_type, total, name))
        for z, rows in enumerate(elements, start=1):
            add("    // Z = %d" % z)
            add("    %s," % ", ".join(fmt % value(r) for r in rows))
        add("};")
        add("")

    array("kLegacyCoordinationNumber",
          "The weighting CN as the pre-0.26.0 emission rounded it.",
          "double", "%.7f", lambda r: r["cn"])
    array("kLegacyCharge",
          "The reference partial charge as the pre-0.26.0 emission rounded it.",
          "double", "%.7f", lambda r: r["charge"])
    array("kChemicalXElement",
          "The element the reference formula names, where the fixed table carries "
          "the secondary system's index.",
          "int", "%d",
          lambda r: Z_OF_SYMBOL[r["other"]] if r["other"] is not None else 0)
    array("kLegacyReferenceCharge",
          "The secondary molecule's own reference charge, where the fixed table "
          "carries zero.",
          "double", "%.8f",
          lambda r: next(e for e in refs if e["index"] == r["system"])["charge"])

    add("} // namespace excgrid::d4tables")
    add("")
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="verify the committed files instead of writing them")
    parser.add_argument("--source", default=SOURCE,
                        help="override the source URL (for offline re-runs)")
    args = parser.parse_args()

    text = fetch(args.source)
    elements = parse(text)
    refs = secondary(text)
    rendered = emit(elements, refs)
    rendered_variants = emit_variants(elements, refs)

    if args.check:
        for path, rendered_file in ((OUTPUT, rendered),
                                    (OUTPUT_VARIANTS, rendered_variants)):
            committed = path.read_text(encoding="utf-8")
            if committed != rendered_file:
                sys.exit("%s is stale; re-run without --check" % path.name)
            print("%s is current" % path.name)
        return

    for path, rendered_file in ((OUTPUT, rendered),
                                (OUTPUT_VARIANTS, rendered_variants)):
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(rendered_file)
        print("wrote %s" % path)


if __name__ == "__main__":
    main()
