#!/usr/bin/env python3
"""Writes tests/data/libxc_values.inc: values of Libxc for the functionals of
include/excgrid/vector/catalogue_more.inc.

The names of Libxc come from the tables in docs/functional-list.md. Libxc is that of the
installed pyscf, see requirements-verif.txt.

    python3 tools/gen_libxc_values.py            # writes the file
    python3 tools/gen_libxc_values.py --check    # compares numbers, and the names of the page
"""

import argparse
import ctypes
import pathlib
import re
import sys

import pyscf

from oracle_citations import print_oracle_citations

ROOT = pathlib.Path(__file__).resolve().parent.parent
CATALOGUE = ROOT / "include/excgrid/vector/catalogue_more.inc"
PAGE = ROOT / "docs/functional-list.md"
OUTPUT = ROOT / "tests/data/libxc_values.inc"

# rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB; the points of tests/libxc_values_test.cpp.
POINTS = (
    (0.31, 0.22, 0.12, 0.05, 0.07, 0.31, 0.24),
    (0.02, 0.013, 9e-5, -2e-5, 4e-5, 0.0021, 0.0014),
    (1.7, 1.7, 2.3, 2.3, 2.3, 4.4, 4.4),
)
POLARIZED = 2


def load_libxc():
    folder = pathlib.Path(pyscf.__file__).parent / "lib/deps"
    paths = sorted(folder.glob("lib*/libxc.*"))
    if not paths:
        sys.exit(f"no Libxc in {folder}")
    library = ctypes.CDLL(str(paths[0]))
    library.xc_func_alloc.restype = ctypes.c_void_p
    library.xc_version_string.restype = ctypes.c_char_p
    for name in ("xc_func_init", "xc_func_end", "xc_func_free"):
        getattr(library, name).argtypes = [ctypes.c_void_p] + [ctypes.c_int] * (
            2 if name == "xc_func_init" else 0
        )
    for name in ("xc_func_set_dens_threshold", "xc_func_set_zeta_threshold"):
        getattr(library, name).argtypes = [ctypes.c_void_p, ctypes.c_double]
    return library


def array(values):
    return (ctypes.c_double * len(values))(*values)


def evaluate(library, name, point):
    """The energy density and its first derivatives of one functional of Libxc."""
    number = library.xc_functional_get_number(name.encode())
    if number < 0:
        sys.exit(f"Libxc does not know {name}")
    functional = library.xc_func_alloc()
    library.xc_func_init(functional, number, POLARIZED)
    family = name.removeprefix("hyb_").split("_")[0]
    library.xc_func_set_dens_threshold(functional, 1e-30)
    library.xc_func_set_zeta_threshold(functional, 1e-30)
    rho, sigma, laplacian, tau = array(point[:2]), array(point[2:5]), array((0, 0)), array(point[5:])
    energy, by_rho, by_sigma = array((0,)), array((0, 0)), array((0, 0, 0))
    by_laplacian, by_tau = array((0, 0)), array((0, 0))
    handle, one = ctypes.c_void_p(functional), ctypes.c_size_t(1)

    if family == "mgga":
        library.xc_mgga_exc_vxc(
            handle, one, rho, sigma, laplacian, tau, energy, by_rho, by_sigma, by_laplacian, by_tau
        )
        count = 8
    elif family == "gga":
        library.xc_gga_exc_vxc(handle, one, rho, sigma, energy, by_rho, by_sigma)
        count = 6
    else:
        library.xc_lda_exc_vxc(handle, one, rho, energy, by_rho)
        count = 3

    library.xc_func_end(functional)
    library.xc_func_free(functional)
    return [energy[0] * (rho[0] + rho[1]), *by_rho, *by_sigma, *by_tau][:count]


def names_of_page():
    """Name of excgrid -> names of Libxc whose sum it is."""
    rows = re.findall(r"^\| `(\w+)` \| ([^|]+) \|", PAGE.read_text(encoding="utf-8"), re.M)
    return {name: re.findall(r"`(\w+)`", column) for name, column in rows}


def write(rows, version):
    lines = [
        f"// Values of Libxc {version} for the functionals of excgrid/vector/catalogue_more.inc at the",
        "// Libxc citation: S. Lehtola, C. Steigemann, M. J. T. Oliveira, and M. A. L. Marques,",
        "// SoftwareX 7, 1-5 (2018), doi:10.1016/j.softx.2017.11.002; L. Lehtola and M. A. L. Marques,",
        "// J. Chem. Phys. 159, 114116 (2023), doi:10.1063/5.0167763.",
        "// Values obtained through PySCF: Q. Sun et al., J. Chem. Phys. 165, 102502 (2026),",
        "// doi:10.1063/5.0337441; Q. Sun et al., J. Chem. Phys. 153, 024109 (2020), doi:10.1063/5.0006074;",
        "// Q. Sun et al., WIREs Comput. Mol. Sci. 8, e1340 (2018), doi:10.1002/wcms.1340.",
        "// points of tests/libxc_values_test.cpp: the energy density and its derivatives by rhoA,",
        "// rhoB, sigmaAa, sigmaAb, sigmaBb, tauA and tauB. Missing numbers are zero.",
        "// Written by tools/gen_libxc_values.py.",
    ]
    for name, points in rows:
        lines.append(f'{{"{name}",')
        for i, values in enumerate(points):
            text = ", ".join(f"{value:.16g}" for value in values[:4])
            if len(values) > 4:
                text += ",\n   " + ", ".join(f"{value:.16g}" for value in values[4:])
            lines.append((" {{{" if i == 0 else "   {") + text + ("}," if i < 2 else "}}}},"))
    return "\n".join(lines) + "\n"


def numbers(text):
    body = "\n".join(line for line in text.splitlines() if not line.startswith("//"))
    return [float(x) for x in re.findall(r"(?<=[\s{])-?\d[\d.e+-]*", re.sub(r'"\w+"', "", body))]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="compare instead of writing")
    check = parser.parse_args().check
    print_oracle_citations()
    library = load_libxc()
    names = re.findall(r'EXCGRID_VECTOR_ENTRY\(\s*"(\w+)"', CATALOGUE.read_text(encoding="utf-8"))
    page = names_of_page()
    missing = [name for name in names if name not in page]

    if missing or len(page) != len(names):
        extra = sorted(set(page) - set(names))
        sys.exit(f"{PAGE.name} lacks {missing} and has the unknown names {extra}")

    rows = []

    for name in names:
        points = []
        for point in POINTS:
            parts = [evaluate(library, part, point) for part in page[name]]
            length = max(map(len, parts))
            points.append([sum(p[i] for p in parts if i < len(p)) for i in range(length)])
        rows.append((name, points))

    text = write(rows, library.xc_version_string().decode())

    if not check:
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
        return

    stored = OUTPUT.read_text(encoding="utf-8")
    old, new = numbers(stored), numbers(text)

    if len(old) != len(new):
        sys.exit(f"{OUTPUT.name} has {len(old)} numbers, Libxc generated {len(new)}")

    # Values below one, including cancellation residuals, are compared absolutely
    # against the order-one energy scale; a relative comparison there only
    # amplifies last-place rounding differences between Libxc builds.
    worst = 0.0
    worst_pair = (0.0, 0.0)
    for a, b in zip(old, new):
        difference = abs(a - b)
        if difference > worst:
            worst = difference
            worst_pair = (a, b)
        if difference > 1e-12 * max(abs(b), 1.0):
            sys.exit(f"{OUTPUT.name} differs from Libxc at {a:.16g} vs {b:.16g}; "
                     "run tools/gen_libxc_values.py")
    print(f"{len(names)} functionals agree (largest difference {worst:.2e} "
          f"at stored {worst_pair[0]:.16g} vs generated {worst_pair[1]:.16g})")


if __name__ == "__main__":
    main()
