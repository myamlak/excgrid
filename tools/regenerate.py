#!/usr/bin/env python3
"""Writes the headers in generated/ from the formulas in xc_defs/.

The headers contain the energy densities of the remainder bounds as templates over the
number type, so that they can be evaluated with intervals. Everything else in the
library is written by hand.

Usage:
    python tools/regenerate.py            # rewrite the headers
    python tools/regenerate.py --check    # compare with them; exit 1 on a difference

Yacas 1.8.0 is taken from --yacas, tools/yacas/bin or PATH, and clang-format 22.1.3 from
--clang-format or PATH.
"""

import argparse
import difflib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFINITIONS = ROOT / "xc_defs"
GENERATED = ROOT / "generated"

HEADERS = {
    "lda_energy.hpp": "lda_interval.ey",
    "pbe_energy.hpp": "pbe_interval.ey",
    "spin_lda_energy.hpp": "spin_lda_interval.ey",
    "spin_pbe_correlation.hpp": "spin_pbe_correlation.ey",
}

# Yacas reports errors in its output and still exits with 0.
ERRORS = ("Error in file", "Error reading file", "File not found", "bad argument number",
          "Invalid argument", "Wrong number of arguments", "Unknown exception")

# What a complete header contains.
SHAPE = (r"^namespace excgrid", r"^template <class Num>", r"^\[\[nodiscard\]\] inline Num \w+\(")

#: Generated interval-tier calls must pass their argument through Num(...) so a
#: scalar literal cannot select the scalar double overload and bypass the
#: interval or certified backend.
INTERVAL_CALL = re.compile(r"numeric::(?:sqrt|log|log1p|exp|expm1|atan|powr)\(\s*")


def inspect_interval_wrappers(text, header_name):
    """Reasons a TierInterval header bypasses the templated number type."""
    problems = []
    for match in INTERVAL_CALL.finditer(text):
        if not text.startswith("Num(", match.end()):
            snippet = text[match.start():match.start() + 80].splitlines()[0]
            problems.append(f"unwrapped interval call: {snippet!r}")
    if header_name in ("lda_energy.hpp", "spin_lda_energy.hpp"):
        for expected in ("numeric::sqrt(Num(0.378469910464e2))",
                         "numeric::sqrt(Num(0.00002016e2))"):
            if expected not in text:
                problems.append(f"missing expected generated wrapper {expected}")
    return problems


def find_program(given, vendored, name):
    if given:
        return given

    for path in vendored:
        if path.exists():
            return str(path)

    found = shutil.which(name)

    if not found:
        raise SystemExit(f"{name} not found; name it with --{name}")

    return found


def generate(source, header_name, yacas, clang_format):
    """The formatted text of one header."""
    library = subprocess.run([yacas, "-d"], check=True, capture_output=True, text=True).stdout.strip()
    # Yacas does not accept backslashes in a path.
    folders = os.pathsep.join([DEFINITIONS.as_posix(), library])
    run = subprocess.run([yacas, "--rootdir", folders, "-pc", "--patchload", source.as_posix()],
                         capture_output=True, text=True, encoding="utf-8", timeout=3600)
    found = [line for line in (run.stdout + run.stderr).splitlines()
             if any(error in line for error in ERRORS)]
    is_complete = all(re.search(shape, run.stdout, re.MULTILINE) for shape in SHAPE)

    if run.returncode != 0 or found or not is_complete:
        reason = "\n".join(found[:3]) or run.stderr[-400:] or run.stdout[-400:]
        raise SystemExit(f"{source.name}: Yacas failed:\n{reason}")

    problems = inspect_interval_wrappers(run.stdout, header_name)
    if problems:
        raise SystemExit(f"{source.name}: generated interval header has unwrapped calls:\n"
                         + "\n".join(problems[:5]))

    return subprocess.run([clang_format, f"--style=file:{ROOT / '.clang-format'}",
                           "--assume-filename=header.hpp"],
                          input=run.stdout.replace("\r\n", "\n"), check=True, capture_output=True,
                          text=True, encoding="utf-8").stdout


def main():
    parser = argparse.ArgumentParser(description="Generate the headers of the remainder bounds.")
    parser.add_argument("--check", action="store_true", help="compare instead of writing")
    parser.add_argument("--yacas", help="the Yacas program")
    parser.add_argument("--clang-format", help="the clang-format program")
    arguments = parser.parse_args()
    folder = ROOT / "tools" / "yacas" / "bin"
    yacas = find_program(arguments.yacas, [folder / "yacas.exe", folder / "yacas"], "yacas")
    clang_format = find_program(arguments.clang_format, [], "clang-format")
    is_same = True

    for name, source in HEADERS.items():
        text = generate(DEFINITIONS / source, name, yacas, clang_format)
        path = GENERATED / name

        if not arguments.check:
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote {name}")
            continue

        committed = path.read_text(encoding="utf-8")
        is_same = is_same and committed == text
        sys.stdout.writelines(difflib.unified_diff(committed.splitlines(True), text.splitlines(True),
                                                   name, "from xc_defs"))

    if arguments.check:
        print("The headers match xc_defs." if is_same else "The headers do not match xc_defs.")

    return 0 if is_same else 1


if __name__ == "__main__":
    sys.exit(main())
