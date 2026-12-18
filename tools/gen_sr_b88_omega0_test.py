#!/usr/bin/env python3
"""Generate the test-only omega = 0 kernel for the short-range B88 identity check.

With omega forced to 0 the range-separation ratio a vanishes, F(0) = 1 and the
short-range Becke 88 kernel is the Becke 88 exchange (evidence channel E of the
range-separated-hybrid plan).  This tool stages the production .ey source with
hOmega := 0., renames the kernel to SrBecke88ExchangeW0Test, zeroes the
unreachable a >= 1 series branch (the exact t = 1/(2a) series is undefined at
a = 0) and asks for the first-derivative tier only, because the channel E
comparison is the tier-1 contract bar.  It runs the same Yacas -> prune ->
clang-format pipeline as tools/regenerate.py and writes
tests/data/generated/sr_b88_omega0_test.cpp, which tests/sr_b88_test.cpp
compares against Becke88Exchange.  The production kernel is untouched.

Usage:
    python tools/gen_sr_b88_omega0_test.py
    python tools/gen_sr_b88_omega0_test.py --check
"""

import argparse
import difflib
import os
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import regenerate  # noqa: E402

SOURCE = ROOT / "xc_defs" / "sr_becke88_exchange_w033.ey"
OUTPUT = ROOT / "tests" / "data" / "generated" / "sr_b88_omega0_test.cpp"


def staged_source():
    """The production .ey with the omega-0 test-only edits applied."""
    text = SOURCE.read_text(encoding="utf-8")
    edits = [
        ("    hOmega := 0.33;", "    hOmega := 0.;"),
        ('"SrBecke88ExchangeW033"', '"SrBecke88ExchangeW0Test"'),
        (
            "    hFsB := (hFsSym Where za == hAeB);\n",
            "    hFsB := (hFsSym Where za == hAeB);\n"
            "    If (hOmega = 0., [ hFsA := 0.; hFsB := 0.; ]);\n",
        ),
        (
            "{rhoA, sigmaAa, rhoB, sigmaBb, TierGuard}",
            "{rhoA, sigmaAa, rhoB, sigmaBb, False}",
        ),
    ]
    for old, new in edits:
        if text.count(old) != 1:
            raise SystemExit(
                f"gen_sr_b88_omega0_test: expected exactly one {old!r} in {SOURCE.name}")
        text = text.replace(old, new)
    return text


def generate(out_path, clang_format_arg=None):
    yacas = regenerate.find_tool(
        None, os.environ.get("EXCGRID_YACAS"),
        [str(p) for p in regenerate.YACAS_CANDIDATES], "yacas")
    clang_format = regenerate.find_tool(
        clang_format_arg, os.environ.get("EXCGRID_CLANG_FORMAT"),
        [str(p) for p in regenerate.CLANG_FORMAT_CANDIDATES], "clang-format")
    scripts_root = os.pathsep.join(
        [str(regenerate.DEFS_DIR).replace("\\", "/"), regenerate.yacas_scripts_dir(yacas)])
    with tempfile.TemporaryDirectory(prefix="excgrid-sr-b88-omega0-") as tmp:
        staged = pathlib.Path(tmp) / SOURCE.name
        staged.write_text(staged_source(), encoding="utf-8", newline="\n")
        regenerate.generate_one(yacas, scripts_root, staged, pathlib.Path(out_path), clang_format,
                                regenerate.KERNEL_TIMEOUT_SECONDS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="regenerate to a temp file and diff against the committed output")
    parser.add_argument("--clang-format", help="path to clang-format")
    args = parser.parse_args()
    if args.check:
        with tempfile.TemporaryDirectory(prefix="excgrid-sr-b88-omega0-check-") as tmp:
            fresh = pathlib.Path(tmp) / OUTPUT.name
            generate(fresh, args.clang_format)
            committed = OUTPUT.read_text(encoding="utf-8") if OUTPUT.exists() else ""
            fresh_text = fresh.read_text(encoding="utf-8")
            if committed != fresh_text:
                print("\n".join(difflib.unified_diff(
                    committed.splitlines(), fresh_text.splitlines(),
                    fromfile=str(OUTPUT.relative_to(ROOT)), tofile="regenerated", lineterm="")))
                print("omega0 test kernel check FAILED: the committed file differs from a fresh generation")
                return 1
            print("omega0 test kernel check OK: the committed file matches its source")
            return 0
    generate(OUTPUT, args.clang_format)
    print(f"wrote {OUTPUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
