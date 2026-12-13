#!/usr/bin/env python3
"""Turn a CUDA parity measurement into the committed bounds and the record table.

Reads the JSON the parity harness writes (schema 2) and writes:

  * cuda/tests/parity_bounds.txt - one row per (functional, tier, channel) the
    harness gates against: "first|second tier functional channel rel abs"
    followed by the measurement columns the record quotes;
  * the generated section of the record, between the markers
    <!-- BEGIN GENERATED PARITY BOUNDS --> / <!-- END GENERATED PARITY BOUNDS -->.

The ceiling rule is the one the answer specifies: the measured worst, rounded
up to two significant figures, nothing else.  Every row must also sit inside
the 0.19.0 cross-compiler contract (tier 1 max(1e-12|h|, 1e-14), tier 2
max(1e-10|h|, 1e-12)); a row that does not is a named exception, and the
generator refuses one that is not listed in NAMED_EXCEPTIONS with its reason.

Usage:
    python tools/gen_cuda_parity_bounds.py --json tests/data/cuda/parity-primary.json \
        --record docs/records/cuda-backend-0.25.0.md
    python tools/gen_cuda_parity_bounds.py --check ...   # verify both outputs
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
BOUNDS = ROOT / "cuda" / "tests" / "parity_bounds.txt"
BEGIN = "<!-- BEGIN GENERATED PARITY BOUNDS -->"
END = "<!-- END GENERATED PARITY BOUNDS -->"

CONTRACT = {
    1: {"rel": 1e-12, "abs": 1e-14},
    2: {"rel": 1e-10, "abs": 1e-12},
}

# The one measured mechanism behind every row outside the 0.19.0 bar.  The
# record's generated section states the row set and the condition-probe
# numbers; this paragraph is the shared reading.
CANCELLATION_REASON = (
    "Ill-conditioned worst point: a one-ULP perturbation of the host inputs moves the "
    "host value by thousands to 10^15 of its own ULPs there (the condition-probe "
    "evidence file names every row's point). The host value carries no correct digits "
    "at the scale of the comparison, so any arithmetic-level difference between two "
    "implementations is amplified to this size. The 0.19.0 bar is a 33-point "
    "cross-compiler fixture statement and does not visit these low-density, strongly "
    "polarised regions.")

# Rows that cannot sit inside the 0.19.0 bar, with the reason the record gives.
# A measured row outside the bar is refused unless its key is here; an entry
# that stops being an exception is refused too, so the list cannot rot.
NAMED_EXCEPTIONS = dict.fromkeys([
    ("b3lyp", 1, "vrhoA"), ("b3lyp", 1, "vrhoB"), ("b3lyp", 2, "rho.rho"),
    ("b3lyp", 2, "rho.sigma"), ("b3pw91", 2, "rho.sigma"), ("b3pw91", 2, "sigma.sigma"),
    ("bhandhlyp", 1, "vrhoA"), ("bhandhlyp", 1, "vrhoB"), ("bhandhlyp", 2, "rho.rho"),
    ("lyp", 1, "vrhoA"), ("lyp", 1, "vrhoB"), ("lyp", 2, "rho.rho"),
    ("mpw1pw91", 2, "rho.rho"), ("mpw1pw91", 2, "rho.sigma"), ("mpw1pw91", 2, "sigma.sigma"),
    ("mpw91", 2, "rho.rho"), ("mpw91", 2, "rho.sigma"), ("mpw91", 2, "sigma.sigma"),
    ("mpw91_x", 2, "rho.rho"), ("mpw91_x", 2, "rho.sigma"), ("mpw91_x", 2, "sigma.sigma"),
    ("pbe", 2, "rho.rho"), ("pbe", 2, "rho.sigma"), ("pbe", 2, "sigma.sigma"),
    ("pbe0", 2, "rho.rho"), ("pbe0", 2, "rho.sigma"), ("pbe0", 2, "sigma.sigma"),
    ("pbe_c", 2, "rho.rho"), ("pbe_c", 2, "rho.sigma"), ("pbe_c", 2, "sigma.sigma"),
    ("pbesol", 2, "rho.rho"), ("pbesol", 2, "rho.sigma"), ("pbesol", 2, "sigma.sigma"),
    ("pw91", 2, "rho.rho"), ("pw91", 2, "rho.sigma"), ("pw91", 2, "sigma.sigma"),
    ("pw91_c", 2, "rho.rho"), ("pw91_c", 2, "rho.sigma"), ("pw91_c", 2, "sigma.sigma"),
    ("revpbe", 2, "rho.rho"), ("revpbe", 2, "rho.sigma"), ("revpbe", 2, "sigma.sigma"),
    ("rpbe", 2, "rho.rho"), ("rpbe", 2, "rho.sigma"), ("rpbe", 2, "sigma.sigma"),
    ("tpss", 2, "rho.rho"), ("tpss", 2, "rho.sigma"), ("tpss", 2, "sigma.sigma"),
    ("tpss", 2, "tau"), ("tpss_c", 1, "vrhoB"), ("tpss_c", 2, "rho.rho"),
    ("tpss_c", 2, "rho.sigma"), ("tpss_c", 2, "sigma.sigma"), ("tpss_c", 2, "tau"),
    ("vwn3", 2, "rho.rho"), ("vwn5", 2, "rho.rho"),
], CANCELLATION_REASON)



def ceil_two_significant(value: float) -> float:
    """The smallest number with two significant figures that is >= value."""
    if value <= 0.0:
        return 0.0
    exponent = math.floor(math.log10(value))
    scale = 10.0 ** (exponent - 1)
    return math.ceil(value / scale) * scale


def format_number(value: float) -> str:
    if value == 0.0:
        return "0"
    return f"{value:.3g}"


def load_measurement(path: pathlib.Path) -> dict:
    with path.open(encoding="utf-8") as stream:
        measurement = json.load(stream)

    if measurement.get("schema") != 2:
        raise SystemExit(f"{path}: expected schema 2, got {measurement.get('schema')!r}")

    return measurement


def rows_of(measurement: dict):
    """Yield (tier, functional, channel, measured) in the measurement's order."""
    for function in measurement["functions"]:
        name = function["name"]
        for channel, measured in function["tier1"].items():
            yield 1, name, channel, measured
        for channel, measured in function["tier2"].items():
            yield 2, name, channel, measured


def check_exceptions(rows) -> list[tuple]:
    """Refuse an unlisted exception and a stale listed one; return the exceptions."""
    exceptions = []

    for tier, name, channel, measured in rows:
        contract = CONTRACT[tier]
        # The bar is a per-point rule; the harness records the largest fraction
        # of it any point used, which worst rel and worst abs cannot decide
        # near cancellation.
        outside = measured["contract_ratio"] > 1.0
        key = (name, tier, channel)
        listed = NAMED_EXCEPTIONS.get(key)

        if outside and listed is None:
            raise SystemExit(
                f"{name} tier {tier} {channel} uses {measured['contract_ratio']:.3g} of the "
                f"0.19.0 tier-{tier} bar (measured {measured['worst_rel']:.6g} relative / "
                f"{measured['worst_abs']:.6g} absolute); add it to NAMED_EXCEPTIONS with its "
                "reason or fix the cause")
        if not outside and listed is not None:
            raise SystemExit(
                f"{name} tier {tier} {channel} now sits inside the 0.19.0 bar; remove its stale "
                "NAMED_EXCEPTIONS entry")

        if outside:
            exceptions.append((name, tier, channel, measured, listed))

    return exceptions


def render_bounds(rows) -> str:
    lines = [
        "# Generated by tools/gen_cuda_parity_bounds.py from the parity measurement;",
        "# do not edit by hand.  Columns: layer tier functional channel rel_ceiling",
        "# abs_ceiling measured_rel measured_abs measured_ulp measured_point.",
        "# The ceilings are the measured worst rounded up to two significant figures;",
        "# the harness fails any run above them.",
    ]

    for tier, name, channel, measured in rows:
        layer = "first" if tier == 1 else "second"
        lines.append(
            f"{layer} {tier} {name} {channel} "
            f"{format_number(ceil_two_significant(measured['worst_rel']))} "
            f"{format_number(ceil_two_significant(measured['worst_abs']))} "
            f"{measured['worst_rel']:.3g} {measured['worst_abs']:.3g} "
            f"{measured['worst_ulp']} {measured['abs_point']}")

    return "\n".join(lines) + "\n"


def render_record_section(measurement: dict, exceptions) -> str:
    seed = measurement["seed"]
    points = measurement["points_per_functional"]
    lines = [
        BEGIN,
        "",
        f"Measured on the primary sample ({points:,} points per functional, seed `{seed}`, "
        "generator v2). Each row reads: the CUDA build differed from the host build by at most "
        "the measured columns at the named point; the gate fails any run above the ceiling "
        "columns. The ceiling is the measured worst rounded up to two significant figures - "
        "nothing else. ULP is a diagnostic, never a pass criterion.",
        "",
        "| Functional | Tier | Channel | Measured rel (point) | Measured abs (point) | ULP | "
        "Ceiling rel | Ceiling abs | 0.19.0 bar |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]

    exception_keys = {(name, tier, channel) for name, tier, channel, _, _ in exceptions}

    for function in measurement["functions"]:
        name = function["name"]
        for tier, tier_rows in ((1, function["tier1"]), (2, function["tier2"])):
            for channel, measured in tier_rows.items():
                outside = (name, tier, channel) in exception_keys
                bar = (f"**exception ({measured['contract_ratio']:.3g}x)**"
                       if outside else f"{measured['contract_ratio']:.3g}x")
                lines.append(
                    f"| {name} | {tier} | {channel} | "
                    f"{measured['worst_rel']:.3g} ({measured['rel_point']}) | "
                    f"{measured['worst_abs']:.3g} ({measured['abs_point']}) | "
                    f"{measured['worst_ulp']} | "
                    f"{format_number(ceil_two_significant(measured['worst_rel']))} | "
                    f"{format_number(ceil_two_significant(measured['worst_abs']))} | "
                    f"{bar} |")

    lines.append("")

    if exceptions:
        lines.append("### Named exceptions to the 0.19.0 bar")
        lines.append("")

        reasons = []
        for exception in exceptions:
            if exception[4] not in reasons:
                reasons.append(exception[4])

        for reason in reasons:
            lines.append(reason)
            lines.append("")
            lines.append("| Functional | Tier | Channel | Bar ratio | Measured rel | Measured abs | "
                         "Worst point |")
            lines.append("| --- | --- | --- | --- | --- | --- | --- |")

            for name, tier, channel, measured, entry_reason in sorted(
                    (exception for exception in exceptions if exception[4] == reason)):
                lines.append(
                    f"| {name} | {tier} | {channel} | {measured['contract_ratio']:.3g}x | "
                    f"{measured['worst_rel']:.3g} | {measured['worst_abs']:.3g} | "
                    f"{measured['contract_point']} |")

            lines.append("")

    lines.append(END)
    return "\n".join(lines)


def splice_record(path: pathlib.Path, section: str) -> str:
    text = path.read_text(encoding="utf-8")

    if BEGIN not in text or END not in text:
        raise SystemExit(f"{path}: the generated-bounds markers are missing")

    before, rest = text.split(BEGIN, 1)
    _, after = rest.split(END, 1)
    return before + section + after


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", required=True, help="the parity measurement JSON")
    parser.add_argument("--record", required=True, help="the record carrying the markers")
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()

    measurement = load_measurement(pathlib.Path(arguments.json))
    rows = list(rows_of(measurement))
    exceptions = check_exceptions(rows)

    bounds_text = render_bounds(rows)
    record = pathlib.Path(arguments.record)
    record_text = splice_record(record, render_record_section(measurement, exceptions))

    if arguments.check:
        stale = []

        if not BOUNDS.exists() or BOUNDS.read_text(encoding="utf-8") != bounds_text:
            stale.append(str(BOUNDS.relative_to(ROOT)))
        if record.read_text(encoding="utf-8") != record_text:
            stale.append(str(record.relative_to(ROOT)))

        if stale:
            print("stale generated parity bounds: " + ", ".join(stale), file=sys.stderr)
            return 1

        print("the parity bounds and the record section match the measurement")
        return 0

    BOUNDS.write_text(bounds_text, encoding="utf-8", newline="\n")
    record.write_text(record_text, encoding="utf-8", newline="\n")
    print(f"wrote {BOUNDS.relative_to(ROOT)} and the record section of {arguments.record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
