"""Compare one numeric-contract harness output against the reference.

Usage: python3 tools/numeric_contract_compare.py --reference REF --candidate CAND
       [--summary SUMMARY.json]

The contract (Q-657): no bitwise identity across compilers.  Per-quantity
hybrid bars, abs(diff) <= max(relative * abs(reference), absolute):

    XC point values and first derivatives   relative 1e-12, absolute 1e-14
    XC second derivatives                   relative 1e-10, absolute 1e-12

A refusal on one side and a value on the other is a violation; a refusal on
both sides must carry the same name.  ULP distances are reported as
diagnostics, never as a pass criterion.  Exit 0 when every compared quantity
is within the bars, 1 otherwise.
"""

import argparse
import hashlib
import json
import math
import struct
import sys

BARS = {
    1: (1e-12, 1e-14),
    2: (1e-10, 1e-12),
}


def load(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def fixture_hash(document):
    """The digest the harness recorded for the fixture file it read."""
    return document.get("fixture_sha256", "")


def file_hash(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def ulp_distance(first, second):
    """The integer distance between two doubles' IEEE-754 bit patterns.

    Valid as a ULP count for same-sign values; reported as a diagnostic only.
    """
    if first == second:
        return 0

    def bits(value):
        return struct.unpack("<q", struct.pack("<d", value))[0]

    return abs(bits(first) - bits(second))


def numeric(record, key):
    value = record[key]

    if value == "nan":
        return float("nan")
    if value == "inf":
        return float("inf")
    if value == "-inf":
        return float("-inf")
    return float.fromhex(value)


def compare_value(reference, candidate, tier):
    """One scalar's verdict: (ok, absolute, relative, ulps)."""
    expected = numeric(reference, "value")
    observed = numeric(candidate, "value")
    relative_bar, absolute_bar = BARS[tier]

    if not (math.isfinite(expected) and math.isfinite(observed)):
        # The corners legitimately produce inf/-inf/nan on both legs; they must
        # agree exactly, and a mismatch there is a violation with no metric.
        same = (expected == observed) or (math.isnan(expected) and math.isnan(observed))
        return same, (0.0 if same else math.inf), (0.0 if same else math.inf), 0

    difference = abs(observed - expected)
    bar = max(relative_bar * abs(expected), absolute_bar)

    if expected != 0.0:
        relative = difference / abs(expected)
    else:
        relative = 0.0 if difference == 0.0 else math.inf

    return difference <= bar, difference, relative, ulp_distance(expected, observed)


def record_key(record):
    return (record["functional"], record["tier"], record["point"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--summary", default="")
    parser.add_argument("--fixture", default="")
    args = parser.parse_args()

    reference = load(args.reference)
    candidate = load(args.candidate)

    if reference.get("schema") != candidate.get("schema"):
        print("schema mismatch", file=sys.stderr)
        return 1

    reference_hash = fixture_hash(reference)
    candidate_hash = fixture_hash(candidate)

    if reference_hash != candidate_hash:
        print(f"fixture mismatch: reference {reference_hash}, candidate {candidate_hash}",
              file=sys.stderr)
        return 1

    if args.fixture:
        committed = file_hash(args.fixture)

        if committed != reference_hash:
            print(f"fixture file {args.fixture} hashes to {committed}, "
                  f"the reference recorded {reference_hash}", file=sys.stderr)
            return 1

    if reference.get("fixture_version") != candidate.get("fixture_version"):
        print("fixture version mismatch", file=sys.stderr)
        return 1

    print(f"reference: {reference.get('compiler')} {reference.get('target')} "
          f"({reference.get('build_type')}, fp {reference.get('fp_contract')}, "
          f"rev {reference.get('revision')})")
    print(f"candidate: {candidate.get('compiler')} {candidate.get('target')} "
          f"({candidate.get('build_type')}, fp {candidate.get('fp_contract')}, "
          f"rev {candidate.get('revision')})")
    print(f"fixture sha256: {reference_hash}")

    expected_records = {record_key(record): record for record in reference["results"]}
    observed_records = {record_key(record): record for record in candidate["results"]}

    failures = 0
    missing = sorted(set(expected_records) - set(observed_records))

    for key in missing[:5]:
        print(f"missing record: {key}", file=sys.stderr)

    failures += len(missing)
    extra = sorted(set(observed_records) - set(expected_records))

    for key in extra[:5]:
        print(f"unexpected record: {key}", file=sys.stderr)

    failures += len(extra)

    summary = {}
    worst = []

    for key, expected in sorted(expected_records.items()):
        observed = observed_records.get(key)

        if observed is None:
            continue

        functional, tier, point = key
        group = summary.setdefault((functional, tier),
                                   {"count": 0, "max_abs": 0.0, "max_rel": 0.0,
                                    "max_ulp": 0, "violations": 0})

        if expected.get("status") != observed.get("status"):
            group["violations"] += 1
            failures += 1
            print(f"{functional} tier {tier} point {point}: status "
                  f"{expected.get('status')} vs {observed.get('status')}", file=sys.stderr)
            continue

        if expected.get("status") != "kOk":
            continue

        if tier == 1:
            pairs = [("exc", expected.get("exc"), observed.get("exc"))]
            for index, (left, right) in enumerate(zip(expected.get("first", []),
                                                      observed.get("first", []))):
                pairs.append((f"first[{index}]", left, right))
        else:
            if expected.get("components") != observed.get("components"):
                group["violations"] += 1
                failures += 1
                print(f"{functional} tier 2 point {point}: component sets differ",
                      file=sys.stderr)
                continue

            pairs = [(f"upper[{index}]", left, right)
                     for index, (left, right)
                     in enumerate(zip(expected.get("upper", []), observed.get("upper", [])))]

        for label, left, right in pairs:
            ok, absolute, relative, ulps = compare_value(
                {"value": left}, {"value": right}, tier)
            group["count"] += 1
            group["max_abs"] = max(group["max_abs"], absolute)
            group["max_rel"] = max(group["max_rel"], relative)
            group["max_ulp"] = max(group["max_ulp"], ulps)
            worst.append((relative, absolute, ulps, functional, tier, point, label))

            if not ok:
                group["violations"] += 1
                failures += 1

                if group["violations"] <= 3:
                    print(f"{functional} tier {tier} point {point} {label}: "
                          f"reference {left} candidate {right} "
                          f"(abs {absolute:.3e}, rel {relative:.3e}, {ulps} ulp)",
                          file=sys.stderr)

    print(f"{'functional':14s} {'tier':>4s} {'values':>7s} {'max abs':>11s} {'max rel':>11s} "
          f"{'max ulp':>8s} {'violations':>10s}")

    for (functional, tier), group in sorted(summary.items()):
        print(f"{functional:14s} {tier:4d} {group['count']:7d} {group['max_abs']:11.3e} "
              f"{group['max_rel']:11.3e} {group['max_ulp']:8d} {group['violations']:10d}")

    if worst:
        worst.sort(reverse=True)
        relative, absolute, ulps, functional, tier, point, label = worst[0]
        print(f"worst: {functional} tier {tier} point {point} {label}: "
              f"rel {relative:.3e}, abs {absolute:.3e}, {ulps} ulp")

    if args.summary:
        document = {
            "schema": 1,
            "reference": {field: reference.get(field) for field
                          in ("compiler", "target", "build_type", "fp_contract", "revision")},
            "candidate": {field: candidate.get(field) for field
                          in ("compiler", "target", "build_type", "fp_contract", "revision")},
            "fixture_sha256": reference_hash,
            "results": [
                {
                    "functional": functional,
                    "tier": tier,
                    "count": group["count"],
                    "max_abs": group["max_abs"],
                    "max_rel": group["max_rel"],
                    "max_ulp": group["max_ulp"],
                    "violations": group["violations"],
                }
                for (functional, tier), group in sorted(summary.items())
            ],
            "failures": failures,
        }

        with open(args.summary, "w", encoding="utf-8") as handle:
            json.dump(document, handle, indent=1)
            handle.write("\n")

    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
