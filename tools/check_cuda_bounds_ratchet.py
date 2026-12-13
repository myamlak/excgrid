#!/usr/bin/env python3
"""The bounds ratchet: no ceiling rises without a paper trail.

Compares cuda/tests/parity_bounds.txt against a base revision and refuses a
pull request that raises a ceiling (or removes a row) without naming the row in
the record diff as `functional/tier/channel`, for example
`becke88/1/vrhoB`.  Lowering a ceiling is free; adding a row is free.

Run on pull requests, with the base branch fetched:

    git fetch origin main:refs/remotes/origin/main
    python tools/check_cuda_bounds_ratchet.py --base origin/main
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
BOUNDS = "cuda/tests/parity_bounds.txt"
RECORD = "docs/records/cuda-backend-0.25.0.md"


def git_diff(base: str, path: str) -> str:
    completed = subprocess.run(["git", "diff", "--unified=0", base, "--", path],
                               capture_output=True, text=True, cwd=ROOT)
    if completed.returncode != 0:
        raise SystemExit(f"git diff {base} -- {path} failed: {completed.stderr.strip()}")
    return completed.stdout


def parse_rows(diff: str, prefix: str) -> dict[tuple, tuple[float, float]]:
    """The rows a diff adds or removes: (tier, functional, channel) -> (rel, abs)."""
    rows = {}

    for line in diff.splitlines():
        if not line.startswith(prefix):
            continue

        parts = line[1:].split()

        if len(parts) < 6 or parts[0] not in ("first", "second"):
            continue

        try:
            tier = int(parts[1])
            relative = float(parts[4])
            absolute = float(parts[5])
        except ValueError:
            continue

        rows[(tier, parts[2], parts[3])] = (relative, absolute)

    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", required=True, help="the base revision (merge base)")
    arguments = parser.parse_args()

    bounds_diff = git_diff(arguments.base, BOUNDS)

    if not bounds_diff.strip():
        print("the bounds file is unchanged")
        return 0

    removed = parse_rows(bounds_diff, "-")
    added = parse_rows(bounds_diff, "+")
    record_diff = git_diff(arguments.base, RECORD)

    complaints = []

    for key, old in removed.items():
        tier, functional, channel = key
        if key not in added:
            complaints.append(f"{functional}/{tier}/{channel}: bound row removed")
            continue

        new = added[key]
        if new[0] > old[0] or new[1] > old[1]:
            named = f"{functional}/{tier}/{channel}" in record_diff
            if not named:
                complaints.append(
                    f"{functional}/{tier}/{channel}: ceiling raised from "
                    f"{old[0]:.3g}/{old[1]:.3g} to {new[0]:.3g}/{new[1]:.3g} without a "
                    "record entry naming the row")

    if complaints:
        print("the bounds ratchet refused this change:", file=sys.stderr)
        for complaint in complaints:
            print("  " + complaint, file=sys.stderr)
        print(f"Name each raised row in the {RECORD} diff as functional/tier/channel "
              "with the old value, the new value and the cause.", file=sys.stderr)
        return 1

    print("bounds changes are either additions or lowerings, or every raised row is named "
          "in the record")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
