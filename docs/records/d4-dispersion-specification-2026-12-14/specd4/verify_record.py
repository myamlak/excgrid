#!/usr/bin/env python3
"""Compare a fresh specification-test run with the recorded spec_test.json.

Usage:
    python3 -I verify_record.py <fresh.json> spec_test.json
"""

import json
import sys
from pathlib import Path

SETS = ("54 molecules (108 energies)", "85 elements (425 energies)")
VARIANTS = (
    "no cap",
    "one Gaussian per state",
    "bin on refcovcn",
    "no zero clip",
    "secondary by own element",
    "use tabulated secq",
    "charged three-body C6",
    "eeq hardness in zeta",
)


def main() -> None:
    got = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    rec = json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
    for s in SETS:
        g = got["as specified"][s]
        r = rec["as specified"][s]
        assert g["above_1e6"] == 0, (s, g)
        assert g["rows"] == r["rows"] and g["at"] == r["at"], (s, g, r)
        assert g["worst"] <= 1e-11, (s, g["worst"])
        assert abs(g["worst"] - r["worst"]) <= 0.01 * r["worst"], (s, g["worst"], r["worst"])
    for v in VARIANTS:
        worst = 0.0
        for s in SETS:
            g = got[v][s]
            r = rec[v][s]
            assert g["rows"] == r["rows"] and g["at"] == r["at"], (v, s, g, r)
            assert abs(g["worst"] - r["worst"]) <= 0.01 * r["worst"], (v, s, g["worst"], r["worst"])
            worst = max(worst, g["worst"])
        assert worst > 1e-4, (v, worst)
    print("d4 specification test matches the recorded result")


if __name__ == "__main__":
    main()
