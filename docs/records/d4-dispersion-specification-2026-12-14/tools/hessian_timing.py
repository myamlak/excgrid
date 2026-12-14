#!/usr/bin/env python3
"""Timing of the excgrid analytic D4 Hessian against central finite differences.

Runs measurement/hessian_timing.cpp (built in Release against the excgrid
dispersion library) on six geometries spanning 3 to 203 atoms: water and
benzene from the excgrid dispersion fixtures, and but14diol, upu23, amylose
and polyalanine records from mstore v0.4.0.  The driver evaluates the analytic
Hessian in-process (one warm-up, then the median of five timed runs) and an FD
Hessian from 6N analytic gradient calls at central steps 1e-3 and 5e-4 Bohr,
timed the same way over a per-system number of passes (five for the small
systems; one where 6N gradient calls with the three-body term make repeats
unaffordable, recorded per system).

The machine, compiler and build are recorded in the output; timings are
indicative and machine-dependent.

Usage:
    python -I tools/hessian_timing.py --driver <build>/hessian_timing.exe \
        --fixtures <excgrid>/tests/data/dispersion_fixtures.json \
        --mstore <mstore>/src/mstore --cpu "Intel(R) Core(TM) i7-9850H CPU @ 2.60GHz" \
        --compiler "MSVC 19.51.36260.0 (toolset v145), Release (/O2), /openmp" \
        --driver-source hessian_timing.cpp --excgrid-version v0.26.0 \
        --out measurements/hessian_timing.json

Writes measurements/hessian_timing.json.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parse_mstore  # noqa: E402

Z_OF = {symbol: z for z, symbol in enumerate(parse_mstore._ELEMENTS, start=1)}

SYSTEMS = [
    ("water", ("fixture", "h2o")),
    ("benzene", ("fixture", "benzene")),
    ("but14diol b1", ("mstore", "but14diol", "b1")),
    ("upu23 upu0a", ("mstore", "upu23", "upu0a")),
    ("Amylose8", ("mstore", "amylose", "Amylose8")),
    ("polyala_20", ("mstore", "polyalanine", "polyala_20")),
]


def system_atoms(spec, fixtures, mstore_root):
    """Return (atoms, charge): the record's own charge from mstore, zero for
    the excgrid fixture geometries (benzene and water are neutral C6H6/H2O;
    neither is an mstore record)."""
    kind = spec[0]
    if kind == "fixture":
        name = spec[1]
        m = {x["name"]: x for x in fixtures["molecules"]}[name]
        return [(a["z"], a["position"]) for a in m["atoms"]], 0.0
    _, collection, record = spec
    path = Path(mstore_root) / f"{collection}.f90"
    records = parse_mstore.parse_collection(path.read_text(encoding="utf-8"))
    rec = records[record]
    atoms = [(Z_OF[s], p) for s, p in zip(rec["symbols"], rec["positions"])]
    return atoms, rec["charge"]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", required=True)
    parser.add_argument("--fixtures", required=True)
    parser.add_argument("--mstore", required=True)
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--compiler", default="unknown")
    parser.add_argument("--cpu", default=None,
                        help="CPU model (defaults to platform.processor())")
    parser.add_argument("--driver-source", default=None,
                        help="the hessian_timing.cpp the driver was built from; "
                             "its SHA-256 is recorded so the record binds to it")
    parser.add_argument("--excgrid-version", default="unknown",
                        help="the excgrid release tag the driver links against")
    parser.add_argument("--out", default="measurements/hessian_timing.json")
    args = parser.parse_args(argv)

    fixtures = json.load(open(args.fixtures, encoding="utf-8"))
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"

    systems = []
    for name, spec in SYSTEMS:
        atoms, charge = system_atoms(spec, fixtures, args.mstore)
        text = "".join(f"{z} {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}\n"
                       for z, p in atoms)
        fd_reps = args.reps if len(atoms) <= 30 else 1
        run = subprocess.run([args.driver, "pbe", f"{charge:.1f}",
                              str(args.reps), "1", str(fd_reps)],
                             input=text, text=True, capture_output=True,
                             check=True, env=env)
        data = json.loads(run.stdout)
        fd = {key.split("_", 2)[2]: {"t_s": value["t_s"],
                                     "ratio_to_analytic": value["ratio_to_analytic"],
                                     "max_abs_noise": value["max_abs_noise"]}
              for key, value in data.items() if key.startswith("fd_step_")}
        systems.append({
            "name": name,
            "source": (f"excgrid dispersion fixtures ({spec[1]})"
                       if spec[0] == "fixture"
                       else f"mstore v0.4.0 {spec[1]} ({spec[2]})"),
            "n_atoms": data["n_atoms"],
            "charge": charge,
            "reps": data["reps"],
            "fd_reps": data["fd_reps"],
            "energy": data["energy"],
            "t_analytic_median_s": data["t_analytic_median_s"],
            "t_analytic_runs_s": data["t_analytic_runs_s"],
            "fd": fd,
        })
        print(f"{name:14s} n={data['n_atoms']:4d} "
              f"analytic {data['t_analytic_median_s']*1e3:9.3f} ms  "
              f"FD {fd['0.001']['t_s']*1e3:9.2f} ms "
              f"(ratio {fd['0.001']['ratio_to_analytic']:8.1f})")

    def sha256(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    record = {
        "method": "pbe-d4, ATM on",
        "threads": 1,
        "machine": {
            "cpu": args.cpu or platform.processor(),
            "os": platform.platform(),
            "compiler": args.compiler,
        },
        "build": {
            "excgrid_version": args.excgrid_version,
            "driver_binary_sha256": sha256(args.driver),
            "driver_source_sha256": (sha256(args.driver_source)
                                     if args.driver_source else "unknown"),
        },
        "note": ("Timings are wall-clock medians after one warm-up; the analytic "
                 "leg is five runs and the FD leg five passes for systems up to 30 "
                 "atoms and one pass above that.  Each record runs at its own "
                 "total charge from mstore (upu23/upu0a is -1; the fixture "
                 "geometries are neutral).  They are indicative and "
                 "machine-dependent."),
        "systems": systems,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
