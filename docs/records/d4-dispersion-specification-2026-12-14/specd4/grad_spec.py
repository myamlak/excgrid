#!/usr/bin/env python3
"""Gradient part of the specification test: central finite differences of the specd4 energy
(Richardson-extrapolated, steps 1e-3 and 5e-4 bohr) against dftd4 4.3.1 analytic gradients
for the 54 molecules, three-body term off and on.
python3 -I grad_spec.py --specd4 DIR --fixtures dispersion_fixtures.json --oracle dftd4_4.3.1_derivatives.json --out grad_test.json"""
import argparse, json, sys
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser()
for a in ("specd4", "fixtures", "oracle", "out"): ap.add_argument("--" + a)
a = ap.parse_args()
sys.path.insert(0, a.specd4)
import specd4 as S
D = S.Data(Path(a.specd4) / "data")
geo = {m["name"]: m for m in json.loads(Path(a.fixtures).read_text())["molecules"]}
rows = []; worst = (0.0, None); el = {}
for s in json.loads(Path(a.oracle).read_text())["systems"]:
    m = geo[s["fixture"]]; Z = [x["z"] for x in m["atoms"]]; X = np.array([x["position"] for x in m["atoms"]], float)
    for z in Z:
        if z not in el: el[z] = S.Element(D, z)
    for atm in (False, True):
        ref = np.array(s["atm_on_gradient" if atm else "atm_off_gradient"])
        def fd(h):
            g = np.zeros_like(X)
            for i in range(len(Z)):
                for k in range(3):
                    Xp = X.copy(); Xp[i, k] += h; Xm = X.copy(); Xm[i, k] -= h
                    g[i, k] = (S.energy(D, el, Z, Xp, s["charge"], atm=atm) - S.energy(D, el, Z, Xm, s["charge"], atm=atm)) / (2 * h)
            return g
        g = (4 * fd(5e-4) - fd(1e-3)) / 3
        err = float(np.abs(g - ref).max())
        rows.append(dict(fixture=s["fixture"], atm=atm, max_abs_err=err))
        if err > worst[0]: worst = (err, f'{s["fixture"]}/{"atm" if atm else "two"}')
print("rows", len(rows), "worst", worst)
Path(a.out).write_text(json.dumps(dict(worst=worst[0], at=worst[1], rows=rows), indent=1))
