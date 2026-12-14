#!/usr/bin/env python3
"""High-coordination stress case for the analytic D4 Hessian.

A central carbon surrounded by 8 or 14 hydrogens on a sphere of radius
0.95 A (in Bohr), with the three-body term on, compared against central
finite differences of the analytic gradient at the same geometry:

  CH8   mCN = 8.0 at the carbon: the coordination-number cap is at its
        steepest curvature, d/dmCN [1/(1+exp(mCN-8))] = -1/4.
  CH14  mCN = 14.0; the cap saturates near 8.0003 and the carbon Gaussian
        weight sum (Eq. (4) of the paper with the 4.3.1 reference data)
        is 9.3e-225, below the program's sqrt(tiny) = 1.5e-154 guard, so
        the largest-CN fallback branch is exercised.

The analytic Hessian comes from the excgrid D4 driver (measurement/d4_probe.cpp
built against excgrid); the gradient finite differences are central
differences at steps 1e-3 and 5e-4 bohr with Richardson
(4 H(h/2) - H(h)) / 3.  The mCN and CN values are recomputed here from the
published formulas (2019 paper Eq. (6) for CN, SI Eq. (A2.7) for mCN; k0 =
7.5, k1 = 4.10451, k2 = 19.08857, k3 = 2 * 11.28174^2) with the covalent
radii of the 2019 paper (4/3 x Pyykko-Atsumi 2009: H 0.8062831465 bohr,
C 1.8897261246 bohr) and Pauling electronegativities H 2.20, C 2.55.

    python -I measurement/high_cn_stress.py --probe <d4_probe> --out measurement/high_cn_stress.json
"""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np

K0 = 7.5
K4, K5, K6 = 4.10451, 19.08857, 2 * 11.28174 ** 2
BETA2 = 6.0
BOHR_PER_ANG = 0.529177210903
RCOV = {1: 0.8062831465069953, 6: 1.8897261246257702}
EN = {1: 2.20, 6: 2.55}
# carbon reference states of the dftd4 4.3.1 data: weighting CN (refcovcn) and
# Gaussian counts Ns (from the binning rule, as specd4 Element computes them)
C_CNW = [0.0, 0.91894761153698, 1.90786062124811, 2.83122393221341,
         3.74870030209262, 2.91832701804388, 0.85560990866661]
C_NGW = [3, 3, 1, 3, 1, 3, 3]
GUARD = math.sqrt(2.2250738585072014e-308)   # sqrt(float64 tiny) ~ 1.49e-154


def fibonacci_sphere(n):
    points = []
    for k in range(n):
        z = 1.0 - 2.0 * (k + 0.5) / n
        r = math.sqrt(max(0.0, 1.0 - z * z))
        theta = math.pi * (1.0 + 5.0 ** 0.5) * k
        points.append([r * math.cos(theta), r * math.sin(theta), z])
    return np.array(points)


def cluster(nh, radius_angstrom):
    x = np.vstack([[0.0, 0.0, 0.0],
                   fibonacci_sphere(nh) * (radius_angstrom / BOHR_PER_ANG)])
    return [6] + [1] * nh, x


def coordination(Z, X):
    n = len(Z)
    cn = np.zeros(n)
    mcn = np.zeros(n)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            r = np.linalg.norm(X[i] - X[j])
            rc = RCOV[Z[i]] + RCOV[Z[j]]
            f = 0.5 * (1.0 + math.erf(-K0 * (r - rc) / rc))
            den = K4 * math.exp(-(abs(EN[Z[i]] - EN[Z[j]]) + K5) ** 2 / K6)
            cn[i] += den * f
            mcn[i] += f
    return cn, mcn


def carbon_weight_sum(cn):
    total = 0.0
    for cw, ng in zip(C_CNW, C_NGW):
        d2 = (cn - cw) ** 2
        total += sum(math.exp(-BETA2 * j * d2) for j in range(1, ng + 1))
    return total


def probe(probe_path, Z, X, order):
    text = "".join(f"{z} {x:.17g} {y:.17g} {w:.17g}\n"
                   for z, (x, y, w) in zip(Z, X))
    out = subprocess.run([str(probe_path), "pbe", "0", str(order), "1"],
                         input=text, text=True, capture_output=True, check=True)
    return json.loads(out.stdout)


def fd_hessian(probe_path, Z, X, step):
    n = len(Z)
    H = np.zeros((3 * n, 3 * n))
    for j in range(3 * n):
        atom, comp = divmod(j, 3)
        Xp = X.copy()
        Xp[atom, comp] += step
        Xm = X.copy()
        Xm[atom, comp] -= step
        gp = np.array(probe(probe_path, Z, Xp, 1)["gradient"]).reshape(-1)
        gm = np.array(probe(probe_path, Z, Xm, 1)["gradient"]).reshape(-1)
        H[:, j] = (gp - gm) / (2.0 * step)
    return H


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--probe", required=True, help="path to the d4_probe executable")
    ap.add_argument("--out", default=str(Path(__file__).with_name("high_cn_stress.json")))
    args = ap.parse_args()
    record = {"method": "pbe", "three_body": True, "charge": 0.0,
              "radius_angstrom": 0.95, "probe_guard": GUARD, "cases": {}}
    for nh in (8, 14):
        Z, X = cluster(nh, 0.95)
        n = len(Z)
        cn_f, mcn_f = coordination(Z, X)
        h2 = probe(args.probe, Z, X, 2)
        H = np.array(h2["hessian"]).reshape(3 * n, 3 * n)
        H1 = fd_hessian(args.probe, Z, X, 1e-3)
        H2 = fd_hessian(args.probe, Z, X, 5e-4)
        rich = (4.0 * H2 - H1) / 3.0
        wsum = carbon_weight_sum(float(h2["cn"][0]))
        record["cases"][f"CH{nh}"] = {
            "n_atoms": n,
            "energy": float(h2["energy"]),
            "central_mcn_formula": float(mcn_f[0]),
            "central_cn_formula": float(cn_f[0]),
            "central_cn_probe": float(h2["cn"][0]),
            "central_charge": float(h2["charges"][0]),
            "carbon_weight_sum": wsum,
            "guard_below_threshold": bool(wsum < GUARD),
            "max_abs_hessian": float(np.max(np.abs(H))),
            "max_abs_diff_step_1e-3": float(np.max(np.abs(H - H1))),
            "max_abs_diff_step_5e-4": float(np.max(np.abs(H - H2))),
            "max_abs_diff_richardson": float(np.max(np.abs(H - rich))),
        }
        print(f"CH{nh}: central mCN {mcn_f[0]:.2f}, CN {h2['cn'][0]:.2f}, "
              f"weight sum {wsum:.2e} (guard {GUARD:.2e}), "
              f"|H-FD(1e-3)| {record['cases'][f'CH{nh}']['max_abs_diff_step_1e-3']:.2e}, "
              f"|H-FD(5e-4)| {record['cases'][f'CH{nh}']['max_abs_diff_step_5e-4']:.2e}, "
              f"|H-Richardson| {record['cases'][f'CH{nh}']['max_abs_diff_richardson']:.2e}")
    Path(args.out).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
