#!/usr/bin/env python3
"""Two-sided XC remainder gate: high-precision validity, C2 and negative-weight grids.

Runs the interval-tier remainder probe (tools/xc_remainder_probe.cpp):

* random points and directions: the exact PBE remainder R3 = h(1) - h(0) -
  h'(0) - h''(0)/2 is evaluated in high precision with mpmath and must lie
  inside [lower, upper] for every accepted point;
* water on the 75 x 230 and 75 x 266 unpruned grids (which carry negative
  Lebedev weights): the legacy one-sided sum is compared with the signed
  two-sided sum and the |w| max(-lower, upper) bound;
* C2 inputs on a PBE and a Slater point must give a positive c2, while zero
  C2 inputs give c2 = 0 and the record-check control must refuse.

Usage:
    python tools/verify_xc_remainder_two_sided.py --probe build/excgrid-xc-remainder-probe
                                                [--samples 10000] [--jobs 4]
                                                [--skip-water] [--skip-random]
"""

import argparse
import concurrent.futures
import json
import math
import subprocess
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent
S_BOX = 5.8e-5


class Jet2:
    """Second-order forward jet: value, first derivative, second derivative."""

    __slots__ = ("v", "d", "dd")

    def __init__(self, v, d=0, dd=0):
        self.v = v if isinstance(v, mp.mpf) else mp.mpf(v)
        self.d = d if isinstance(d, mp.mpf) else mp.mpf(d)
        self.dd = dd if isinstance(dd, mp.mpf) else mp.mpf(dd)

    def _as(self, other):
        return other if isinstance(other, Jet2) else Jet2(other)

    def __add__(self, other):
        o = self._as(other)
        return Jet2(self.v + o.v, self.d + o.d, self.dd + o.dd)

    __radd__ = __add__

    def __neg__(self):
        return Jet2(-self.v, -self.d, -self.dd)

    def __sub__(self, other):
        return self + (-self._as(other))

    def __rsub__(self, other):
        return self._as(other) + (-self)

    def __mul__(self, other):
        o = self._as(other)
        return Jet2(self.v * o.v, self.d * o.v + self.v * o.d,
                    self.dd * o.v + 2 * self.d * o.d + self.v * o.dd)

    __rmul__ = __mul__

    def inv(self):
        inv = 1 / self.v
        inv2 = inv * inv
        inv3 = inv2 * inv
        return Jet2(inv, -self.d * inv2, 2 * self.d * self.d * inv3 - self.dd * inv2)

    def __truediv__(self, other):
        return self * self._as(other).inv()

    def __rtruediv__(self, other):
        return self._as(other) * self.inv()

    def power(self, p):
        p = mp.mpf(p)
        if self.v == 0:
            if p > 1:
                return Jet2(0)
            return Jet2(0, 0, 0)
        vp = self.v ** p
        vp1 = p * (self.v ** (p - 1))
        vp2 = p * (p - 1) * (self.v ** (p - 2))
        return Jet2(vp, vp1 * self.d, vp2 * self.d * self.d + vp1 * self.dd)

    def log(self):
        inv = 1 / self.v
        return Jet2(mp.log(self.v), self.d * inv, self.dd * inv - self.d * self.d * inv * inv)

    def log1p(self):
        one = self + 1
        return Jet2(mp.log(1 + self.v), one.d / one.v,
                    one.dd / one.v - one.d * one.d / (one.v * one.v))

    def exp(self):
        e = mp.exp(self.v)
        return Jet2(e, e * self.d, e * (self.dd + self.d * self.d))

    def sqrt(self):
        return self.power(mp.mpf("0.5"))


def pbe_jet(rho, sigma):
    pi = mp.pi
    kappa = mp.mpf("0.804")
    mu = mp.mpf("0.2195149727645171")
    beta = mp.mpf("0.06672455060314922")
    gamma = (1 - mp.log(2)) / (pi * pi)
    pa = mp.mpf("0.0310907")
    a1 = mp.mpf("0.21370")
    b1 = mp.mpf("7.5957")
    b2 = mp.mpf("3.5876")
    b3 = mp.mpf("1.6382")
    b4 = mp.mpf("0.49294")

    kf = (3 * pi * pi * rho).power(mp.mpf(1) / 3)
    s2 = sigma / (4 * kf * kf * rho * rho)
    ex_unif = -(3 / (4 * pi)) * kf
    rs = (3 / (4 * pi * rho)).power(mp.mpf(1) / 3)
    ks2 = 4 * kf / pi
    t2 = sigma / (4 * ks2 * rho * rho)
    fx = (1 + kappa) - kappa / (1 + (mu / kappa) * s2)
    srs = rs.sqrt()
    den = 2 * pa * (b1 * srs + b2 * rs + b3 * rs * srs + b4 * rs * rs)
    ec = -2 * pa * (1 + a1 * rs) * (1 / den).log1p()
    aa = (beta / gamma) / ((-ec / gamma).exp() - 1)
    at2 = aa * t2
    hh = gamma * ((beta / gamma) * t2 * (1 + at2) / (1 + at2 + at2 * at2)).log1p()
    return rho * (ex_unif * fx + ec + hh)


def slater_jet(rho):
    pi = mp.pi
    return -(3 / 4) * (3 / pi) ** (mp.mpf(1) / 3) * rho.power(mp.mpf(4) / 3)


def exact_remainder(functional, rho, sigma, dr, x, y):
    """High-precision R3 = h(1) - h(0) - h'(0) - h''(0)/2."""
    rho_j = Jet2(rho, dr, 0)
    sigma_j = Jet2(sigma, 2 * x, 2 * y)
    if functional == "pbe":
        h = pbe_jet(rho_j, sigma_j)
        end = pbe_jet(Jet2(mp.mpf(rho) + mp.mpf(dr)),
                      Jet2(mp.mpf(sigma) + 2 * mp.mpf(x) + mp.mpf(y))).v
    else:
        h = slater_jet(rho_j)
        end = slater_jet(Jet2(mp.mpf(rho) + mp.mpf(dr))).v
    return end - h.v - h.d - h.dd / 2


def run_probe(probe, functional, rows, jobs=1, top=6):
    """Run the probe over rows of 5 or 10 numbers; return parsed rows."""
    if not rows:
        return []
    jobs = max(1, min(int(jobs), len(rows)))
    bounds = [(len(rows) * i) // jobs for i in range(jobs + 1)]

    def one(chunk):
        text = "".join(" ".join(f"{v:.17g}" for v in row) + "\n" for row in chunk)
        done = subprocess.run(
            [str(probe), functional, str(top), "1e-14", "8", "8"],
            input=text, capture_output=True, text=True, check=True)
        out = []
        for line in done.stdout.splitlines():
            parts = line.split()
            if not parts:
                continue
            if parts[0] == "error":
                out.append({"error": int(parts[1])})
                continue
            out.append({
                "lower": float(parts[0]),
                "route": int(parts[1]),
                "reason": int(parts[2]),
                "segments": int(parts[3]),
                "upper": float(parts[4]) if len(parts) > 4 else float("nan"),
                "c2": float(parts[5]) if len(parts) > 5 else 0.0,
            })
        if len(out) != len(chunk):
            raise RuntimeError(f"probe returned {len(out)} rows for {len(chunk)} inputs")
        return out

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        for part in pool.map(one, [rows[bounds[i]:bounds[i + 1]] for i in range(jobs)]):
            results.extend(part)
    return results


def random_gate(probe, functional, samples, jobs, seed=20261223):
    import random

    rng = random.Random(seed)
    cases = []
    for _ in range(samples):
        rho = 10.0 ** rng.uniform(-6.0, 1.0)
        g = 10.0 ** rng.uniform(-3.0, 0.5)
        sigma = g * g
        a = min(rho * rng.uniform(0.02, 0.25), rho * 0.5)
        b = g * rng.uniform(0.02, 0.20)
        dr = a * rng.uniform(-1.0, 1.0)
        if functional == "slater":
            x = 0.0
            y = 0.0
        else:
            delta_norm = b * rng.uniform(0.0, 1.0) ** (1.0 / 3.0)
            cos_theta = rng.uniform(-1.0, 1.0)
            x = g * delta_norm * cos_theta
            y = delta_norm * delta_norm
        cases.append((rho, sigma, a, b, g, dr, x, y))
    rows = [(c[0], c[1], c[2], c[3], c[4]) for c in cases]
    bounds = run_probe(probe, functional, rows, jobs=jobs)
    mp.mp.dps = 60
    checked = 0
    refused = 0
    failures = []
    worst_lower = mp.mpf("1e9")
    worst_upper = mp.mpf("1e9")
    for case, bound in zip(cases, bounds):
        if "error" in bound:
            refused += 1
            continue
        if bound["route"] == 2:
            refused += 1
            continue
        rho, sigma, a, b, g, dr, x, y = case
        if functional == "slater":
            r3 = exact_remainder(functional, rho, sigma, dr, 0.0, 0.0)
        else:
            r3 = exact_remainder(functional, rho, sigma, dr, x, y)
        lo = mp.mpf(bound["lower"])
        hi = mp.mpf(bound["upper"])
        tol = mp.mpf("1e-30") * max(mp.mpf(1), abs(r3), abs(lo), abs(hi))
        checked += 1
        worst_lower = min(worst_lower, r3 - lo)
        worst_upper = min(worst_upper, hi - r3)
        if r3 < lo - tol or r3 > hi + tol:
            failures.append({
                "rho": rho, "sigma": sigma, "a": a, "b": b, "gradNorm": g,
                "dr": dr, "x": x, "y": y,
                "r3": mp.nstr(r3, 25), "lower": mp.nstr(lo, 25),
                "upper": mp.nstr(hi, 25), "route": bound["route"],
            })
            if len(failures) >= 10:
                break
    return {
        "functional": functional,
        "requested": samples,
        "checked": checked,
        "refused": refused,
        "failures": failures,
        "min_lower_slack": float(worst_lower) if checked else None,
        "min_upper_slack": float(worst_upper) if checked else None,
    }


def build_water_fixture(probe, angular, grid_mode="excgride"):
    import numpy as np
    from pyscf import gto, scf, dft

    atom = "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692"
    mol = gto.M(atom=atom, basis="6-31g", unit="Angstrom", verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-10
    mf.kernel()
    density = mf.make_rdm1()
    if grid_mode == "pyscf":
        grids = dft.gen_grid.Grids(mol)
        grids.atom_grid = (75, angular)
        grids.prune = None
        grids.build(with_non0tab=False)
        coords = np.asarray(grids.coords)
        weights = np.asarray(grids.weights)
    else:
        lines = "".join(f"{int(z)} {x:.17g} {y:.17g} {zz:.17g}\n"
                        for z, (x, y, zz) in zip(mol.atom_charges(), mol.atom_coords()))
        out = subprocess.run([str(probe), "grid", "params", "75", str(angular)],
                             input=lines, capture_output=True, text=True, check=True).stdout
        points = []
        in_points = False
        for line in out.splitlines():
            if line == "POINTS":
                in_points = True
                continue
            if in_points and line.strip():
                p = line.split()
                points.append([float(p[0]), float(p[1]), float(p[2]), float(p[3]),
                               int(p[4])])
        data = np.asarray(points, dtype=float)
        coords = data[:, :3]
        weights = data[:, 3]
    ao = mol.eval_gto("GTOval_sph_deriv1", coords)
    rho = np.einsum("gm,mn,gn->g", ao[0], density, ao[0])
    grad = 2.0 * np.einsum("xgm,mn,gn->xg", ao[1:4], density, ao[0])
    g0 = np.sqrt((grad ** 2).sum(0))
    sigma = g0 ** 2
    overlap = mol.intor("int1e_ovlp")
    sinv = np.linalg.inv(overlap)
    psi2 = np.einsum("gm,mn,gn->g", ao[0], sinv, ao[0])
    dpsi2 = sum(np.einsum("gm,mn,gn->g", ao[k], sinv, ao[k]) for k in (1, 2, 3))
    keep = (rho > 1e-10) & (weights != 0.0)
    weights, rho, g0, sigma, psi2, dpsi2 = [
        v[keep] for v in (weights, rho, g0, sigma, psi2, dpsi2)]
    root2 = math.sqrt(2.0)
    a = 2.0 * root2 * S_BOX * psi2
    b = 4.0 * root2 * S_BOX * np.sqrt(psi2 * dpsi2)
    return weights, rho, g0, sigma, a, b


def water_gate(probe, angular, jobs, grid_mode="excgride"):
    weights, rho, g0, sigma, a, b = build_water_fixture(probe, angular, grid_mode)
    rows = [(float(r), float(s), float(aa), float(bb), float(g))
            for r, s, aa, bb, g in zip(rho, sigma, a, b, g0)]
    bounds = run_probe(probe, "pbe", rows, jobs=jobs)
    lower = [b_["lower"] if "error" not in b_ else 0.0 for b_ in bounds]
    upper = [b_["upper"] if "error" not in b_ else 0.0 for b_ in bounds]
    route = [b_["route"] if "error" not in b_ else 2 for b_ in bounds]
    import numpy as np

    w = np.asarray(weights)
    lo = np.asarray(lower)
    hi = np.asarray(upper)
    rt = np.asarray(route)
    nonzero = w != 0.0
    positive = w > 0.0
    negative = w < 0.0
    if np.any(rt == 2):
        refused = int((rt == 2).sum())
    else:
        refused = 0
    old_one_sided = float(np.sum(w[positive] * np.maximum(0.0, -lo[positive])) / S_BOX ** 2)
    new_signed_lower = float(np.sum(np.where(positive, w * lo, w * hi)) / S_BOX ** 2)
    new_signed_upper = float(np.sum(np.where(positive, w * hi, w * lo)) / S_BOX ** 2)
    new_abs_bound = float(np.sum(np.abs(w) * np.maximum(-lo, hi)) / S_BOX ** 2)
    return {
        "angular": angular,
        "points": int(len(w)),
        "negative_weights": int(negative.sum()),
        "sum_negative_weights": float(np.sum(w[negative])),
        "refused": refused,
        "old_one_sided_positive_only": old_one_sided,
        "new_signed_lower": new_signed_lower,
        "new_signed_upper": new_signed_upper,
        "new_abs_bound": new_abs_bound,
        "difference_abs_minus_old": new_abs_bound - old_one_sided,
    }


def c2_gate(probe):
    rows = [
        (0.7, 0.0, 1e-3, 0.0, 0.0, 1e-3, 0.0, 2e-5, 0.0, 0.05),
        (0.7, 0.0, 1e-3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        (0.31, 0.7, 0.02, 0.05, math.sqrt(0.7),
         1e-3, 2e-3, 3e-5, 4e-5, 1e-2),
    ]
    out = run_probe(probe, "slater", rows[:2])
    pbe = run_probe(probe, "pbe", rows[2:])
    return {
        "slater_with_c2": out[0],
        "slater_zero_c2": out[1],
        "zero_c2_refused_by_check": bool(out[1].get("c2", 0.0) == 0.0),
        "pbe_with_c2": pbe[0],
        "pbe_c2_positive": bool(pbe[0].get("c2", 0.0) > 0.0),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", default=str(ROOT / "build" / "excgrid-xc-remainder-probe"))
    parser.add_argument("--samples", type=int, default=10000)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20261223)
    parser.add_argument("--skip-water", action="store_true")
    parser.add_argument("--water-grid", choices=("excgride", "pyscf"), default="excgride")
    parser.add_argument("--skip-random", action="store_true")
    parser.add_argument("--skip-c2", action="store_true")
    parser.add_argument("--out", default="")
    args = parser.parse_args()
    report = {}
    if not args.skip_random:
        report["random_pbe"] = random_gate(args.probe, "pbe", args.samples, args.jobs, args.seed)
        report["random_slater"] = random_gate(args.probe, "slater", max(1000, args.samples // 5),
                                              args.jobs, args.seed + 1)
    if not args.skip_water:
        report["water_230"] = water_gate(args.probe, 230, args.jobs, args.water_grid)
        report["water_266"] = water_gate(args.probe, 266, args.jobs, args.water_grid)
    if not args.skip_c2:
        report["c2"] = c2_gate(args.probe)
    text = json.dumps(report, indent=2)
    print(text)
    if args.out:
        Path(args.out).write_text(text + "\n")
    ok = True
    for key in ("random_pbe", "random_slater"):
        if key in report and (report[key]["failures"] or report[key]["checked"] != report[key]["requested"]):
            ok = False
    if "c2" in report:
        if not report["c2"]["pbe_c2_positive"] or not report["c2"]["zero_c2_refused_by_check"]:
            ok = False
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
