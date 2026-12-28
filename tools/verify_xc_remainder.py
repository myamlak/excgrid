#!/usr/bin/env python3
"""The interval-tier XC remainder check: path validity, water gate rows and diffuse rows.

Runs the excgrid interval-tier remainder probe (tools/xc_remainder_probe.cpp) over
independently built pyscf density fixtures and compares its per-point lower bounds
with an independent double-precision path integral of exact second derivatives.

Validity (V1): for random (point, direction) samples, the exact R3 along the path
is integrated with 12-point Gauss-Legendre from analytic second derivatives of the
published closed-shell PBE energy density; the bound must satisfy
R3 >= lower - 1e-12 |f0|.  One failure is a bug, never a tolerance to widen.
A guard-band pass exercises boxes that straddle the Tiny denominator thresholds.

Water rows: H2O / 6-31G / (75, 302) unpruned, top orders 6, 5, 4 at s = 5.8e-5 and
top order 6 at s = 2e-5 and 2e-4; the naive expanded-hull row is the negative control
(the monotone-row hull must be loose, C_xc >= 50).

Diffuse rows: H2O, NH3, CH4, HF, CO / 6-31+G* on the shipped fine-pruned grid level
(id 3); the grid is built by the probe's grid mode and pyscf evaluates the density
and S-metric direction ranges on those points.  The fallback share is recorded, and
the total C_xc is compared with mu = 0.58 and mu/2 = 0.29.

Alkane rows: C4..C10 / def2-SVP on the fine-pruned grid at a provisional 18-bit
radius 1.0e-4 (and optionally 1.5e-4); every per-atom C_xc and the per-atom log-log
slope are recorded.

Run from the tree root:

    python tools/verify_xc_remainder.py --probe build/excgrid-xc-remainder-probe
    python tools/verify_xc_remainder.py --rows v1,water,diffuse

The default enclosure is the path-conditioned `Taylor1` route
(`excgrid-interval-tier-3`); `--method 0` selects the legacy centred bivariate
route as a comparison baseline, and `--segments/--max-segments` select the
path-jet partition.  `--diffuse-legacy` also runs the legacy route on each
diffuse fixture and classifies its refused points by density geometry.

Usage: python tools/verify_xc_remainder.py [--probe path] [--rows LIST] [--jobs N]
                                           [--out FILE] [--method 0|1]
                                           [--segments N] [--max-segments N]
                                           [--diffuse-legacy]
"""

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import sympy as sp

from oracle_citations import print_oracle_citations

ROOT = Path(__file__).resolve().parent.parent
MU = 0.58
S_WATER = 5.8e-5
S_GUARD = 1e-14
#: 18-bit-mantissa radii for the five diffuse-basis small molecules.
S_DIFFUSE = {
    "H2O": 1.18e-4,
    "NH3": 7.95e-5,
    "CH4": 4.0e-5,
    "HF": 4.9e-5,
    "CO": 1.705e-4,
}
DIFFUSE_ATOMS = {
    "H2O": "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
    "NH3": ("N 0 0 0.1162; H 0 0.9377 -0.2711; H 0.8121 -0.4689 -0.2711; "
            "H -0.8121 -0.4689 -0.2711"),
    "CH4": ("C 0 0 0; H 0.6276 0.6276 0.6276; H -0.6276 -0.6276 0.6276; "
            "H -0.6276 0.6276 -0.6276; H 0.6276 -0.6276 -0.6276"),
    "HF": "F 0 0 0; H 0 0 0.917",
    "CO": "C 0 0 0; O 0 0 1.128",
}

# ---------------------------------------------------------------- exact double path truth
# Independent double-precision PBE energy density and its partial derivatives from
# the published expression (same constants, guarded monomial form), through SymPy.

rho_s, sigma_s = sp.symbols("rho sigma", positive=True)
KAPPA = sp.Float("0.804", 30)
MU_PBE = sp.Float("0.2195149727645171", 30)
BETA = sp.Float("0.06672455060314922", 30)
GAMMA = (1 - sp.log(2)) / sp.pi ** 2
PA, A1, B1, B2, B3, B4 = [sp.Float(x, 30) for x in
                          ("0.0310907", "0.21370", "7.5957", "3.5876", "1.6382", "0.49294")]
TINY = sp.Float("1e-16", 30)
CX = -sp.Rational(3, 4) * (3 / sp.pi) ** sp.Rational(1, 3)
CRS = (3 / (4 * sp.pi)) ** sp.Rational(1, 3)
KFC = (3 * sp.pi ** 2) ** sp.Rational(1, 3)
KSC = 2 * (3 * sp.pi ** 2) ** sp.Rational(1, 6) / sp.sqrt(sp.pi)

_ex_unif = CX * rho_s ** sp.Rational(1, 3)
_kf_rho = KFC * rho_s ** sp.Rational(4, 3)
_s2 = sp.Rational(1, 4) * sigma_s / (_kf_rho + TINY) ** 2
_fx = (1 + KAPPA) - KAPPA / (1 + (MU_PBE / KAPPA) * _s2)
_e_x = rho_s * _ex_unif * _fx
_rs = CRS * rho_s ** (-sp.Rational(1, 3))
_srs = sp.sqrt(_rs)
_den = 2 * PA * (B1 * _srs + B2 * _rs + B3 * _rs * _srs + B4 * _rs ** 2)
_ec = -2 * PA * (1 + A1 * _rs) * sp.log(1 + 1 / _den)
_ks_rho = KSC * rho_s ** sp.Rational(7, 6)
_t2 = sp.Rational(1, 4) * sigma_s / (_ks_rho + TINY) ** 2
_aa = (BETA / GAMMA) / (sp.exp(-_ec / GAMMA) - 1)
_at2 = _aa * _t2
_hh = GAMMA * sp.log(1 + (BETA / GAMMA) * _t2 * (1 + _at2) / (1 + _at2 + _at2 ** 2))
_e_c = rho_s * (_ec + _hh)
_f = _e_x + _e_c

_FUNCS = {}
for _name, _expr in {
    "f": _f,
    "r": sp.diff(_f, rho_s, 1),
    "s": sp.diff(_f, sigma_s, 1),
    "rr": sp.diff(_f, rho_s, 2),
    "rs": sp.diff(_f, rho_s, sigma_s),
    "ss": sp.diff(_f, sigma_s, 2),
}.items():
    _FUNCS[_name] = sp.lambdify((rho_s, sigma_s), _expr, "numpy")

# Independent closed-shell LDA energy densities for the LDA validity rows.
_LDA_RS = CRS * rho_s ** (-sp.Rational(1, 3))
_LDA_X = sp.sqrt(_LDA_RS)
_LDA_A = sp.Float("0.0310907", 30)


def _vwn_e(atomic, x0, b, c):
    xx = _LDA_X * _LDA_X + b * _LDA_X + c
    q = sp.sqrt(4 * c - b * b)
    eta = sp.atan(q / (2 * _LDA_X + b))
    return atomic * (
        sp.log(_LDA_X * _LDA_X / xx) + 2 * b * eta / q
        - b * x0 / (x0 * x0 + b * x0 + c) * (
            sp.log((_LDA_X - x0) ** 2 / xx) + 2 * (b + 2 * x0) * eta / q))


def _pw92_gc(atomic, a1, b1, b2, b3, b4):
    return -2 * atomic * (1 + a1 * _LDA_RS) * sp.log(
        1 + 1 / (2 * atomic * (
            b1 * sp.sqrt(_LDA_RS) + b2 * _LDA_RS
            + b3 * _LDA_RS ** sp.Rational(3, 2) + b4 * _LDA_RS ** 2)))


_LDA_E_SLATER = CX * rho_s ** sp.Rational(4, 3)
_LDA_E_VWN5 = rho_s * _vwn_e(
    _LDA_A, sp.Float("-0.10498", 30), sp.Float("3.72744", 30), sp.Float("12.9352", 30))
_LDA_E_VWN3 = rho_s * _vwn_e(
    _LDA_A, sp.Float("-0.409286", 30), sp.Float("13.072", 30), sp.Float("42.7198", 30))
_LDA_E_PW92 = rho_s * _pw92_gc(
    sp.Float("0.031091", 30), sp.Float("0.2137", 30), sp.Float("7.5957", 30),
    sp.Float("3.5876", 30), sp.Float("1.6382", 30), sp.Float("0.49294", 30))
_LDA_EXPRESSIONS = {
    "slater": _LDA_E_SLATER,
    "vwn5": _LDA_E_VWN5,
    "vwn3": _LDA_E_VWN3,
    "pw92": _LDA_E_PW92,
    "svwn": _LDA_E_SLATER + _LDA_E_VWN5,
    "spw92": _LDA_E_SLATER + _LDA_E_PW92,
}
_LDA_F = {}
_LDA_F2 = {}
for _lda_name, _lda_expr in _LDA_EXPRESSIONS.items():
    _LDA_F[_lda_name] = sp.lambdify(rho_s, _lda_expr, "numpy")
    _LDA_F2[_lda_name] = sp.lambdify(rho_s, sp.diff(_lda_expr, rho_s, 2), "numpy")

_GL_X, _GL_W = np.polynomial.legendre.leggauss(12)
_GL_T = 0.5 * (_GL_X + 1.0)
_GL_W = 0.5 * _GL_W


def exact_r3(rho, sigma, dr, x, y):
    """Exact R3 for arrays of paths: R3 = int_0^1 (1-t)(h''(t)-h''(0)) dt."""
    rho = np.asarray(rho, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    dr = np.asarray(dr, dtype=float)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    def hpp(t):
        rt = rho + t * dr
        st = sigma + 2.0 * t * x + t * t * y
        valid = (rt > 0.0) & (st >= 0.0)
        out = np.full(np.broadcast(rt, st).shape, np.nan)
        if np.any(valid):
            rt_v = rt[valid]
            st_v = st[valid]
            qs = 2.0 * x[valid] + 2.0 * t * y[valid]
            out[valid] = (
                _FUNCS["rr"](rt_v, st_v) * dr[valid] ** 2
                + 2.0 * _FUNCS["rs"](rt_v, st_v) * dr[valid] * qs
                + _FUNCS["ss"](rt_v, st_v) * qs * qs
                + 2.0 * _FUNCS["s"](rt_v, st_v) * y[valid]
            )
        return out

    h0 = hpp(0.0)
    total = np.zeros(np.broadcast(rho, sigma).shape)
    finite = np.isfinite(h0)
    for t, w in zip(_GL_T, _GL_W):
        ht = hpp(float(t))
        finite &= np.isfinite(ht)
        total = np.where(finite, total + w * (1.0 - float(t)) * (ht - h0), np.nan)
    return total


def double_energy(rho, sigma):
    return np.asarray(_FUNCS["f"](rho, sigma), dtype=float)


def lda_double_energy(functional, rho):
    return np.asarray(_LDA_F[functional](np.asarray(rho, dtype=float)), dtype=float)


def exact_r3_lda(functional, rho, dr):
    """Exact R3 along a pure-density path for a closed-shell LDA functional."""
    rho = np.asarray(rho, dtype=float)
    dr = np.asarray(dr, dtype=float)
    f2 = _LDA_F2[functional]

    def hpp(t):
        return f2(rho + t * dr) * dr * dr

    h0 = hpp(0.0)
    total = np.zeros(np.broadcast(rho, dr).shape)
    for t, w in zip(_GL_T, _GL_W):
        total += w * (1.0 - float(t)) * (hpp(float(t)) - h0)
    return total


# ---------------------------------------------------------------- probe driver

# Extra probe positional arguments selected from the command line:
# [method, pathSegments, maxPathSegments].
PROBE_OPTIONS = []

# Optional number of worst weighted points to include as per-point diagnostics.
TOP_K = 0


def run_probe(probe, rows, functional="pbe", top=6, floor=S_GUARD, pieces=8, rungs=8, jobs=1):
    """Run the bound probe over rows [(rho, sigma, a, b, g0), ...] in parallel chunks."""
    n = len(rows)
    if n == 0:
        return (np.empty(0), np.empty(0, dtype=int), np.empty(0, dtype=int),
                np.empty(0, dtype=int))
    jobs = max(1, min(int(jobs), n))
    bounds = [(n * i) // jobs for i in range(jobs + 1)]
    chunks = [rows[bounds[i]:bounds[i + 1]] for i in range(jobs)]

    def one(chunk):
        text = "".join(f"{r:.17g} {s:.17g} {a:.17g} {b:.17g} {g:.17g}\n"
                       for r, s, a, b, g in chunk)
        completed = subprocess.run(
            [probe, functional, str(top), str(floor), str(pieces), str(rungs),
             *PROBE_OPTIONS],
            input=text, capture_output=True, text=True, check=True)
        out = []
        for line in completed.stdout.splitlines():
            parts = line.split()
            if parts[0] == "error":
                out.append((0.0, 2, 0, 0))
            else:
                reason = int(parts[2]) if len(parts) > 2 else 0
                segments = int(parts[3]) if len(parts) > 3 else 0
                out.append((float(parts[0]), int(parts[1]), reason, segments))
        if len(out) != len(chunk):
            raise RuntimeError(f"probe returned {len(out)} rows for {len(chunk)} inputs")
        return out

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        for part in pool.map(one, chunks):
            results.extend(part)
    lower = np.array([p[0] for p in results], dtype=float)
    route = np.array([p[1] for p in results], dtype=int)
    reason = np.array([p[2] for p in results], dtype=int)
    segments = np.array([p[3] for p in results], dtype=int)
    return lower, route, reason, segments


def probe_grid(probe, mol, level=3):
    """Build the excgrid fine-pruned grid through the probe's grid mode."""
    lines = "".join(f"{int(z)} {x:.17g} {y:.17g} {zz:.17g}\n"
                    for z, (x, y, zz) in zip(mol.atom_charges(), mol.atom_coords()))
    out = subprocess.run([probe, "grid", str(level)], input=lines,
                         capture_output=True, text=True, check=True).stdout.splitlines()
    record = {}
    i = 0
    while i < len(out):
        line = out[i]
        if line.startswith("RECORD "):
            p = line.split()
            record.update(total_raw=int(p[1]), total_retained=int(p[2]), blocks=int(p[3]),
                          trim_weight=float(p[4]), block_target=int(p[5]))
        elif line.startswith("ATOM "):
            record.setdefault("atoms", []).append(line)
        elif line.startswith("SCHEDULE "):
            record.setdefault("schedules", []).append(line)
        elif line == "POINTS":
            i += 1
            break
        i += 1
    data = np.array([[float(v) for v in line.split()[:4]] for line in out[i:]], dtype=float)
    return data[:, :3].copy(), data[:, 3].copy(), record


def fixture_digest(fx):
    h = hashlib.sha256()
    for key in ("w", "rho", "g0", "sig0", "psi2", "dpsi2", "a", "b"):
        arr = np.ascontiguousarray(fx[key], dtype=np.float64)
        h.update(arr.tobytes())
    return h.hexdigest()


def build_fixture(probe, atom, basis, s_box, grid="unpruned", level=3):
    from pyscf import gto, dft
    mol = gto.M(atom=atom, basis=basis, unit="Angstrom", verbose=0)
    mf = dft.RKS(mol)
    mf.xc = "PBE,PBE"
    mf.conv_tol = 1e-12
    record = None
    if grid == "unpruned":
        mf.grids.atom_grid = (75, 302)
        mf.grids.prune = None
        mf.kernel()
        coords = mf.grids.coords
        weights = mf.grids.weights
        grid_label = "(75, 302) unpruned"
    else:
        coords, weights, record = probe_grid(probe, mol, level)
        mf.grids.build()
        mf.grids.coords = coords.copy()
        mf.grids.weights = weights.copy()
        mf.grids.non0tab = None
        mf.kernel()
        grid_label = f"fine-pruned level {level} (90 radial, max angular 434, 15-region schedule)"
    density = mf.make_rdm1()
    ao = mol.eval_gto("GTOval_sph_deriv1", coords)
    rho = np.einsum("gm,mn,gn->g", ao[0], density, ao[0])
    grad = 2.0 * np.einsum("xgm,mn,gn->xg", ao[1:4], density, ao[0])
    g0 = np.sqrt((grad ** 2).sum(0))
    sig0 = g0 ** 2
    overlap = mol.intor("int1e_ovlp")
    sinv = np.linalg.inv(overlap)
    psi2 = np.einsum("gm,mn,gn->g", ao[0], sinv, ao[0])
    dpsi2 = sum(np.einsum("gm,mn,gn->g", ao[k], sinv, ao[k]) for k in (1, 2, 3))
    keep = (rho > 1e-10) & (weights > 0)
    w, rho, g0, sig0, psi2, dpsi2 = [
        x[keep] for x in (weights, rho, g0, sig0, psi2, dpsi2)]
    root2 = math.sqrt(2.0)
    a = 2.0 * root2 * s_box * psi2
    b = 4.0 * root2 * s_box * np.sqrt(psi2 * dpsi2)
    fx = dict(w=w, rho=rho, g0=g0, sig0=sig0, psi2=psi2, dpsi2=dpsi2, a=a, b=b,
              s_box=s_box, grid=grid_label, record=record, kept=int(len(w)))
    fx["digest"] = fixture_digest(fx)
    return fx


def row_metrics(probe, fx, top=6, jobs=1, top_k=None):
    rows = list(zip(fx["rho"].tolist(), fx["sig0"].tolist(), fx["a"].tolist(),
                    fx["b"].tolist(), fx["g0"].tolist()))
    lower, route, reason, segments = run_probe(probe, rows, top=top, jobs=jobs)
    coeff = np.maximum(0.0, -lower) / fx["s_box"] ** 2
    if top_k is None:
        top_k = TOP_K
    top_points = None
    if top_k and len(coeff):
        order = np.argsort(-coeff)[:int(top_k)]
        top_points = []
        for i in order:
            rho_i = float(fx["rho"][i])
            g_i = float(fx["g0"][i])
            top_points.append({
                "index": int(i),
                "rho": rho_i,
                "sigma": float(fx["sig0"][i]),
                "a": float(fx["a"][i]),
                "b": float(fx["b"][i]),
                "gradNorm": g_i,
                "a_over_rho": (float(fx["a"][i]) / rho_i) if rho_i > 0.0 else None,
                "b_over_grad": (float(fx["b"][i]) / g_i) if g_i > 0.0 else None,
                "weight": float(fx["w"][i]),
                "lower": float(lower[i]),
                "contribution": float(fx["w"][i] * coeff[i]),
                "route": int(route[i]),
                "reason": int(reason[i]),
                "segments": int(segments[i]),
            })
    refused = int((route == 2).sum())
    refused_mask = route == 2
    positive_box = fx["rho"] > fx["a"]
    sub_floor_box = positive_box & (fx["rho"] - fx["a"] <= S_GUARD)
    refusal_reasons = {
        "density_boundary": int(((route == 2) & (reason == 1)).sum()),
        "non_finite": int(((route == 2) & (reason == 2)).sum()),
        "strictly_positive_sub_floor": int((refused_mask & sub_floor_box).sum()),
        "strictly_positive_above_floor": int((refused_mask & positive_box & ~sub_floor_box).sum()),
        "zero_crossing_geometry": int((refused_mask & ~positive_box).sum()),
    }
    if refused:
        ok_points = route != 2
        partial_coeff = np.where(ok_points, coeff, 0.0)
        partial = float((fx["w"] * partial_coeff).sum())
        partial_max = float((fx["w"] * partial_coeff).max()) if len(coeff) else 0.0
        return {"topOrder": int(top), "s": fx["s_box"], "points": int(len(lower)),
                "C_xc": None, "margin_mu_over_C": None, "row_status": "refused",
                "routes_centred": int((route == 0).sum()),
                "routes_fallback": int((route == 1).sum()),
                "routes_path_jet": int((route == 3).sum()),
                "routes_refused": refused,
                "refusal_reasons": refusal_reasons,
                "segments_used": int(segments.max()) if len(segments) else 0,
                "fallback_share": None, "max_point_weight_bound": None,
                "partial_C_xc_ok_points": partial,
                "partial_max_point_weight_bound_ok_points": partial_max,
                "top_points": top_points,
                "lower": lower, "route": route, "reason": reason, "segments": segments}
    cxc = float((fx["w"] * coeff).sum())
    fallback = float((fx["w"] * coeff * (route == 1)).sum())
    return {"topOrder": int(top), "s": fx["s_box"], "points": int(len(lower)),
            "C_xc": cxc, "margin_mu_over_C": (MU / cxc if cxc > 0 else None),
            "row_status": "ok",
            "routes_centred": int((route == 0).sum()),
            "routes_fallback": int((route == 1).sum()),
            "routes_path_jet": int((route == 3).sum()),
            "routes_refused": 0,
            "refusal_reasons": refusal_reasons,
            "segments_used": int(segments.max()) if len(segments) else 0,
            "fallback_share": (fallback / cxc if cxc > 0 else 0.0),
            "max_point_weight_bound": float((fx["w"] * coeff).max()) if len(coeff) else 0.0,
            "top_points": top_points,
            "lower": lower, "route": route, "reason": reason, "segments": segments}


# ---------------------------------------------------------------- V1 checks

def v1_points(npts, guard=False, seed=12345):
    import random
    rng = random.Random(seed)
    points = []
    samples = []
    # Direction samples are geometric gradient-perturbation paths: a gradient
    # change vector delta of norm delta_norm <= b gives X = g . delta and
    # Y = ||delta||^2, so x^2 <= g^2 y (the admissible domain on RemainderDirection).
    if guard:
        for i in range(600):
            r = 10.0 ** rng.uniform(-14.0, -8.0)
            g = 10.0 ** rng.uniform(-3.0, 0.0)
            a = min(r * rng.uniform(0.2, 0.85), r - 1.0e-15)
            b = g * rng.uniform(0.0, 0.5)
            points.append((r, g * g, a, b, g))
            if i % 4 == 0:
                dr = a * rng.choice((-1.0, 1.0))
                delta_norm = b * rng.choice((0.0, 1.0))
                x = g * delta_norm * rng.choice((-1.0, 1.0))
                y = delta_norm * delta_norm
            else:
                dr = a * rng.uniform(-1.0, 1.0)
                delta_norm = b * rng.uniform(0.0, 1.0)
                x = g * delta_norm * rng.uniform(-1.0, 1.0)
                y = delta_norm * delta_norm
            samples.append((dr, x, y))
        # Deterministic geometric boundary samples around both guard scales.
        for r0 in (9.0e-15, 1.0e-14, 1.1e-14, 2.0e-14, 5.0e-14, 1.0e-13, 2.0e-13,
                   4.0e-13, 6.0e-13, 1.0e-12, 2.0e-12, 1.0e-11):
            for mult in (0.0, 0.5, 0.8):
                r = r0
                g = 0.3
                a = r * mult
                b = g * mult
                for dr, x, y in ((-a, -g * b, b * b), (a, g * b, b * b), (0.0, 0.0, b * b)):
                    points.append((r, g * g, a, b, g))
                    samples.append((dr, x, y))
        # Targeted points just above the density floor with a nearly rho: the
        # path crosses below the floor while rho(t) stays positive.
        for r0 in (1.05e-14, 1.1e-14):
            r = r0
            g = 0.3
            a = 0.95 * r
            b = 0.1 * g
            for dr, x, y in ((-a, -g * b, b * b), (a, g * b, b * b), (0.0, 0.0, b * b)):
                points.append((r, g * g, a, b, g))
                samples.append((dr, x, y))
    else:
        for i in range(npts):
            r = 10.0 ** rng.uniform(-7.0, 1.0)
            g = 10.0 ** rng.uniform(-3.0, 0.5)
            a = r * rng.uniform(0.0, 0.5) + 1.0e-12 * r
            b = g * rng.uniform(0.0, 0.5)
            points.append((r, g * g, a, b, g))
            if i % 5 == 0:
                dr = a * rng.choice((-1.0, 1.0))
                delta_norm = b * rng.choice((0.0, 1.0))
                x = g * delta_norm * rng.choice((-1.0, 1.0))
                y = delta_norm * delta_norm
            else:
                dr = a * rng.uniform(-1.0, 1.0)
                delta_norm = b * rng.uniform(0.0, 1.0)
                x = g * delta_norm * rng.uniform(-1.0, 1.0)
                y = delta_norm * delta_norm
            samples.append((dr, x, y))
    return points, samples


def _v1_result(probe, points, samples, jobs):
    lower, route, reason, _segments = run_probe(probe, points, jobs=jobs)
    rho = np.array([p[0] for p in points])
    sigma = np.array([p[1] for p in points])
    a = np.array([p[2] for p in points])
    b = np.array([p[3] for p in points])
    dr = np.array([s[0] for s in samples])
    x = np.array([s[1] for s in samples])
    y = np.array([s[2] for s in samples])
    r3 = exact_r3(rho, sigma, dr, x, y)
    f0 = np.abs(double_energy(rho, sigma))
    refused = route == 2
    ok = np.isfinite(r3) & (~refused)
    violations = np.where(ok & (r3 < lower - 1.0e-12 * f0))[0]
    failures = np.concatenate([violations, np.where(refused)[0]])
    result = {
        "samples": int(len(points)), "checked": int(ok.sum()),
        "failures": int(len(failures)), "bound_violations": int(len(violations)),
        "refused_points": int(refused.sum()),
        "routes": {"centred": int((route == 0).sum()),
                   "fallback": int((route == 1).sum()),
                   "path_jet": int((route == 3).sum()),
                   "refused": int(refused.sum())},
        "refusal_reasons": {
            "density_boundary": int(((route == 2) & (reason == 1)).sum()),
            "non_finite": int(((route == 2) & (reason == 2)).sum()),
        },
        "worst_lower_minus_r3": float(np.max(np.where(ok, lower - r3, -np.inf))),
    }
    return result, failures, (rho, sigma, a, b, dr, x, y, r3, lower, route)


def run_v1(probe, npts=2000, guard=False, jobs=1):
    points, samples = v1_points(npts, guard=guard)
    result, failures, arrays = _v1_result(probe, points, samples, jobs)
    if guard:
        rho, sigma, a, b, dr, x, y, r3, lower, route = arrays
        rlo = np.maximum(rho - a, S_GUARD)
        result["boxes_below_exchange_guard"] = int((rlo < 5.0e-13).sum())
        result["boxes_below_correlation_guard"] = int((rlo < 2.0e-14).sum())
        result["boxes_floor_reached"] = int((rho - a <= S_GUARD).sum())
        result["boxes_crossing_floor_above"] = int(((rho > S_GUARD) & (rho - a <= S_GUARD)).sum())
    if len(failures):
        rho, sigma, a, b, dr, x, y, r3, lower, route = arrays
        idx = int(failures[0])
        result["first_failure"] = {
            "index": idx, "rho": float(rho[idx]), "sigma": float(sigma[idx]),
            "a": float(a[idx]), "b": float(b[idx]), "dr": float(dr[idx]),
            "x": float(x[idx]), "y": float(y[idx]),
            "R3": float(r3[idx]), "lower": float(lower[idx]), "route": int(route[idx])}
    return result


def _lda_v1(probe, functional, npts, guard, seed, jobs):
    rng = np.random.default_rng(seed)
    if guard:
        rho = 10.0 ** rng.uniform(-14.0, -8.0, size=npts)
        a = rho * rng.uniform(0.2, 0.9, size=npts)
    else:
        rho = 10.0 ** rng.uniform(-7.0, 1.0, size=npts)
        a = rho * rng.uniform(0.001, 0.6, size=npts)
    rows = list(zip(rho.tolist(), [0.0] * npts, a.tolist(), [0.0] * npts, [0.0] * npts))
    lower, route, reason, _segments = run_probe(probe, rows, functional=functional, top=6,
                                                jobs=jobs)
    dr = a * rng.uniform(-1.0, 1.0, size=npts)
    if npts >= 5:
        dr[::5] = a[::5] * rng.choice((-1.0, 1.0), size=len(dr[::5]))
    r3 = exact_r3_lda(functional, rho, dr)
    f0 = np.abs(lda_double_energy(functional, rho))
    refused = route == 2
    ok = np.isfinite(r3) & (rho + dr > 0.0) & (~refused)
    violations = np.where(ok & (r3 < lower - 1.0e-12 * f0))[0]
    failures = np.concatenate([violations, np.where(refused)[0]])
    return {"samples": int(npts), "checked": int(ok.sum()), "failures": int(len(failures)),
            "bound_violations": int(len(violations)), "refused_points": int(refused.sum()),
            "routes": {"centred": int((route == 0).sum()),
                       "fallback": int((route == 1).sum()),
                       "path_jet": int((route == 3).sum()),
                       "refused": int(refused.sum())},
            "refusal_reasons": {
                "density_boundary": int(((route == 2) & (reason == 1)).sum()),
                "non_finite": int(((route == 2) & (reason == 2)).sum()),
            },
            "boxes_floor_reached": int((rho - a <= S_GUARD).sum()),
            "worst_lower_minus_r3": float(np.max(np.where(ok, lower - r3, -np.inf)))}


def run_lda_rows(probe, jobs, npts=2000):
    result = {}
    for index, functional in enumerate(_LDA_EXPRESSIONS):
        ordinary = _lda_v1(probe, functional, npts, False, 20261221 + index, jobs)
        guard = _lda_v1(probe, functional, 600, True, 20261321 + index, jobs)
        result[functional] = {"ordinary": ordinary, "guard": guard}
        print(f"  {functional}: ordinary {ordinary['checked']}/{ordinary['samples']} checked, "
              f"{ordinary['failures']} failures; guard {guard['checked']}/{guard['samples']} "
              f"checked, {guard['failures']} failures", flush=True)
    return result


def run_row_v1(probe, fx, npts=2000, seed=20261220, jobs=1, top=6):
    rng = np.random.default_rng(seed)
    n = len(fx["rho"])
    idx = rng.integers(0, n, size=npts)
    rho = fx["rho"][idx]
    sigma = fx["sig0"][idx]
    g = fx["g0"][idx]
    a = fx["a"][idx]
    b = fx["b"][idx]
    rows = list(zip(rho.tolist(), sigma.tolist(), a.tolist(), b.tolist(), g.tolist()))
    lower, route, reason, _segments = run_probe(probe, rows, top=top, jobs=jobs)
    cos_theta = rng.uniform(-1.0, 1.0, size=npts)
    delta_norm = b * np.sqrt(rng.uniform(0.0, 1.0, size=npts))
    delta_z = delta_norm * cos_theta
    x = g * delta_z
    y = delta_norm ** 2
    dr = rng.uniform(-1.0, 1.0, size=npts) * a
    if npts >= 5:
        signs = rng.choice((-1.0, 1.0), size=len(dr[::5]))
        dr[::5] = a[::5] * signs
        x[::5] = g[::5] * b[::5] * rng.choice((-1.0, 1.0), size=len(dr[::5]))
        y[::5] = b[::5] ** 2
    r3 = exact_r3(rho, sigma, dr, x, y)
    f0 = np.abs(double_energy(rho, sigma))
    refused = route == 2
    ok = (np.isfinite(r3) & (rho + dr > 0.0) & (sigma + 2.0 * x + y >= 0.0)
          & (~refused))
    violations = np.where(ok & (r3 < lower - 1.0e-12 * f0))[0]
    failures = np.concatenate([violations, np.where(refused)[0]])
    return {"samples": int(npts), "checked": int(ok.sum()), "failures": int(len(failures)),
            "bound_violations": int(len(violations)), "refused_points": int(refused.sum()),
            "routes": {"centred": int((route == 0).sum()),
                       "fallback": int((route == 1).sum()),
                       "path_jet": int((route == 3).sum()),
                       "refused": int(refused.sum())},
            "refusal_reasons": {
                "density_boundary": int(((route == 2) & (reason == 1)).sum()),
                "non_finite": int(((route == 2) & (reason == 2)).sum()),
            },
            "worst_lower_minus_r3": float(np.max(np.where(ok, lower - r3, -np.inf)))}


# ---------------------------------------------------------------- naive expanded hull

class _IV:
    __array_priority__ = 1000

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=float)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=float)

    @staticmethod
    def cast(other):
        return other if isinstance(other, _IV) else _IV(other)

    def mag(self):
        return np.maximum(np.abs(self.lo), np.abs(self.hi))

    def __add__(self, o):
        o = _IV.cast(o)
        return _IV(np.nextafter(self.lo + o.lo, -np.inf), np.nextafter(self.hi + o.hi, np.inf))
    __radd__ = __add__

    def __neg__(self):
        return _IV(-self.hi, -self.lo)

    def __sub__(self, o):
        o = _IV.cast(o)
        return _IV(np.nextafter(self.lo - o.hi, -np.inf), np.nextafter(self.hi - o.lo, np.inf))

    def __rsub__(self, o):
        return _IV.cast(o) - self

    def __mul__(self, o):
        o = _IV.cast(o)
        p = np.stack([self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi])
        p = np.nan_to_num(p, nan=0.0)
        return _IV(np.nextafter(p.min(0), -np.inf), np.nextafter(p.max(0), np.inf))
    __rmul__ = __mul__

    def recip(self):
        bad = (self.lo <= 0) & (self.hi >= 0)
        lo = np.where(bad, -np.inf, np.nextafter(1.0 / self.hi, -np.inf))
        hi = np.where(bad, np.inf, np.nextafter(1.0 / self.lo, np.inf))
        return _IV(lo, hi)

    def __truediv__(self, o):
        return self * _IV.cast(o).recip()

    def __rtruediv__(self, o):
        return _IV.cast(o) * self.recip()

    def sqr(self):
        a, b = self.lo * self.lo, self.hi * self.hi
        straddle = (self.lo <= 0) & (self.hi >= 0)
        lo = np.where(straddle, 0.0, np.minimum(a, b))
        return _IV(np.maximum(np.nextafter(lo, -np.inf), 0.0),
                   np.nextafter(np.maximum(a, b), np.inf))

    def __pow__(self, p):
        p = float(p)
        if p == int(p):
            n = int(p)
            if n == 0:
                return _IV(np.ones_like(self.lo))
            if n == 1:
                return self
            if n == 2:
                return self.sqr()
            if n < 0:
                return (self ** (-n)).recip()
            if n % 2 == 0:
                return self.sqr() ** (n // 2)
            return _IV(np.nextafter(self.lo ** n, -np.inf), np.nextafter(self.hi ** n, np.inf))
        lo = np.maximum(self.lo, 0.0)
        a, b = lo ** p, self.hi ** p
        if p > 0:
            return _IV(np.nextafter(a, -np.inf), np.nextafter(b, np.inf))
        return _IV(np.nextafter(b, -np.inf), np.nextafter(a, np.inf))


def _vdown(x, k=1):
    for _ in range(k):
        x = np.nextafter(x, -np.inf)
    return x


def _vup(x, k=1):
    for _ in range(k):
        x = np.nextafter(x, np.inf)
    return x


def _ivlog(x):
    return _IV(_vdown(np.log(x.lo), 4), _vup(np.log(x.hi), 4)) if isinstance(x, _IV) else np.log(x)


def _ivexp(x):
    return _IV(_vdown(np.exp(x.lo), 4), _vup(np.exp(x.hi), 4)) if isinstance(x, _IV) else np.exp(x)


def _ivsqrt(x):
    if isinstance(x, _IV):
        return _IV(_vdown(np.sqrt(np.maximum(x.lo, 0.0)), 2), _vup(np.sqrt(x.hi), 2))
    return np.sqrt(x)


def naive_hull_cxc(fx):
    """Expanded-derivative interval hull R3 bound (the loose negative control)."""
    mod_i = {"log": _ivlog, "exp": _ivexp, "sqrt": _ivsqrt}
    f_i = sp.lambdify((rho_s, sigma_s), _f, mod_i)
    s_i = sp.lambdify((rho_s, sigma_s), sp.diff(_f, sigma_s), mod_i)
    rr_i = sp.lambdify((rho_s, sigma_s), sp.diff(_f, rho_s, 2), mod_i)
    rs_i = sp.lambdify((rho_s, sigma_s), sp.diff(_f, rho_s, sigma_s), mod_i)
    ss_i = sp.lambdify((rho_s, sigma_s), sp.diff(_f, sigma_s, 2), mod_i)
    rho0, sig0, g0, a, b = fx["rho"], fx["sig0"], fx["g0"], fx["a"], fx["b"]
    rlo = np.maximum(rho0 - a, S_GUARD)
    rhi = rho0 + a
    slo = np.maximum(g0 - b, 0.0) ** 2
    shi = (g0 + b) ** 2
    r_box, s_box = _IV(rlo, rhi), _IV(slo, shi)
    e_s = s_i(r_box, s_box)
    e_rr = rr_i(r_box, s_box)
    e_rs = rs_i(r_box, s_box)
    e_ss = ss_i(r_box, s_box)
    e_f = f_i(r_box, s_box)
    e0 = double_energy(rho0, sig0)
    es0 = _FUNCS["s"](rho0, sig0)
    err0 = _FUNCS["rr"](rho0, sig0)
    ers0 = _FUNCS["rs"](rho0, sig0)
    ess0 = _FUNCS["ss"](rho0, sig0)
    er0 = _FUNCS["r"](rho0, sig0)
    dr = _IV(-a, a)
    x = _IV(-g0 * b, g0 * b)
    y = _IV(np.zeros_like(b), b * b)
    t = _IV(np.zeros_like(a), np.ones_like(a))
    qs = 2.0 * x + 2.0 * (t * y)
    d = (e_rr * dr.sqr() + 2.0 * (e_rs * (dr * qs)) + e_ss * qs.sqr() + 2.0 * (e_s * y)
         - (err0 * dr.sqr() + 2.0 * ers0 * (dr * (2.0 * x))
            + ess0 * qs.sqr() + 2.0 * es0 * y)
         + 2.0 * ers0 * (dr * (2.0 * (t * y))) + ess0 * (qs.sqr() - (2.0 * x).sqr()))
    path_bound = 0.5 * d.mag()
    h1 = er0 * dr + es0 * (2.0 * x)
    h2 = (err0 * dr.sqr() + 2.0 * ers0 * (dr * (2.0 * x))
          + ess0 * ((2.0 * x) * (2.0 * x)) + 2.0 * es0 * y)
    zero = ((e_f - _IV(e0)) - h1 - 0.5 * h2).mag()
    bound = np.minimum(path_bound, zero)
    return float((fx["w"] * bound / fx["s_box"] ** 2).sum())


# ---------------------------------------------------------------- alkane geometry

def alkane(n_carbon):
    """All-trans linear alkane geometry in Angstrom (C-C 1.53, C-H 1.09, tetrahedral)."""
    if n_carbon < 2:
        raise ValueError("alkane needs at least two carbons")
    cc = 1.53
    ch = 1.09
    half = math.radians(109.47122063449069 / 2.0)
    step = cc * math.sin(half)
    rise = cc * math.cos(half)
    atoms = []
    for i in range(n_carbon):
        atoms.append(("C", (i * step, 0.0 if i % 2 == 0 else rise, 0.0)))
    for i in range(n_carbon):
        ci = np.array(atoms[i][1])
        dirs = []
        if i > 0:
            nb = np.array(atoms[i - 1][1]) - ci
            dirs.append(nb / np.linalg.norm(nb))
        if i + 1 < n_carbon:
            nb = np.array(atoms[i + 1][1]) - ci
            dirs.append(nb / np.linalg.norm(nb))
        if len(dirs) == 2:
            bis = dirs[0] + dirs[1]
            bis /= np.linalg.norm(bis)
            perp = np.cross(dirs[0], dirs[1])
            perp /= np.linalg.norm(perp)
            for sign in (-1.0, 1.0):
                hdir = -0.5773502691896258 * bis + 0.816496580927726 * sign * perp
                atoms.append(("H", tuple(ci + ch * hdir)))
        elif len(dirs) == 1:
            u = dirs[0]
            helper = np.array([0.0, 1.0, 0.0])
            if abs(np.dot(helper, u)) > 0.9:
                helper = np.array([0.0, 0.0, 1.0])
            e1 = np.cross(u, helper)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(u, e1)
            axis = -u
            for k in range(3):
                ang = 2.0 * math.pi * k / 3.0
                hdir = 0.3333333333333333 * axis + 0.9428090415820634 * (
                    math.cos(ang) * e1 + math.sin(ang) * e2)
                atoms.append(("H", tuple(ci + ch * hdir)))
    return "; ".join(f"{el} {x:.10f} {y:.10f} {z:.10f}" for el, (x, y, z) in atoms)


def run_water_rows(probe, jobs):
    fx = build_fixture(probe, DIFFUSE_ATOMS["H2O"], "6-31g", S_WATER, grid="unpruned")
    out = {"fixture": {"grid": fx["grid"], "points": fx["kept"], "digest": fx["digest"]}}
    for top in (6, 5, 4, 3):
        m = row_metrics(probe, fx, top=top, jobs=jobs)
        out[f"top_{top}"] = {k: v for k, v in m.items() if k not in ("lower", "route", "reason", "segments")}
    for s in (2.0e-5, 2.0e-4):
        scale = s / S_WATER
        fx_s = dict(fx)
        fx_s["a"] = fx["a"] * scale
        fx_s["b"] = fx["b"] * scale
        fx_s["s_box"] = s
        m = row_metrics(probe, fx_s, top=6, jobs=jobs)
        out[f"radius_{s:.6g}"] = {k: v for k, v in m.items() if k not in ("lower", "route", "reason", "segments")}
    out["naive_hull_C_xc"] = naive_hull_cxc(fx)
    out["v1_ordinary"] = run_v1(probe, 2000, guard=False, jobs=jobs)
    out["v1_guard"] = run_v1(probe, 708, guard=True, jobs=jobs)
    out["v1_water_row"] = run_row_v1(probe, fx, npts=2000, jobs=jobs)
    out["v1_water_top5"] = run_row_v1(probe, fx, npts=2000, jobs=jobs, top=5)
    out["v1_water_top4"] = run_row_v1(probe, fx, npts=2000, jobs=jobs, top=4)
    out["v1_water_top3"] = run_row_v1(probe, fx, npts=2000, jobs=jobs, top=3)
    return out


def legacy_refused_fixture(probe, fx, jobs):
    """Run the legacy centred method on the same fixture and classify its refusals."""
    saved = list(PROBE_OPTIONS)
    PROBE_OPTIONS[:] = ["0", "4", "4"]
    try:
        rows = list(zip(fx["rho"].tolist(), fx["sig0"].tolist(), fx["a"].tolist(),
                        fx["b"].tolist(), fx["g0"].tolist()))
        lower, route, reason, _segments = run_probe(probe, rows, top=6, jobs=jobs)
    finally:
        PROBE_OPTIONS[:] = saved
    mask = route == 2
    positive_box = fx["rho"] > fx["a"]
    sub_floor = positive_box & (fx["rho"] - fx["a"] <= S_GUARD)
    indices = np.where(mask)[0]
    points = [[float(fx["rho"][i]), float(fx["sig0"][i]), float(fx["a"][i]),
               float(fx["b"][i]), float(fx["g0"][i])] for i in indices]
    return {
        "count": int(mask.sum()),
        "indices": [int(i) for i in indices],
        "points": points,
        "classes": {
            "strictly_positive_sub_floor": int((mask & sub_floor).sum()),
            "strictly_positive_above_floor": int((mask & positive_box & ~sub_floor).sum()),
            "zero_crossing_geometry": int((mask & ~positive_box).sum()),
        },
        "reasons": {
            "density_boundary": int((reason[mask] == 1).sum()),
            "non_finite": int((reason[mask] == 2).sum()),
        },
    }


def run_diffuse_rows(probe, jobs, names=None, legacy=False):
    out = {}
    for name in (names or list(S_DIFFUSE)):
        s1 = S_DIFFUSE[name]
        fx = build_fixture(probe, DIFFUSE_ATOMS[name], "6-31+g*", s1, grid="fine-pruned", level=3)
        m = row_metrics(probe, fx, top=6, jobs=jobs)
        rec = {"grid": fx["grid"], "kept": fx["kept"], "digest": fx["digest"],
               "record": fx["record"]}
        rec.update({k: v for k, v in m.items() if k not in ("lower", "route", "reason", "segments")})
        if legacy:
            rec["legacy_refused"] = legacy_refused_fixture(probe, fx, jobs)
        rec["v1_row"] = run_row_v1(probe, fx, npts=min(2000, fx["kept"]), jobs=jobs)
        out[name] = rec
    return out


def run_alkane_rows(probe, jobs, radii):
    out = {}
    for radius in radii:
        rows = {}
        for n in range(4, 11):
            name = f"C{n}H{2 * n + 2}"
            fx = build_fixture(probe, alkane(n), "def2-svp", radius, grid="fine-pruned", level=3)
            m = row_metrics(probe, fx, top=6, jobs=jobs)
            n_atoms = n + (2 * n + 2)
            v1 = run_row_v1(probe, fx, npts=min(2000, fx["kept"]), jobs=jobs)
            rows[name] = {"n_atoms": n_atoms, "kept": fx["kept"], "digest": fx["digest"],
                          "grid": fx["grid"], "C_xc": m["C_xc"],
                          "C_xc_per_atom": (None if m["C_xc"] is None else m["C_xc"] / n_atoms),
                          "row_status": m["row_status"],
                          "fallback_share": m["fallback_share"],
                          "routes": [m["routes_centred"], m["routes_fallback"],
                                     m["routes_refused"]],
                          "v1_row": v1}
            print(f"  {name}: {v1['checked']} V1 checked, {v1['failures']} failures", flush=True)
        xs = np.array([rows[f"C{n}H{2 * n + 2}"]["n_atoms"] for n in range(4, 11)], dtype=float)
        per_atom = [rows[f"C{n}H{2 * n + 2}"]["C_xc_per_atom"] for n in range(4, 11)]
        if any(value is None for value in per_atom):
            slope = None
        else:
            ys = np.array(per_atom, dtype=float)
            slope = (float(np.polyfit(np.log(xs), np.log(np.maximum(ys, 1e-300)), 1)[0])
                     if np.all(ys > 0) else None)
        out[f"s_{radius:.6g}"] = {"provisional_radius": radius, "rows": rows,
                                  "per_atom_loglog_slope": slope}
    return out


def check_libm_ulp():
    """Measure host libm error against high-precision mpmath for the primitives used."""
    import mpmath as mp
    mp.mp.dps = 60
    rng = np.random.default_rng(7)

    def ulp_error(value, reference):
        value = float(value)
        if value == 0.0:
            return 0.0 if reference == 0 else float("inf")
        return float(abs(mp.mpf(value) - mp.mpf(reference)) / mp.mpf(math.ulp(value)))

    samples = {
        "log": [10.0 ** float(rng.uniform(-300.0, 300.0)) for _ in range(5000)],
        "log1p": [10.0 ** float(rng.uniform(-100.0, 10.0)) for _ in range(5000)],
        "exp": [float(rng.uniform(-700.0, 700.0)) for _ in range(5000)],
        "sqrt": [10.0 ** float(rng.uniform(-300.0, 300.0)) for _ in range(5000)],
        "atan": [float(rng.uniform(-10.0, 10.0)) for _ in range(5000)],
    }
    result = {}
    for name, values in samples.items():
        fn = getattr(math, name)
        high = getattr(mp, name)
        result[name] = max(ulp_error(fn(x), high(mp.mpf(x))) for x in values)
    worst_pow = 0.0
    for _ in range(5000):
        x = 10.0 ** float(rng.uniform(-30.0, 30.0))
        for p, q in ((1, 3), (4, 3), (-1, 3), (7, 6)):
            exponent = float(p) / float(q)
            worst_pow = max(worst_pow, ulp_error(math.pow(x, exponent),
                                                 mp.power(mp.mpf(x), mp.mpf(exponent))))
    result["pow_same_double_exponent"] = worst_pow
    return result


def main():
    print_oracle_citations()
    parser = argparse.ArgumentParser(description="interval-tier XC remainder verification")
    parser.add_argument("--probe", default=str(ROOT / "build" / "excgrid-xc-remainder-probe"))
    parser.add_argument("--rows", default="v1,water",
                        help="comma list: v1, water, diffuse, alkanes, lda, libm, all "
                             "(default: v1,water)")
    parser.add_argument("--jobs", type=int, default=max(1, min(8, os.cpu_count() or 1)))
    parser.add_argument("--out", default="")
    parser.add_argument("--diffuse-names", default="")
    parser.add_argument("--alkane-radii", default="1.0e-4,1.5e-4")
    parser.add_argument("--method", type=int, default=1,
                        help="0 centred (legacy baseline), 1 path jet (default)")
    parser.add_argument("--segments", type=int, default=4,
                        help="initial path-jet t-segments (default 4)")
    parser.add_argument("--max-segments", type=int, default=4,
                        help="maximum path-jet t-segments; above --segments enables bisection")
    parser.add_argument("--diffuse-legacy", action="store_true",
                        help="also run the legacy centred method on the diffuse fixtures")
    parser.add_argument("--top-k", type=int, default=0,
                        help="include this many worst weighted points as per-point diagnostics")
    args = parser.parse_args()
    global TOP_K
    TOP_K = max(0, args.top_k)
    if not Path(args.probe).exists():
        raise SystemExit(f"probe not found: {args.probe} (build excgrid-xc-remainder-probe)")
    global PROBE_OPTIONS
    PROBE_OPTIONS = [str(args.method), str(args.segments), str(args.max_segments)]
    rows = {item.strip() for item in args.rows.split(",") if item.strip()}
    if "all" in rows:
        rows = {"v1", "water", "diffuse", "alkanes", "lda"}
    known = {"v1", "water", "diffuse", "alkanes", "lda", "libm"}
    unknown = rows - known
    if unknown:
        raise SystemExit(f"unknown row(s): {', '.join(sorted(unknown))}")
    started = time.time()
    version = subprocess.run([str(args.probe), "version"], capture_output=True, text=True,
                             check=True).stdout.strip()
    result = {"interval_tier_version": version, "mu": MU, "rows": {}}
    if "libm" in rows:
        result["rows"]["libm"] = check_libm_ulp()
    if "v1" in rows:
        result["rows"]["v1_ordinary"] = run_v1(args.probe, 2000, guard=False, jobs=args.jobs)
        result["rows"]["v1_guard"] = run_v1(args.probe, 714, guard=True, jobs=args.jobs)
    if "lda" in rows:
        result["rows"]["lda"] = run_lda_rows(args.probe, args.jobs)
    if "water" in rows:
        result["rows"]["water"] = run_water_rows(args.probe, args.jobs)
    if "diffuse" in rows:
        names = [n.strip() for n in args.diffuse_names.split(",") if n.strip()] or None
        result["rows"]["diffuse"] = run_diffuse_rows(args.probe, args.jobs, names=names,
                                                     legacy=args.diffuse_legacy)
    if "alkanes" in rows:
        radii = [float(x) for x in args.alkane_radii.split(",") if x.strip()]
        result["rows"]["alkanes"] = run_alkane_rows(args.probe, args.jobs, radii)
    result["elapsed_seconds"] = round(time.time() - started, 1)
    text = json.dumps(result, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
