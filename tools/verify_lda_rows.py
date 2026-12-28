#!/usr/bin/env python3
"""Closed-shell SVWN LDA rows on PySCF grids through the interval remainder probe.

Builds the twelve rows of the release record deterministically from PySCF:
H2O, NH3, CH4, HF, N2 and CO in 6-31G and 6-31G*, on the level-1 PySCF grid.
The density is the 18-bit reduced-precision closed-shell SVWN state, the
direction range is the S-metric density range a = 2 sqrt(2) s |S^-1/2 phi|^2,
and the row radius is the radius computed from the orbital gradient, mu and
Gamma before C_xc is inserted.  The probe returns the interval lower bounds,
the row C_xc is summed over all grid points, the per-row V1 samples use the
independent SymPy R3 of verify_xc_remainder.py, and the replacement B ratios
are recomputed with the same state and the new C_xc.

Requires PySCF and NumPy; the committed row numbers were measured with PySCF
2.14.0 and NumPy 2.5.2 (the level-1 grid and fixture arrays depend on those
versions).  This is the optional molecular-row verification tool, not part of
ctest: the C++ suite pins only the two HF density-boundary points and the
classified diffuse-refused points, while reproducing the twelve molecular rows
rests on this PySCF tool and the pinned environment above.

Usage:
    python tools/verify_lda_rows.py --probe build/excgrid-xc-remainder-probe [--out FILE]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from pyscf import gto
from pyscf.dft.gen_grid import Grids

sys.path.insert(0, str(Path(__file__).resolve().parent))
from oracle_citations import print_oracle_citations
from verify_xc_remainder import (PROBE_OPTIONS, S_GUARD, exact_r3_lda,
                                 lda_double_energy, run_probe)

MOLS = {
    "H2O": "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
    "NH3": ("N 0 0 0.1162; H 0 0.9377 -0.2711; H 0.8121 -0.4689 -0.2711; "
            "H -0.8121 -0.4689 -0.2711"),
    "CH4": ("C 0 0 0; H 0.6276 0.6276 0.6276; H -0.6276 -0.6276 0.6276; "
            "H -0.6276 0.6276 -0.6276; H 0.6276 -0.6276 -0.6276"),
    "HF": "F 0 0 0; H 0 0 0.917",
    "N2": "N 0 0 0; N 0 0 1.098",
    "CO": "C 0 0 0; O 0 0 1.128",
}
BASES = ("6-31g", "6-31g*")
EXPECTED = {
    ("6-31g", "H2O"): {"C_xc": 0.00692706534019081, "ratio_b": 5.554000898395168,
                        "ratio_b2": 1.238299362437681},
    ("6-31g", "NH3"): {"C_xc": 0.016401221716438947, "ratio_b": 4.3823020956370895,
                        "ratio_b2": 1.4262624784083373},
    ("6-31g", "CH4"): {"C_xc": 0.0025926214107111515, "ratio_b": 2.3659406321241017,
                        "ratio_b2": 1.0180491849959374},
    ("6-31g", "HF"): {"C_xc": 0.01053366831236242, "ratio_b": 3.977634539496171,
                       "ratio_b2": 1.3236515289128816},
    ("6-31g", "N2"): {"C_xc": 0.007477873018932312, "ratio_b": 3.8520818408139603,
                       "ratio_b2": 1.3074019427471042},
    ("6-31g", "CO"): {"C_xc": 0.0046323175560420106, "ratio_b": 3.213239494505533,
                       "ratio_b2": 1.152311312681201},
    ("6-31g*", "H2O"): {"C_xc": 0.014191324363610779, "ratio_b": 4.82481435780608,
                         "ratio_b2": 1.400092042208614},
    ("6-31g*", "NH3"): {"C_xc": 0.012009384805247065, "ratio_b": 4.198781190873794,
                         "ratio_b2": 1.2840922454977337},
    ("6-31g*", "CH4"): {"C_xc": 0.0036387897226594166, "ratio_b": 1.6989993257556604,
                         "ratio_b2": 1.0199142002343584},
    ("6-31g*", "HF"): {"C_xc": 0.008297803388144027, "ratio_b": 3.8772911551984777,
                        "ratio_b2": 1.1920635851601706},
    ("6-31g*", "N2"): {"C_xc": 0.007166526553548552, "ratio_b": 3.9044968330044836,
                        "ratio_b2": 1.194460679894064},
    ("6-31g*", "CO"): {"C_xc": 0.014048858016510206, "ratio_b": 3.8784541005583186,
                        "ratio_b2": 1.354671623671103},
}
CX = -0.75 * (3.0 / np.pi) ** (1.0 / 3.0)
VWN_A = 0.0310907
VWN_X0 = -0.10498
VWN_B = 3.72744
VWN_C = 12.9352
VWN_Q = np.sqrt(4.0 * VWN_C - VWN_B * VWN_B)
VWN_K = VWN_B * VWN_X0 / (VWN_X0 * VWN_X0 + VWN_B * VWN_X0 + VWN_C)


def rnd(x, bits=18):
    m, e = np.frexp(x)
    return np.ldexp(np.round(m * 2.0 ** bits) / 2.0 ** bits, e)


def vwn5_ec_rs(rs):
    x = np.sqrt(rs)
    xx = x * x + VWN_B * x + VWN_C
    eta = np.arctan(VWN_Q / (2.0 * x + VWN_B))
    return VWN_A * (np.log(x * x / xx) + 2.0 * VWN_B / VWN_Q * eta
                    - VWN_K * (np.log((x - VWN_X0) ** 2 / xx)
                               + 2.0 * (VWN_B + 2.0 * VWN_X0) / VWN_Q * eta))


def vwn5_dec_drs(rs):
    x = np.sqrt(rs)
    xx = x * x + VWN_B * x + VWN_C
    t1 = 2.0 / x - 2.0 * (x + VWN_B) / xx
    t2 = 2.0 / (x - VWN_X0) - 2.0 * (x + VWN_B + VWN_X0) / xx
    return VWN_A * (t1 - VWN_K * t2) / (2.0 * x)


def vwn5_d2ec_drs2(rs):
    x = np.sqrt(rs)
    xx = x * x + VWN_B * x + VWN_C
    d1 = -2.0 / x ** 2 + 2.0 * (x * x + 2.0 * VWN_B * x - VWN_C + VWN_B * VWN_B) / xx ** 2
    d2 = (-2.0 / (x - VWN_X0) ** 2
          - 2.0 * (-x * x - 2.0 * VWN_B * x + VWN_C - VWN_B * VWN_B
                   - 2.0 * x * VWN_X0 - VWN_B * VWN_X0) / xx ** 2)
    d2e_dx2 = VWN_A * (d1 - VWN_K * d2)
    d1e_dx = VWN_A * (2.0 / x - 2.0 * (x + VWN_B) / xx
                      - VWN_K * (2.0 / (x - VWN_X0) - 2.0 * (x + VWN_B + VWN_X0) / xx))
    return d2e_dx2 / (4.0 * x * x) - d1e_dx / (4.0 * x ** 3)


def rs_from_rho(rho):
    return (3.0 / (4.0 * np.pi * np.maximum(rho, 1e-300))) ** (1.0 / 3.0)


def vwn5_energy_density(rho):
    rs = rs_from_rho(rho)
    return rho * vwn5_ec_rs(rs)


def vwn5_potential(rho):
    rs = rs_from_rho(rho)
    return vwn5_ec_rs(rs) - rs / 3.0 * vwn5_dec_drs(rs)


def vwn5_kernel(rho):
    rs = rs_from_rho(rho)
    e1 = vwn5_dec_drs(rs)
    e2 = vwn5_d2ec_drs2(rs)
    return rs / (9.0 * np.maximum(rho, 1e-300)) * (rs * e2 - 2.0 * e1)


def setup(atom, basis):
    mol = gto.M(atom=atom, basis=basis, verbose=0)
    s, u = np.linalg.eigh(mol.intor("int1e_ovlp"))
    xmat = u @ np.diag(s ** -0.5) @ u.T
    h = xmat.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ xmat
    eri = mol.intor("int2e")
    eri = np.einsum("pqrs,pi,qj,rk,sl->ijkl", eri, xmat, xmat, xmat, xmat, optimize=True)
    grids = Grids(mol)
    grids.level = 1
    grids.build()
    weights = grids.weights
    ao = mol.eval_gto("GTOval", grids.coords)
    return mol, xmat, h, eri, mol.nelectron // 2, mol.energy_nuc(), weights, ao


def density_ao(xmat, p):
    return 2.0 * xmat @ p @ xmat.T


def density(ao, d_ao):
    return np.einsum("gi,ij,gj->g", ao, d_ao, ao, optimize=True)


def coulomb(eri, p):
    return np.einsum("pqrs,rs->pq", eri, p, optimize=True)


def energy(h, eri, weights, ao, xmat, p, enuc):
    d = density_ao(xmat, p)
    rho = density(ao, d)
    energy_xc = float(np.sum(weights * (CX * rho ** (4.0 / 3.0) + vwn5_energy_density(rho))))
    return float(2.0 * np.sum(h * p) + 2.0 * np.sum(p * coulomb(eri, p)) + energy_xc + enuc)


def xc_potential_orth(weights, ao, xmat, p):
    rho = density(ao, density_ao(xmat, p))
    v = (4.0 / 3.0) * CX * rho ** (1.0 / 3.0) + vwn5_potential(rho)
    v_ao = np.einsum("g,gi,gj->ij", weights * v, ao, ao, optimize=True)
    return xmat.T @ v_ao @ xmat


def gamma(eri):
    n = eri.shape[0]
    jm = eri.reshape(n * n, n * n)
    km = eri.transpose(0, 2, 1, 3).reshape(n * n, n * n)
    return max(2.0 * np.linalg.eigvalsh(jm)[-1], np.linalg.eigvalsh(km)[-1])


def scf(h, eri, weights, ao, xmat, o, enuc, glane, p0=None, maxit=400, tol=1e-12):
    p = p0
    if p is None:
        _, c = np.linalg.eigh(h)
        p = c[:, :o] @ c[:, :o].T
    fs, es = [], []
    for it in range(maxit):
        f = h + glane(p)
        err = f @ p - p @ f
        fs.append(f)
        es.append(err)
        fs, es = fs[-8:], es[-8:]
        if len(fs) > 1:
            m = len(fs)
            b = -np.ones((m + 1, m + 1))
            b[-1, -1] = 0.0
            for i in range(m):
                for j in range(m):
                    b[i, j] = np.sum(es[i] * es[j])
            rhs = np.zeros(m + 1)
            rhs[-1] = -1.0
            try:
                c = np.linalg.solve(b, rhs)[:m]
                f = sum(ci * fi for ci, fi in zip(c, fs))
            except np.linalg.LinAlgError:
                pass
        _, c = np.linalg.eigh(f)
        pn = c[:, :o] @ c[:, :o].T
        if np.linalg.norm(pn - p) < tol:
            p = pn
            break
        p = pn
    return p, c, it


def fock(h, eri, weights, ao, xmat, p):
    return (h + 2.0 * coulomb(eri, p) + xc_potential_orth(weights, ao, xmat, p))


def orbital_gradient(h, eri, weights, ao, xmat, p, o):
    f = fock(h, eri, weights, ao, xmat, p)
    _, v = np.linalg.eigh(p)
    v = v[:, ::-1]
    co, cv = v[:, :o], v[:, o:]
    return co.T @ f @ cv, co, cv


def hessian(h, eri, weights, ao, xmat, p, o):
    f = fock(h, eri, weights, ao, xmat, p)
    _, v = np.linalg.eigh(p)
    v = v[:, ::-1]
    co, cv = v[:, :o], v[:, o:]
    vdim = cv.shape[1]
    dim = o * vdim
    f_oo, f_vv = co.T @ f @ co, cv.T @ f @ cv
    hm = np.zeros((dim, dim))
    for k in range(dim):
        w = np.zeros((o, vdim))
        w.flat[k] = 1.0
        dw = co @ w @ cv.T
        dw = dw + dw.T
        gw = 2.0 * coulomb(eri, dw)
        d_ao = xmat @ dw @ xmat.T
        rho = density(ao, density_ao(xmat, p))
        drho = density(ao, d_ao)
        kernel = (4.0 / 9.0) * CX * rho ** (-2.0 / 3.0) + vwn5_kernel(rho)
        kernel_ao = np.einsum("g,gi,gj->ij", weights * kernel * drho, ao, ao, optimize=True)
        gw = gw + 2.0 * (xmat.T @ kernel_ao @ xmat)
        gw = co.T @ gw @ cv
        hm[:, k] = (2.0 * (w @ f_vv - f_oo @ w) + 2.0 * gw).ravel()
    return 0.5 * (hm + hm.T)


def certified_mu(hm):
    lam, u = np.linalg.eigh(hm)
    e = hm - u @ np.diag(lam) @ u.T
    orth = np.linalg.norm(u.T @ u - np.eye(hm.shape[0]), 2)
    if lam[0] > 0:
        return (lam[0] - np.linalg.norm(e, 2)) / (1.0 + orth)
    return lam[0] - np.linalg.norm(e, 2)


def bound(gn, mu_eff, gam):
    s = np.linspace(0.0, 1.0, 2000001)[1:]
    br = mu_eff * s - 4.0 * gn - 4.0 * gam * s ** 2 - 6.0 * gam * s ** 3
    pos = np.where(br > 0.0)[0]
    if len(pos) == 0:
        return None, None
    s1 = s[pos[0]]
    ss = np.linspace(0.0, s1, 200001)
    b = np.max(4.0 * gn * ss - mu_eff * ss ** 2 + 4.0 * gam * ss ** 3 + 6.0 * gam * ss ** 4)
    return float(b), float(s1)


def row_v1(rho, a, lower, route, seed):
    rng = np.random.default_rng(seed)
    npts = 2000
    idx = rng.integers(0, len(rho), size=npts)
    r = rho[idx]
    aa = a[idx]
    dr = aa * rng.uniform(-1.0, 1.0, size=npts)
    boundary_idx = np.arange(npts)[::5]
    sign = rng.choice((-1.0, 1.0), size=len(boundary_idx))
    bdr = np.where(sign > 0.0,
                   np.where(r[boundary_idx] + aa[boundary_idx] > 0.0,
                            aa[boundary_idx], 0.5 * r[boundary_idx]),
                   np.where(r[boundary_idx] - aa[boundary_idx] > 0.0,
                            -aa[boundary_idx], -0.5 * r[boundary_idx]))
    dr[boundary_idx] = bdr
    dr = np.where(r + dr <= 0.0, -0.5 * r, dr)
    r3 = exact_r3_lda("svwn", r, dr)
    lo = lower[idx]
    refused = route[idx] == 2
    f0 = np.abs(lda_double_energy("svwn", r))
    violations = (~refused) & (r3 < lo - 1.0e-12 * f0)
    ok = ~(violations | refused)
    return {"samples": int(npts), "checked": int(ok.sum()),
            "failures": int((violations | refused).sum()),
            "bound_violations": int(violations.sum()),
            "refused_samples": int(refused.sum()),
            "worst_lower_minus_r3": float(np.max(lo[ok] - r3[ok])) if ok.any() else None}


def run_row(probe, name, atom, basis, mol_index, basis_index, jobs):
    mol, xmat, h, eri, o, enuc, weights, ao = setup(atom, basis)
    eri_lane = rnd(eri)

    def glane(p):
        return (2.0 * rnd(coulomb(eri_lane, p))
                + rnd(xc_potential_orth(weights, ao, xmat, p)))

    p_t, c_t, _ = scf(h, eri, weights, ao, xmat, o, enuc, glane, tol=1e-6)
    q, _ = np.linalg.qr(c_t[:, :o])
    p_t = q @ q.T
    e_t = energy(h, eri, weights, ao, xmat, p_t, enuc)
    hm = hessian(h, eri, weights, ao, xmat, p_t, o)
    mu = certified_mu(hm)
    gam = gamma(eri)
    gn = np.linalg.norm(orbital_gradient(h, eri, weights, ao, xmat, p_t, o)[0])
    rho = density(ao, density_ao(xmat, p_t))
    phi2 = np.sum((ao @ xmat) ** 2, axis=1)
    _, s_initial = bound(gn, mu, gam)
    s_box = max(s_initial, 1e-8)
    a = 2.0 * np.sqrt(2.0) * s_box * phi2
    boundary_mask = a >= rho
    boundary_points = [
        {"rho": float(rho[i]), "a": float(a[i]), "a_over_rho": float(a[i] / rho[i])}
        for i in np.where(boundary_mask)[0]
    ]
    rows = list(zip(rho.tolist(), [0.0] * len(rho), a.tolist(),
                    [0.0] * len(rho), [0.0] * len(rho)))
    lower, route, reason, _segments = run_probe(probe, rows, functional="svwn", top=6,
                                                jobs=jobs)
    coeff = np.maximum(0.0, -lower) / s_box ** 2
    refused = route == 2
    cxc = float((weights * coeff).sum())
    fallback = float((weights * coeff * (route == 1)).sum())
    v1 = row_v1(rho, a, lower, route,
                seed=20261220 + mol_index + 1000 * (basis_index + 1))
    mu_eff = mu - cxc
    b_val, s1 = bound(gn, mu_eff, gam)
    gv = orbital_gradient(h, eri, weights, ao, xmat, p_t, o)[0].ravel()
    z = np.linalg.solve(hm, gv)
    r = hm @ z - gv
    quad = 4.0 * (z @ hm @ z - 2.0 * z @ r + (r @ r) / mu_eff)
    b2 = quad + (4.0 * gn + 4.0 * gam) * s1 ** 3 + 6.0 * gam * s1 ** 4
    p_s, _, _ = scf(h, eri, weights, ao, xmat, o, enuc,
                    lambda p: 2.0 * coulomb(eri, p) + xc_potential_orth(weights, ao, xmat, p),
                    p0=p_t)
    e_s = energy(h, eri, weights, ao, xmat, p_s, enuc)
    relax = e_t - e_s
    return {
        "s_box": float(s_box), "mu": float(mu), "gam": float(gam), "gn": float(gn),
        "points": int(len(rho)), "weight": float(weights.sum()),
        "routes": [int((route == 0).sum()), int((route == 1).sum()), int(refused.sum())],
        "routes_path_jet": int((route == 3).sum()),
        "refusal_reasons": {
            "density_boundary": int(((route == 2) & (reason == 1)).sum()),
            "non_finite": int(((route == 2) & (reason == 2)).sum()),
        },
        "routes_weight": [float(weights[route == 0].sum()), float(weights[route == 1].sum()),
                          float(weights[refused].sum())],
        "routes_weight_path_jet": float(weights[route == 3].sum()),
        "max_a_over_rho": float((a / rho).max()), "min_rho": float(rho.min()),
        "boundary_count": int(boundary_mask.sum()),
        "boundary_points": boundary_points,
        "C_xc": cxc if not refused.any() else None,
        "fallback_share": None if cxc == 0 else fallback / cxc,
        "worst_lower_minus_zero": float((-lower).max()),
        "v1_row": v1,
        "mu_eff": float(mu_eff), "s1": float(s1), "B": float(b_val), "B2": float(b2),
        "relax": float(relax), "ratio_b": float(b_val / relax),
        "ratio_b2": float(b2 / relax),
    }


def main():
    print_oracle_citations()
    parser = argparse.ArgumentParser(description="closed-shell SVWN LDA rows through the probe")
    parser.add_argument("--probe", default=str(Path(__file__).resolve().parent.parent / "build" /
                                              "excgrid-xc-remainder-probe"))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--out", default="")
    parser.add_argument("--check", action="store_true",
                        help="compare the rows with the numbers in the release record")
    parser.add_argument("--method", type=int, default=1,
                        help="0 centred (legacy baseline), 1 path jet (default)")
    parser.add_argument("--segments", type=int, default=4,
                        help="initial path-jet t-segments (default 4)")
    parser.add_argument("--max-segments", type=int, default=4,
                        help="maximum path-jet t-segments")
    args = parser.parse_args()
    PROBE_OPTIONS[:] = [str(args.method), str(args.segments), str(args.max_segments)]
    if not Path(args.probe).exists():
        raise SystemExit(f"probe not found: {args.probe}")
    result = {"rows": {}}
    mismatches = []
    for basis_index, basis in enumerate(BASES):
        result["rows"][basis] = {}
        for mol_index, (name, atom) in enumerate(MOLS.items()):
            row = run_row(args.probe, name, atom, basis, mol_index, basis_index, args.jobs)
            result["rows"][basis][name] = row
            cxc_text = "None" if row["C_xc"] is None else f"{row['C_xc']:.8g}"
            print(basis, name, f"C_xc={cxc_text} ratio_b={row['ratio_b']:.4f} "
                  f"ratio_b2={row['ratio_b2']:.4f} v1={row['v1_row']['checked']}/"
                  f"{row['v1_row']['samples']} fail={row['v1_row']['failures']} "
                  f"refused={row['refusal_reasons']}", flush=True)
            if args.check:
                expected = EXPECTED[(basis, name)]
                for key in ("C_xc", "ratio_b", "ratio_b2"):
                    if row[key] is None or abs(row[key] - expected[key]) > 1e-4 * abs(expected[key]):
                        mismatches.append((basis, name, key, row[key], expected[key]))
    if args.out:
        Path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if args.check:
        if args.method == 0:
            if mismatches:
                for basis, name, key, got, exp in mismatches:
                    print(f"row mismatch: {basis} {name} {key}: got {got}, expected {exp}")
                raise SystemExit(1)
            print("rows check OK: legacy method reproduces all 12 release-record rows")
        else:
            # The default path-jet route refuses the two HF rows at their one
            # density-boundary point each (a >= rho); the other ten rows must
            # match the 0.30.0 record within the comparison tolerance.
            default_mismatches = []
            for basis, rows in result["rows"].items():
                for name, row in rows.items():
                    if (basis, name) in (("6-31g", "HF"), ("6-31g*", "HF")):
                        reasons = row["refusal_reasons"]
                        refused_total = row["routes"][2]
                        if (row["C_xc"] is not None or row["boundary_count"] != 1 or
                                refused_total != 1 or reasons["density_boundary"] != 1 or
                                reasons["non_finite"] != 0 or sum(reasons.values()) != 1):
                            default_mismatches.append((
                                basis, name, "expected refusal",
                                (row["C_xc"], row["boundary_count"], refused_total, reasons),
                                (None, 1, 1, {"density_boundary": 1, "non_finite": 0})))
                    else:
                        expected = EXPECTED[(basis, name)]
                        for key in ("C_xc", "ratio_b", "ratio_b2"):
                            if (row[key] is None or
                                    abs(row[key] - expected[key]) > 1e-4 * abs(expected[key])):
                                default_mismatches.append((basis, name, key, row[key],
                                                           expected[key]))
            if default_mismatches:
                for basis, name, key, got, exp in default_mismatches:
                    print(f"row mismatch: {basis} {name} {key}: got {got}, expected {exp}")
                raise SystemExit(1)
            print("rows check OK: 10 rows match the release record within 1e-4; "
                  "the two HF rows are refused at their one density-boundary point each")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
