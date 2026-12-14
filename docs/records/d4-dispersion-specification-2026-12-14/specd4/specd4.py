#!/usr/bin/env python3
"""specd4 -- the default D4 model written from the paper's Sec. II and Appendix A only.

Purpose: show that the written specification (Eqs. 1-5 of the paper, the cap of
Eq. 6, and the seven conventions of Appendix A) is complete, i.e. that a second
implementation built from it reproduces dftd4 4.3.1.  The program logic below
follows the text, equation by equation; the numerical tables (reference data,
radii, electronegativities, hardnesses, EEQ parameters, PBE damping parameters)
are read from the data files distributed with dftd4/multicharge, exactly as a
reader of the papers would take them from the published supporting data.

Usage:  python3 -I specd4.py --data DIR --probe d4_element_probe.json
  DIR holds reference.inc, hardness.f90, zeff.f90, r4r2.f90, en.f90, covrad.f90
  (dftd4 4.3.1, src/dftd4/[data/]) and eeq2019.f90 (multicharge, src/multicharge/param/).
No dependency beyond numpy and math.erf.
"""
import argparse, json, math, re, sys
from pathlib import Path
import numpy as np

# ---------------------------------------------------------------- data tables
NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?"

def fortran_array(text, name):
    """Numbers of `name(max_elem) = [...]` in a Fortran module (comments stripped)."""
    m = re.search(rf"\b{name}\s*\(\s*max_elem\s*\)\s*=", text)
    if not m:
        raise KeyError(name)
    body = text[m.end():]
    body = "\n".join(l.split("!")[0] for l in body.splitlines())
    start = body.index("[")
    depth, end = 0, None
    for i, ch in enumerate(body[start:], start):
        if ch == "[": depth += 1
        elif ch == "]":
            depth -= 1
            if depth == 0: end = i; break
    vals = re.findall(NUM + r"(?=_wp|\s*[,\]&])", body[start + 1:end])
    return np.array([float(v.replace("d", "e").replace("D", "e")) for v in vals])

def reference_inc(path):
    """Parse the `data name(idx) / values /` statements of reference.inc."""
    lines = []
    for l in Path(path).read_text().splitlines():
        l = l.split("!")[0].rstrip()
        if not l.strip(): continue
        lines.append(l.strip().lstrip("&").rstrip("&"))
    text = " ".join(lines)
    out = {}
    for m in re.finditer(r"data\s+(\w+)\s*\(([^)]*)\)\s*/([^/]*)/", text):
        name, idx, vals = m.group(1), m.group(2), m.group(3)
        idx = [s.strip() for s in idx.split(",")]
        v = [float(x.strip().replace("_wp", "")) for x in vals.split(",") if x.strip()]
        out.setdefault(name, {})[tuple(idx)] = v
    return out

AATOAU = 1.0 / 0.529177210903  # CODATA 2018 bohr in angstrom

class Data:
    def __init__(self, d):
        d = Path(d)
        t = lambda f: (d / f).read_text()
        self.eta = fortran_array(t("hardness.f90"), "chemical_hardness")       # D4 hardness
        self.zeff = fortran_array(t("zeff.f90"), "effective_nuclear_charge")
        r4 = fortran_array(t("r4r2.f90"), "r4_over_r2")
        self.r4r2 = np.sqrt(0.5 * r4 * np.sqrt(np.arange(1, len(r4) + 1)))   # sqrt(Z)-weighted <r4>/<r2>
        self.en = fortran_array(t("en.f90"), "pauling_en")
        self.rcov = 4.0 / 3.0 * AATOAU * fortran_array(t("covrad.f90"), "covalent_rad_2009")
        e = t("eeq2019.f90")
        self.chi = fortran_array(e, "eeq_chi")
        self.eeq_eta = fortran_array(e, "eeq_eta")
        self.kcn = fortran_array(e, "eeq_kcnchi")
        self.rad = fortran_array(e, "eeq_rad")
        ref = reference_inc(d / "reference.inc")
        self.nref = {int(k[0]): int(v[0]) for k, v in ref["refn"].items()}
        def col(name):
            return {(int(k[0]), int(k[1])): v[0] for k, v in ref[name].items()}
        self.refcn, self.refcovcn = col("refcn"), col("refcovcn")
        self.clsq, self.clsh = col("clsq"), col("clsh")
        self.hcount, self.ascale = col("hcount"), col("ascale")
        self.refsys = {k: int(v) for k, v in col("refsys").items()}
        self.alphaiw = {(int(k[1]), int(k[2])): np.array(v) for k, v in ref["alphaiw"].items()}
        self.secaiw = {int(k[1]): np.array(v) for k, v in ref["secaiw"].items()}
        self.sscale = {int(k[0]): v[0] for k, v in ref["sscale"].items()}

# ---------------------------------------------------------------- constants (Appendix A)
BETA1, GAMMA, BETA2 = 3.0, 2.0, 6.0
K0 = 7.5                      # erf steepness of both coordination numbers (2019 paper)
K4, K5, K6 = 4.10451, 19.08857, 2 * 11.28174 ** 2   # delta_EN of Eq. (1) (2019 paper)
CAP = 8.0                     # convention 1
NBIN_MAX = 19                 # convention 2
FREQ = np.array([0.000001, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0,
                 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 7.5, 10.0])
# trapezoidal Casimir--Polder weights on the 23 imaginary frequencies
TRAPZ = np.zeros(23)
TRAPZ[:-1] += 0.5 * np.diff(FREQ); TRAPZ[1:] += 0.5 * np.diff(FREQ)
PBE = dict(s6=1.0, s8=0.95948085, a1=0.38574991, a2=4.80688534, s9=1.0, alp=16.0)

def zeta(zref, z, eta):
    """Eq. (A1); the z <= 0 branch is the program's guard (Appendix A)."""
    if z < 0.0:
        return math.exp(BETA1)
    return math.exp(BETA1 * (1.0 - math.exp(GAMMA * eta * (1.0 - zref / z))))

def nint(x):
    return int(math.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1)

# ---------------------------------------------------------------- reference setup (Appendix A)
class Element:
    def __init__(self, D, Z):
        n = D.nref[Z]
        self.n = n
        self.cnw = np.array([D.refcovcn[(r, Z)] for r in range(1, n + 1)])     # weighting column
        self.qref = np.array([D.clsq[(r, Z)] for r in range(1, n + 1)])         # EEQ reference charges
        # conventions 2 and 3: Gaussian counts binned on refcn
        bins = [min(nint(D.refcn[(r, Z)]), NBIN_MAX) for r in range(1, n + 1)]
        pop = [1 if b == 0 else 0 for b in range(NBIN_MAX + 1)]
        for b in bins: pop[b] += 1
        self.ngw = np.array([pop[b] * (pop[b] + 1) // 2 for b in bins])
        # conventions 4-6: reduced reference polarizabilities, Eq. (A4)
        self.alpha = np.zeros((n, 23))
        for r in range(1, n + 1):
            k = D.refsys[(r, Z)]
            a = D.alphaiw[(r, Z)].copy()
            if k != 0:
                zk = D.zeff[k - 1]                       # element with atomic number k (conv. 5)
                sec = D.sscale[k] * D.secaiw[k] * zeta(zk, zk + D.clsh[(r, Z)], D.eta[k - 1] * 1.0)
                a = D.ascale[(r, Z)] * (a - D.hcount[(r, Z)] * sec)
            else:
                a = D.ascale[(r, Z)] * a
            self.alpha[r - 1] = np.maximum(a, 0.0)       # convention 4, per frequency

# ---------------------------------------------------------------- model, Sec. II
def coordination_numbers(D, Z, R):
    n = len(Z); cn = np.zeros(n); mcn = np.zeros(n)
    for i in range(n):
        for j in range(n):
            if i == j: continue
            r = np.linalg.norm(R[i] - R[j])
            rc = D.rcov[Z[i] - 1] + D.rcov[Z[j] - 1]
            f = 0.5 * (1.0 + math.erf(-K0 * (r - rc) / rc))
            den = K4 * math.exp(-(abs(D.en[Z[i] - 1] - D.en[Z[j] - 1]) + K5) ** 2 / K6)
            cn[i] += den * f          # Eq. (1)
            mcn[i] += f               # charge-model CN
    return cn, mcn

def eeq_charges(D, Z, R, mcn, qtot):
    n = len(Z)
    if CAP is None:                                                          # cap reverted
        capped = mcn
    else:
        capped = math.log1p(math.exp(CAP)) - np.log1p(np.exp(CAP - mcn))    # Eq. (6), conv. 1
    chi = np.array([D.chi[z - 1] for z in Z]) - np.array([D.kcn[z - 1] for z in Z]) * np.sqrt(capped)
    M = np.zeros((n + 1, n + 1)); rhs = np.zeros(n + 1)
    for i in range(n):
        ai = D.rad[Z[i] - 1]
        M[i, i] = D.eeq_eta[Z[i] - 1] + 2.0 / math.sqrt(math.pi) / (math.sqrt(2.0) * ai)
        for j in range(i):
            aj = D.rad[Z[j] - 1]
            r = np.linalg.norm(R[i] - R[j])
            M[i, j] = M[j, i] = math.erf(r / math.sqrt(ai * ai + aj * aj)) / r
    M[n, :n] = M[:n, n] = 1.0
    rhs[:n] = -chi; rhs[n] = qtot
    return np.linalg.solve(M, rhs)[:n]                                       # Eq. (3)

def weights(D, el, Z, cn, q):
    """zeta-scaled Gaussian weights, Eqs. (4)-(5) with the A.5 guard."""
    out = []
    for i, z in enumerate(Z):
        e = el[z]
        d2 = (cn[i] - e.cnw) ** 2
        g = np.array([sum(math.exp(-BETA2 * j * d2[r]) for j in range(1, e.ngw[r] + 1))
                      for r in range(e.n)])
        norm = g.sum()
        if norm > math.sqrt(sys.float_info.min):
            w = g / norm
        else:
            w = np.where(np.abs(e.cnw - e.cnw.max()) < 1e-12, 1.0, 0.0)
        zi = D.zeff[z - 1]; gi = D.eta[z - 1]
        out.append(np.array([w[r] * zeta(e.qref[r] + zi, q[i] + zi, gi) for r in range(e.n)]))
    return out

def c6_matrix(el, Z, w):
    n = len(Z); C = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1):
            ai = w[i] @ el[Z[i]].alpha; aj = w[j] @ el[Z[j]].alpha
            C[i, j] = C[j, i] = 3.0 / math.pi * np.sum(ai * aj * TRAPZ)
    return C

def energy(D, el, Z, R, qtot=0.0, p=PBE, atm=True):
    Z = list(Z); R = np.asarray(R, float)
    cn, mcn = coordination_numbers(D, Z, R)
    q = eeq_charges(D, Z, R, mcn, qtot)
    C6 = c6_matrix(el, Z, weights(D, el, Z, cn, q))
    n = len(Z); e2 = 0.0
    rr = lambda i, j: 3.0 * D.r4r2[Z[i] - 1] * D.r4r2[Z[j] - 1]
    r0 = lambda i, j: p["a1"] * math.sqrt(rr(i, j)) + p["a2"]
    for i in range(n):
        for j in range(i):          # each unordered pair once
            r2 = float(np.sum((R[i] - R[j]) ** 2))
            t6 = 1.0 / (r2 ** 3 + r0(i, j) ** 6); t8 = 1.0 / (r2 ** 4 + r0(i, j) ** 8)
            e2 -= C6[i, j] * (p["s6"] * t6 + p["s8"] * rr(i, j) * t8)
    e3 = 0.0
    if atm:
        C60 = c6_matrix(el, Z, weights(D, el, Z, cn, np.zeros(n)))      # convention 7
        for i in range(n):
            for j in range(i):
                for k in range(j):
                    rij = np.linalg.norm(R[i] - R[j]); rik = np.linalg.norm(R[i] - R[k])
                    rjk = np.linalg.norm(R[j] - R[k])
                    c9 = p["s9"] * math.sqrt(abs(C60[i, j] * C60[i, k] * C60[j, k]))
                    rrr = rij * rik * rjk
                    f = 1.0 / (1.0 + 6.0 * (r0(i, j) * r0(i, k) * r0(j, k) / rrr) ** (p["alp"] / 3.0))
                    a2, b2, c2 = rij * rij, rjk * rjk, rik * rik
                    ang = 0.375 * (a2 + b2 - c2) * (a2 - b2 + c2) * (-a2 + b2 + c2) / rrr ** 5 + 1.0 / rrr ** 3
                    e3 += c9 * ang * f
    return e2 + e3

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--probe", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    D = Data(a.data)
    probe = json.loads(Path(a.probe).read_text())
    assert probe["method"] == "pbe" and probe["three_body"]
    el = {}
    rows, worst = [], (0.0, None)
    for row in probe["rows"]:
        for z in row["z"]:
            if z not in el: el[z] = Element(D, z)
        e = energy(D, el, row["z"], row["x"], probe["total_charge"])
        rel = abs(e - row["energy"]) / abs(row["energy"])
        rows.append(dict(z=row["z"][0], tag=row["tag"], ref=row["energy"], spec=e, rel=rel))
        if rel > worst[0]: worst = (rel, rows[-1])
    print(f"rows {len(rows)}  elements {len({r['z'] for r in rows})}")
    print(f"worst relative difference {worst[0]:.3e}  ({worst[1]})")
    print(f"rows above 1e-6: {sum(r['rel'] > 1e-6 for r in rows)}")
    if a.out:
        Path(a.out).write_text(json.dumps(dict(worst=worst[0], rows=rows), indent=1))

if __name__ == "__main__":
    main()
