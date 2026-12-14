#!/usr/bin/env python3
"""Run specd4 on the 54-molecule oracle (108 energies) and on the 425 element probes,
then revert each convention of Appendix A in turn to show that every one is needed.

python3 -I check_spec.py --data data --probe d4_element_probe.json \
    --fixtures dispersion_fixtures.json --oracle dftd4_4.3.1_derivatives.json --out result.json
"""
import argparse, json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import specd4 as S

BOHR_PER_ANG = S.AATOAU

def molecules(fix, orc):
    geo = {m["name"]: m for m in json.loads(Path(fix).read_text())["molecules"]}
    out = []
    for s in json.loads(Path(orc).read_text())["systems"]:
        m = geo[s["fixture"]]
        Z = [a["z"] for a in m["atoms"]]
        R = [a["position"] for a in m["atoms"]]          # fixtures are in Bohr
        for atm in (False, True):
            out.append((f'{s["fixture"]}/{"atm" if atm else "two"}', Z, R, s["charge"], atm,
                        s["atm_on_energy" if atm else "atm_off_energy"]))
    return out

def probes(path):
    p = json.loads(Path(path).read_text())
    return [(f'{r["tag"]}/Z{r["z"][0]}', r["z"], r["x"], p["total_charge"], True, r["energy"])
            for r in p["rows"]]

def run(D, rows):
    el = {}
    worst, name = 0.0, None
    nbad = 0
    for tag, Z, R, q, atm, ref in rows:
        for z in Z:
            if z not in el: el[z] = S.Element(D, z)
        e = S.energy(D, el, Z, R, q, atm=atm)
        rel = abs(e - ref) / abs(ref)
        nbad += rel > 1e-6
        if rel > worst: worst, name = rel, tag
    return worst, name, nbad

# ---- one-at-a-time reversions of the conventions (monkeypatches)
def variant(name):
    """Return (setup, teardown) that reverts one convention of Appendix A."""
    saved = {}
    def patch(obj, attr, val):
        saved[(obj, attr)] = getattr(obj, attr); setattr(obj, attr, val)
    def restore():
        for (obj, attr), v in saved.items(): setattr(obj, attr, v)
    orig_init = S.Element.__init__
    if name == "no cap":
        patch(S, "CAP", None)
    elif name == "one Gaussian per state":
        def init(self, D, Z):
            orig_init(self, D, Z); self.ngw = np.ones_like(self.ngw)
        patch(S.Element, "__init__", init)
    elif name == "bin on refcovcn":
        def init(self, D, Z):
            orig = D.refcn; D.refcn = D.refcovcn
            try: orig_init(self, D, Z)
            finally: D.refcn = orig
        patch(S.Element, "__init__", init)
    elif name == "no zero clip":
        patch(S.np, "maximum", lambda a, b: a)
    elif name == "secondary by own element":
        # use the chemical element of the secondary system (H, F, O, C ...) instead of index k
        # secondary systems of reference.inc: 1 H2, 6 C6H6, 7 NH3, 8 CO, 9 O2, 10 N2, 11 F2, 17 Cl2
        SEC_ELEMENT = {1: 1, 6: 6, 7: 7, 8: 6, 9: 8, 10: 7, 11: 9, 17: 17}
        def init(self, D, Z):
            orig_zeff, orig_eta = D.zeff.copy(), D.eta.copy()
            ze, et = D.zeff.copy(), D.eta.copy()
            for k, z in SEC_ELEMENT.items():
                ze[k - 1], et[k - 1] = orig_zeff[z - 1], orig_eta[z - 1]
            D.zeff[:], D.eta[:] = ze, et
            try: orig_init(self, D, Z)
            finally: D.zeff[:], D.eta[:] = orig_zeff, orig_eta
        patch(S.Element, "__init__", init)
    elif name == "use tabulated secq":
        orig_zeta = S.zeta
        secq = {}
        import re
        txt = (Path(DATA) / "reference.inc").read_text()
        for m in re.finditer(r"data\s+secq\s*\((\d+)\)\s*/\s*([-0-9.]+)_wp", txt):
            secq[int(m.group(1))] = float(m.group(2))
        def init(self, D, Z):
            # same as Element.__init__ but with reference argument Z^eff_k + secq_k
            def z2(zref, z, eta, _k=[None]):
                return orig_zeta(zref, z, eta)
            orig_init(self, D, Z)
            n = self.n
            for r in range(1, n + 1):
                k = D.refsys[(r, Z)]
                if k == 0: continue
                zk = D.zeff[k - 1]
                sec = D.sscale[k] * D.secaiw[k] * orig_zeta(zk + secq[k], zk + D.clsh[(r, Z)], D.eta[k - 1])
                a = D.ascale[(r, Z)] * (D.alphaiw[(r, Z)] - D.hcount[(r, Z)] * sec)
                self.alpha[r - 1] = np.maximum(a, 0.0)
        patch(S.Element, "__init__", init)
    elif name == "eeq hardness in zeta":
        # the EEQ hardness table (eeq_eta, the one on the diagonal of A) used in zeta
        # instead of the D4 chemical_hardness table, in both zeta call sites
        # (reference scaling in Element.__init__ and the Gaussian weights)
        orig_weights = S.weights
        def with_eeq_eta(D, fn):
            orig = D.eta.copy()
            n = min(len(D.eta), len(D.eeq_eta))
            D.eta[:n] = D.eeq_eta[:n]
            try: return fn()
            finally: D.eta[:] = orig
        def init(self, D, Z):
            with_eeq_eta(D, lambda: orig_init(self, D, Z))
        def weights(D, el, Z, cn, q):
            return with_eeq_eta(D, lambda: orig_weights(D, el, Z, cn, q))
        patch(S.Element, "__init__", init)
        patch(S, "weights", weights)
    elif name == "charged three-body C6":
        orig_energy = S.energy
        def energy(D, el, Z, R, qtot=0.0, p=S.PBE, atm=True):
            e2 = orig_energy(D, el, Z, R, qtot, p, atm=False)
            if not atm: return e2
            Zl = list(Z); Rn = np.asarray(R, float)
            cn, mcn = S.coordination_numbers(D, Zl, Rn)
            q = S.eeq_charges(D, Zl, Rn, mcn, qtot)
            C6 = S.c6_matrix(el, Zl, S.weights(D, el, Zl, cn, q))
            orig_c6 = S.c6_matrix
            S.c6_matrix = lambda el_, Z_, w_: C6
            try: e = orig_energy(D, el, Z, R, qtot, p, atm=True)
            finally: S.c6_matrix = orig_c6
            return e
        patch(S, "energy", energy)
    return restore

def main():
    ap = argparse.ArgumentParser()
    for a in ("data", "probe", "fixtures", "oracle", "out"): ap.add_argument("--" + a)
    a = ap.parse_args()
    global DATA
    DATA = a.data
    D = S.Data(a.data)
    sets = {"54 molecules (108 energies)": molecules(a.fixtures, a.oracle),
            "85 elements (425 energies)": probes(a.probe)}
    res = {}
    for v in ["as specified", "no cap", "one Gaussian per state", "bin on refcovcn",
              "no zero clip", "secondary by own element", "use tabulated secq", "charged three-body C6",
              "eeq hardness in zeta"]:
        restore = variant(v) if v != "as specified" else (lambda: None)
        try:
            for sname, rows in sets.items():
                w, n, bad = run(D, rows)
                res.setdefault(v, {})[sname] = dict(worst=w, at=n, above_1e6=int(bad), rows=len(rows))
                print(f"{v:28s} {sname:28s} worst {w:9.2e} at {n:14s} rows>1e-6: {bad}")
        finally:
            restore()
    if a.out: Path(a.out).write_text(json.dumps(res, indent=1))

if __name__ == "__main__":
    main()
