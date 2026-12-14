"""Grid sensitivity of the methane-dimer soft modes and check of the frequency-order pairing.
PBE/def2-TZVP Hessians at grid level 3 (as published) and 5, at the PBE-D4 and the PBE minima;
D4 Hessian from the excgrid probe. Pairing checked by overlaps of mass-weighted normal modes."""
import json, subprocess, sys, numpy as np
from pyscf import gto, dft, lib
lib.num_threads(4)
d4json, pbejson, probe, out = sys.argv[1:5]
FREQ = 5140.51
Z = [6, 1, 1, 1, 1, 6, 1, 1, 1, 1]; n = 10
XD = np.array(json.load(open(d4json))["B_stationary"]["geometry_bohr"])
XP = np.array(json.load(open(pbejson))["geometry_bohr"])
def pbe_h(X, level):
    mol = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z, X)], basis="def2-tzvp", unit="Bohr", verbose=0, max_memory=12000)
    mf = dft.RKS(mol); mf.xc = "pbe"; mf.grids.level = level; mf.conv_tol = 1e-12; mf.kernel()
    h = np.array(mf.Hessian().kernel()).transpose(0, 2, 1, 3).reshape(3*n, 3*n)
    return 0.5*(h+h.T), np.array(mol.atom_mass_list(isotope_avg=True))
def d4_h(X):
    txt = "".join(f"{z} {x:.17g} {y:.17g} {w:.17g}\n" for z, (x, y, w) in zip(Z, X))
    o = json.loads(subprocess.run([probe, "pbe", "0", "2", "1"], input=txt, text=True, capture_output=True, check=True).stdout)
    h = np.array(o["hessian"]).reshape(3*n, 3*n); return 0.5*(h+h.T)
def modes(h, m, X):
    mm = np.repeat(m, 3); hm = h/np.sqrt(np.outer(mm, mm))
    com = (m[:, None]*X).sum(0)/m.sum(); rel = X-com; v = []
    for k in range(3): t = np.zeros((n, 3)); t[:, k] = 1; v.append(t.ravel())
    for k in range(3): e = np.zeros(3); e[k] = 1; v.append(np.cross(e, rel).ravel())
    q, _ = np.linalg.qr(np.array(v).T*np.sqrt(mm)[:, None]); P = np.eye(3*n)-q@q.T
    w, U = np.linalg.eigh(P@hm@P); o = np.argsort(np.abs(w))[6:]; w = w[o]; U = U[:, o]
    nu = np.sign(w)*np.sqrt(np.abs(w))*FREQ; s = np.argsort(nu); return nu[s], U[:, s]
res = {}
h4 = d4_h(XD)
for lev in (3, 5):
    hd, m = pbe_h(XD, lev); nuD, UD = modes(hd+h4, m, XD)
    hp, m = pbe_h(XP, lev); nuP, UP = modes(hp, m, XP)
    ov = np.abs(UD[:, :6].T @ UP[:, :6])
    res[f"grid{lev}"] = dict(freq_pbe_d4=nuD[:6].tolist(), freq_pbe=nuP[:6].tolist(),
                             total=(nuD[:6]-nuP[:6]).tolist(), overlap_inter=ov.tolist())
    print(f"grid {lev}: PBE-D4", np.round(nuD[:6], 2), " PBE", np.round(nuP[:6], 2), " total", np.round(nuD[:6]-nuP[:6], 2))
    print("  overlap (rows PBE-D4 modes, cols PBE modes):\n", np.round(ov, 2))
json.dump(res, open(out, "w"), indent=1)
