"""Dimer (S22 water or methane; argv[6])  D4 frequency application at the PBE-D4 stationary point in a chosen basis (part B only).
A: reproduce the package's frequency_record.json at the published S22 geometry (PBE/6-31G,
   grid level 1) with (i) the recorded Hessians, (ii) excgrid v0.24.0 + fixes, (iii) dftd4 PR #410.
B: optimise at PBE-D4/6-31G (dftd4 4.3.1 PySCF hook, geomeTRIC), then PBE Hessian + D4 Hessians
   at the stationary point; report all 12 frequencies, first-order and exact D4 shifts, and the
   analytic-vs-reference agreement."""
import json, subprocess, sys, os, tempfile
import numpy as np
from pyscf import gto, dft
ev, probe, pr410, out = sys.argv[1:5]
BASIS = sys.argv[5] if len(sys.argv) > 5 else "6-31g"
FREQ = 5140.51
B2A = 0.52917721090380
SYS = sys.argv[6] if len(sys.argv) > 6 else "s22_water_dimer"
rh = {s["name"]: s for s in json.load(open(os.path.join(ev, "reference_hessians.json")))["systems"]}[SYS]
Z = [a["z"] for a in rh["atoms"]]; X0 = np.array([a["position"] for a in rh["atoms"]], float); n = len(Z)

def pbe_hessian(X, level):
    mol = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z, X)], basis=BASIS, unit="Bohr", verbose=0, max_memory=12000)
    mf = dft.RKS(mol); mf.xc = "pbe"; mf.grids.level = level; mf.conv_tol = 1e-12; mf.kernel()
    h = np.array(mf.Hessian().kernel()).transpose(0, 2, 1, 3).reshape(3*n, 3*n)
    return 0.5*(h+h.T), np.array(mol.atom_mass_list(isotope_avg=True))
def mw(h, m): mm = np.repeat(m, 3); return h/np.sqrt(np.outer(mm, mm))
def rigid(X, m):
    com = (m[:, None]*X).sum(0)/m.sum(); rel = X-com; v = []
    for k in range(3): t = np.zeros((n, 3)); t[:, k] = 1; v.append(t.ravel())
    for k in range(3): e = np.zeros(3); e[k] = 1; v.append(np.cross(e, rel).ravel())
    q, _ = np.linalg.qr(np.array(v).T*np.sqrt(np.repeat(m, 3))[:, None]); return q
def analyse(hd, h4, m, X):
    q = rigid(X, m); P = np.eye(3*n)-q@q.T
    w, U = np.linalg.eigh(P@mw(hd+h4, m)@P); o = np.argsort(np.abs(w))[6:]; w = w[o]; U = U[:, o]
    nu = np.sign(w)*np.sqrt(np.abs(w))*FREQ
    d = np.einsum("ia,ij,ja->a", U, mw(h4, m), U)*FREQ**2/(2*nu)
    s = np.argsort(nu); return nu[s], d[s], U[:, s]
def freqs_only(h, m, X):
    q = rigid(X, m); P = np.eye(3*n)-q@q.T
    w, U = np.linalg.eigh(P@mw(h, m)@P); o = np.argsort(np.abs(w))[6:]; w = w[o]; U = U[:, o]
    nu = np.sign(w)*np.sqrt(np.abs(w))*FREQ; s = np.argsort(nu); return nu[s], U[:, s]
def exc_h(X, charge=0):
    txt = "".join(f"{z} {x:.17g} {y:.17g} {w:.17g}\n" for z, (x, y, w) in zip(Z, X))
    o = json.loads(subprocess.run([probe, "pbe", str(charge), "2", "1"], input=txt, text=True, capture_output=True, check=True).stdout)
    h = np.array(o["hessian"]).reshape(3*n, 3*n); return 0.5*(h+h.T), np.array(o["gradient"])
def pr_h(X):
    d = tempfile.mkdtemp()
    open(os.path.join(d, "m.xyz"), "w").write(f"{n}\n\n" + "".join(f"{z} {x*B2A:.17g} {y*B2A:.17g} {w*B2A:.17g}\n" for z, (x, y, w) in zip(Z, X)))
    subprocess.run([pr410, "m.xyz", "--func", "pbe", "--hessian", "--json", "o.json", "--noedisp"], cwd=d, check=True, capture_output=True)
    h = np.array(json.load(open(os.path.join(d, "o.json")))["hessian"]).reshape(3*n, 3*n); return 0.5*(h+h.T)
def fd431(X):
    from dftd4.interface import DampingParam, DispersionModel
    def g(Y): return np.array(DispersionModel(np.array(Z), Y).get_dispersion(DampingParam(method="pbe"), grad=True)["gradient"]).ravel()
    def fd(hh):
        H = np.zeros((3*n, 3*n))
        for i in range(3*n):
            Yp = X.copy(); Yp[i//3, i%3] += hh; Ym = X.copy(); Ym[i//3, i%3] -= hh; H[:, i] = (g(Yp)-g(Ym))/(2*hh)
        return H
    H = (4*fd(5e-4)-fd(1e-3))/3; return 0.5*(H+H.T)
res = {}
# ---- B: PBE-D4/6-31G stationary point
from pyscf.geomopt.geometric_solver import optimize
import dftd4.pyscf as disp
mol = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z, X0)], basis=BASIS, unit="Bohr", verbose=0, max_memory=12000)
mf = dft.RKS(mol); mf.xc = "pbe"; mf.grids.level = 3; mf.conv_tol = 1e-11
mf = disp.energy(mf)
conv = dict(convergence_energy=1e-8, convergence_grms=1e-6, convergence_gmax=3e-6, convergence_drms=1e-5, convergence_dmax=3e-5)
mol_eq = optimize(mf, **conv)
X1 = mol_eq.atom_coords(unit="Bohr")
mf1 = dft.RKS(mol_eq); mf1.xc = "pbe"; mf1.grids.level = 3; mf1.conv_tol = 1e-12; mf1 = disp.energy(mf1); mf1.kernel()
gmax = float(np.abs(mf1.nuc_grad_method().kernel()).max())
hd1, m1 = pbe_hessian(X1, 3)
hfix1, gexc = exc_h(X1); hpr1 = pr_h(X1); hfd1 = fd431(X1)
nuB, dB, UB = analyse(hd1, hfix1, m1, X1); _, dBp, _ = analyse(hd1, hpr1, m1, X1); _, dBf, _ = analyse(hd1, hfd1, m1, X1)
nu_pbe, U_pbe = freqs_only(hd1, m1, X1)
# exact shift: match PBE-only modes to PBE+D4 modes by maximum overlap
ov = np.abs(UB.T@U_pbe); match = ov.argmax(1); exact = nuB - nu_pbe[match]
heavy=[i for i,z in enumerate(Z) if z>1]; roo = float(np.linalg.norm(X1[heavy[0]]-X1[heavy[1]])*B2A)
res["B_stationary"] = dict(geometry_bohr=X1.tolist(), max_gradient_total=gmax, R_OO_angstrom=roo, freq=nuB.tolist(),
    shift_first_order_excgrid_fixed=dB.tolist(), shift_first_order_pr410=dBp.tolist(), shift_first_order_dftd4_431_fd=dBf.tolist(),
    shift_exact_excgrid_fixed=exact.tolist(), min_overlap=float(ov.max(1).min()),
    max_fixed_minus_pr410=float(np.abs(dB-dBp).max()), max_fixed_minus_fd431=float(np.abs(dB-dBf).max()),
    n_imaginary=int((nuB < 0).sum()))
print("B: R(OO) %.4f A, max grad %.1e, imaginary %d, max|fixed-PR410| %.2e, max|fixed-FD431| %.2e, min overlap %.3f" % (roo, gmax, res["B_stationary"]["n_imaginary"], res["B_stationary"]["max_fixed_minus_pr410"], res["B_stationary"]["max_fixed_minus_fd431"], res["B_stationary"]["min_overlap"]))
for a, b, c, d_, e in zip(nuB, dB, dBp, dBf, exact): print(f"  {a:9.2f} first-order {b:+.4f} pr410 {c:+.4f} fd431 {d_:+.4f} exact {e:+.4f}")
json.dump(res, open(out, "w"), indent=1)
