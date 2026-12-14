"""Methane dimer: PBE/def2-TZVP stationary point WITHOUT D4, started from the PBE-D4 minimum,
harmonic frequencies, and the total D4 effect relative to the PBE-D4 frequencies in
frequency_methane_dimer_def2tzvp.json (modes paired in frequency order)."""
import json, sys, numpy as np
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize
bjson, out = sys.argv[1:3]
lib.num_threads(4)
FREQ = 5140.51; B2A = 0.52917721090380
b = json.load(open(bjson))["B_stationary"]
Z = [6, 1, 1, 1, 1, 6, 1, 1, 1, 1]
X0 = np.array(b["geometry_bohr"]); n = len(Z)
mol = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z, X0)], basis="def2-tzvp", unit="Bohr", verbose=0, max_memory=12000)
mf = dft.RKS(mol); mf.xc = "pbe"; mf.grids.level = 3; mf.conv_tol = 1e-11
m1 = optimize(mf, maxsteps=300, convergence_energy=1e-8, convergence_grms=1e-6, convergence_gmax=3e-6,
              convergence_drms=1e-5, convergence_dmax=3e-5)
X = m1.atom_coords(unit="Bohr")
mf = dft.RKS(m1); mf.xc = "pbe"; mf.grids.level = 3; mf.conv_tol = 1e-12; mf.kernel()
e_dimer = mf.e_tot
g = float(np.abs(mf.nuc_grad_method().kernel()).max())
h = np.array(mf.Hessian().kernel()).transpose(0, 2, 1, 3).reshape(3*n, 3*n); h = 0.5*(h+h.T)
m = np.array(m1.atom_mass_list(isotope_avg=True)); mm = np.repeat(m, 3); hm = h/np.sqrt(np.outer(mm, mm))
com = (m[:, None]*X).sum(0)/m.sum(); rel = X-com; v = []
for k in range(3): t = np.zeros((n, 3)); t[:, k] = 1; v.append(t.ravel())
for k in range(3): e = np.zeros(3); e[k] = 1; v.append(np.cross(e, rel).ravel())
q, _ = np.linalg.qr(np.array(v).T*np.sqrt(mm)[:, None]); P = np.eye(3*n)-q@q.T
w = np.linalg.eigvalsh(P@hm@P); w = w[np.argsort(np.abs(w))[6:]]; nu = np.sort(np.sign(w)*np.sqrt(np.abs(w))*FREQ)
nud4 = np.array(b["freq"])
rcc = float(np.linalg.norm(X[0]-X[5])*B2A)
# monomer energy for the PBE binding energy at this geometry
mono = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z[:5], X[:5])], basis="def2-tzvp", unit="Bohr", verbose=0)
mfm = dft.RKS(mono); mfm.xc = "pbe"; mfm.grids.level = 3; mfm.conv_tol = 1e-12; e_mono = mfm.kernel()
mono2 = gto.M(atom=[(z, tuple(x)) for z, x in zip(Z[5:], X[5:])], basis="def2-tzvp", unit="Bohr", verbose=0)
mfm2 = dft.RKS(mono2); mfm2.xc = "pbe"; mfm2.grids.level = 3; mfm2.conv_tol = 1e-12; e_mono2 = mfm2.kernel()
de = (e_dimer - e_mono - e_mono2) * 627.509474
print("PBE-only R(CC) %.4f A, max grad %.1e, binding (no CP) %.3f kcal/mol" % (rcc, g, de))
for a, c in zip(nu, nud4): print(f"  PBE {a:9.2f}  PBE-D4 {c:9.2f}  total D4 effect {c-a:+8.2f}")
json.dump(dict(basis="def2-TZVP", R_CC_angstrom=rcc, max_gradient=g, binding_kcal_no_cp=de,
               geometry_bohr=X.tolist(), freq_pbe=nu.tolist(), freq_pbe_d4=nud4.tolist(),
               total_d4_effect=(nud4-nu).tolist()), open(out, "w"), indent=1)
