"""Counterpoise-corrected PBE/def2-TZVP binding of the methane dimer at the PBE-only minimum."""
import json, sys, numpy as np
from pyscf import gto, dft, lib
lib.num_threads(4)
X = np.array(json.load(open(sys.argv[1]))["geometry_bohr"]); Z = [6, 1, 1, 1, 1, 6, 1, 1, 1, 1]
def e(ghost):
    atoms = [(("ghost-" if i in ghost else "") + ("C" if z == 6 else "H"), tuple(x)) for i, (z, x) in enumerate(zip(Z, X))]
    mol = gto.M(atom=atoms, basis="def2-tzvp", unit="Bohr", verbose=0)
    mf = dft.RKS(mol); mf.xc = "pbe"; mf.grids.level = 3; mf.conv_tol = 1e-12; return mf.kernel()
ed = e(set()); ea = e(set(range(5, 10))); eb = e(set(range(5)))
print(json.dumps(dict(binding_cp_kcal=(ed - ea - eb) * 627.509474)))
