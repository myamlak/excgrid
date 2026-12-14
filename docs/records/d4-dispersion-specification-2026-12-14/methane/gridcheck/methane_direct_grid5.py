"""Direct D4 shift of the methane-dimer intermolecular modes with the PBE Hessian at grid level 3 and 5
(exact: frequencies of H_PBE + H_D4 minus those of H_PBE, paired by mode overlap)."""
import json, os, sys, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "methane_grid_check.py")).read().split("res = {}")[0].replace("d4json, pbejson, probe, out = sys.argv[1:5]", "d4json, pbejson, probe, out = sys.argv[1:5]"))
h4 = d4_h(XD); res = {}
for lev in (3, 5):
    hd, m = pbe_h(XD, lev)
    nu1, U1 = modes(hd + h4, m, XD); nu0, U0 = modes(hd, m, XD)
    ov = np.abs(U1[:, :6].T @ U0[:, :6]); pair = ov.argmax(1)
    sh = nu1[:6] - nu0[pair]
    res[f"grid{lev}"] = dict(freq=nu1[:6].tolist(), exact_shift=sh.tolist(), min_overlap=float(ov.max(1).min()))
    print(f"grid {lev}: nu", np.round(nu1[:6], 2), " exact direct shift", np.round(sh, 2), " min overlap %.2f" % ov.max(1).min())
json.dump(res, open(out, "w"), indent=1)
