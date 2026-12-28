#!/usr/bin/env python3
"""The CAM-B3LYP composition check and the wrong-split negative control.

Two oracle checks against Libxc (via pyscf), run on the linux side:

1. Composition: at six spin-polarised points, 0.35 gga_x_b88 + 0.46 gga_x_ityh
   (omega = 0.33) + 0.19 lda_c_vwn + 0.81 gga_c_lyp reproduces Libxc's
   hyb_gga_xc_cam_b3lyp (camb3lyp) energy density to rounding.
2. Negative control: a recipe with the short-range weight on the full-range
   B88 (0.81 gga_x_b88, no short-range term) must fail the first-tier oracle
   bar, 2e-6 relative on exc, by more than 100x.  This proves the oracle can
   tell the two apart, so a wrong split cannot pass the composition check.

Usage: wsl -e python3 tools/verify_rsh_controls.py
"""

import sys

import numpy as np
from pyscf.dft import libxc as pyscf_libxc

from oracle_citations import print_oracle_citations

BAR_EXC = 1e-11
CONTROL_FACTOR = 100.0

POINTS = [
    (0.31, 0.29, 0.07, 0.05, 0.06),
    (0.65, 0.15, 0.09, 0.02, 0.06),
    (0.09, 0.09, 0.45, 0.15, 0.35),
    (1.7, 0.25, 0.8, 0.15, 0.55),
    (0.02, 0.018, 2.5, 0.6, 1.9),
    (3.2, 0.7, 9.0, 2.0, 5.5),
]


def gradient(s_aa, s_ab, s_bb):
    g_ax = np.sqrt(s_aa)
    g_bx = s_ab / g_ax if g_ax > 0.0 else np.sqrt(s_bb)
    g_by = np.sqrt(max(0.0, s_bb - g_bx * g_bx))
    return (g_ax, 0.0, 0.0), (g_bx, g_by, 0.0)


def energy_density(libxc_name, point, omega=None):
    rho_a, rho_b, s_aa, s_ab, s_bb = point
    if pyscf_libxc.xc_type(libxc_name) == "LDA":
        rho = np.array([[rho_a], [rho_b]], dtype=float).reshape(2, 1, 1)
    else:
        ga, gb = gradient(s_aa, s_ab, s_bb)
        rho = np.array([[rho_a, *ga], [rho_b, *gb]], dtype=float).reshape(2, 4, 1)
    exc = pyscf_libxc.eval_xc(libxc_name, rho, spin=1, deriv=1, omega=omega)[0]
    return float(exc[0]) * (rho_a + rho_b)


def main():
    print_oracle_citations()
    worst_composition = 0.0
    worst_control = 0.0

    for point in POINTS:
        target = energy_density("camb3lyp", point)
        composition = (
            0.35 * energy_density("gga_x_b88", point)
            + 0.46 * energy_density("gga_x_ityh", point, omega=0.33)
            + 0.19 * energy_density("lda_c_vwn", point)
            + 0.81 * energy_density("gga_c_lyp", point))
        wrong_split = (
            0.81 * energy_density("gga_x_b88", point)
            + 0.19 * energy_density("lda_c_vwn", point)
            + 0.81 * energy_density("gga_c_lyp", point))

        composition_error = abs(composition - target) / abs(target)
        control_error = abs(wrong_split - target) / abs(target)
        worst_composition = max(worst_composition, composition_error)
        worst_control = max(worst_control, control_error)

    failures = 0
    print(f"composition vs Libxc camb3lyp: worst relative {worst_composition:.2e} "
          f"(bar {BAR_EXC:.0e})")
    if worst_composition > BAR_EXC:
        print("composition check FAILED")
        failures += 1
    print(f"wrong-split control (0.81 full-range B88): worst relative {worst_control:.2e} "
          f"(must exceed {CONTROL_FACTOR * BAR_EXC:.0e})")
    if worst_control <= CONTROL_FACTOR * BAR_EXC:
        print("wrong-split control did NOT fail the bar - oracle insensitive")
        failures += 1
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
