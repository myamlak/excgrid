#!/usr/bin/env python3
"""Point checks for the r2SCAN and SCAN kernels against Libxc 7.0.0 (via pyscf).

Samples a deterministic 10^4-point grid over (rho, gradient, alpha) including
zero gradient, one spin empty, alpha -> 0, alpha = 1 +- 1e-6 and
alpha = 2.5 +- 1e-9, evaluates the six registry entries through the kernel
probe and the same Libxc components through pyscf.dft.libxc.eval_xc, and
compares energy density and all seven first derivatives.

Libxc is an oracle only: never linked into the library and never vendored.
pyscf publishes no Windows wheels, so only the linux CI leg runs this.

Run from the tree root:

    wsl -e python3 tools/verify_scan.py --probe build/excgrid-kernel-probe

A red is the finding: never widen a tolerance to make this green.
"""

import argparse
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pyscf
from pyscf.dft import libxc as pyscf_libxc

from oracle_citations import print_oracle_citations

ROOT = Path(__file__).resolve().parent.parent

COMPONENTS = [
    ("r2scan_x", ["mgga_x_r2scan"]),
    ("r2scan_c", ["mgga_c_r2scan"]),
    ("r2scan", ["mgga_x_r2scan", "mgga_c_r2scan"]),
    ("scan_x", ["mgga_x_scan"]),
    ("scan_c", ["mgga_c_scan"]),
    ("scan", ["mgga_x_scan", "mgga_c_scan"]),
]

TOL_EXC = 1e-12
TOL_V = 1e-10


def tau_uniform(rho: float) -> float:
    return 0.3 * (6.0 * math.pi * math.pi) ** (2.0 / 3.0) * rho ** (5.0 / 3.0)


def tau_from_alpha(rho: float, sigma: float, alpha: float) -> float:
    return sigma / (8.0 * rho) + alpha * tau_uniform(rho)


def sample_points():
    """A deterministic mix of structured exact-condition points and generic points."""
    rng = np.random.default_rng(20261221)
    points = []

    def add(rho_a, rho_b, g_ax, g_ay, g_bx, g_by, tau_a, tau_b):
        points.append((rho_a, rho_b, g_ax, g_ay, g_bx, g_by, tau_a, tau_b))

    # Exchange/correlation alpha targets on density pairs.  The gradient
    # vectors are collinear in proportion to the densities, so tau_W_total is
    # the sum of the spin tau_W values.
    targets = [0.0, 1e-12, 1e-6, 0.25, 0.5, 1.0 - 1e-6, 1.0 + 1e-6, 2.5 - 1e-9,
               2.5 + 1e-9, 3.0, 10.0]
    for rho_a, rho_b in [(0.7, 0.3), (0.4, 0.4), (1.3, 0.9), (0.01, 0.002), (3.0, 0.05)]:
        for grad in [0.0, 1e-18, 0.02, 0.5, 4.0]:
            g_ax = grad * rho_a
            g_bx = grad * rho_b
            s_aa = g_ax * g_ax
            s_bb = g_bx * g_bx
            for alpha in targets:
                add(rho_a, rho_b, g_ax, 0.0, g_bx, 0.0,
                    tau_from_alpha(rho_a, s_aa, alpha),
                    tau_from_alpha(rho_b, s_bb, alpha))
                # Correlation alpha target: extra kinetic energy split onto the
                # alpha spin; both spin tau stay at or above tau_W.
                tau_total_target = (s_aa + 2.0 * g_ax * g_bx + s_bb) / (8.0 * (rho_a + rho_b))
                tau_unif_total = tau_uniform(rho_a) + tau_uniform(rho_b)
                extra = alpha * (tau_unif_total + 0.001 * tau_total_target)
                add(rho_a, rho_b, g_ax, 0.0, g_bx, 0.0,
                    s_aa / (8.0 * rho_a) + extra, s_bb / (8.0 * rho_b))
        # One spin empty.
        for grad in [0.0, 0.3]:
            s_aa = (grad * rho_a) ** 2
            for alpha in targets:
                add(rho_a, 0.0, grad * rho_a, 0.0, 0.0, 0.0,
                    tau_from_alpha(rho_a, s_aa, alpha), 0.0)

    # Generic points: log-uniform densities and gradients with an arbitrary
    # angle between the two spin gradients, and nonnegative spin alphas.
    spin_factor = 2.0 * (6.0 * math.pi * math.pi) ** (1.0 / 3.0)
    while len(points) < 10000:
        rho_a = 10.0 ** rng.uniform(-2.0, 1.0)
        rho_b = 10.0 ** rng.uniform(-2.0, 1.0)
        s_a = 10.0 ** rng.uniform(-2.0, 0.6)
        s_b = 10.0 ** rng.uniform(-2.0, 0.6)
        g_ax = s_a * spin_factor * rho_a ** (4.0 / 3.0)
        g_b = s_b * spin_factor * rho_b ** (4.0 / 3.0)
        theta = rng.uniform(0.0, 2.0 * math.pi)
        g_bx = g_b * math.cos(theta)
        g_by = g_b * math.sin(theta)
        alpha_a = 10.0 ** rng.uniform(-6.0, 0.8)
        alpha_b = 10.0 ** rng.uniform(-6.0, 0.8)
        tau_a = tau_from_alpha(rho_a, g_ax * g_ax, alpha_a)
        tau_b = tau_from_alpha(rho_b, g_b * g_b, alpha_b)
        add(rho_a, rho_b, g_ax, 0.0, g_bx, g_by, tau_a, tau_b)

    return points


def sigma_triple(point):
    rho_a, rho_b, g_ax, g_ay, g_bx, g_by, _, _ = point
    s_aa = g_ax * g_ax + g_ay * g_ay
    s_ab = g_ax * g_bx + g_ay * g_by
    s_bb = g_bx * g_bx + g_by * g_by
    return s_aa, s_ab, s_bb


def libxc_reference(points):
    """All point reference vectors from one vectorised call per unique Libxc id."""
    n = len(points)
    rho = np.zeros((2, 6, n))
    for index, point in enumerate(points):
        rho_a, rho_b, g_ax, g_ay, g_bx, g_by, tau_a, tau_b = point
        rho[0, :, index] = [rho_a, g_ax, g_ay, 0.0, 0.0, tau_a]
        rho[1, :, index] = [rho_b, g_bx, g_by, 0.0, 0.0, tau_b]
    rho_total = rho[0, 0, :] + rho[1, 0, :]
    values = {}
    for code in ("mgga_x_r2scan", "mgga_c_r2scan", "mgga_x_scan", "mgga_c_scan"):
        exc, vxc, _, _ = pyscf_libxc.eval_xc(code, rho, spin=1, deriv=1)
        values[code] = np.column_stack([
            np.asarray(exc) * rho_total,
            vxc[0][:, 0], vxc[0][:, 1],
            vxc[1][:, 0], vxc[1][:, 1], vxc[1][:, 2],
            vxc[3][:, 0], vxc[3][:, 1],
        ])
    references = {}
    for name, codes in COMPONENTS:
        total = np.zeros((n, 8))
        for code in codes:
            total += values[code]
        references[name] = total
    return references


def parse_value(text: str) -> float:
    if "nan" in text.lower():
        return math.nan
    return float(text)


def run_probe(probe, name, points):
    payload = []
    for point in points:
        s_aa, s_ab, s_bb = sigma_triple(point)
        payload.append(" ".join([name] + [f"{v:.17g}" for v in
                                          (point[0], point[1], s_aa, s_ab, s_bb,
                                           point[6], point[7])]))
    completed = subprocess.run([str(probe)], input="\n".join(payload) + "\n",
                               capture_output=True, text=True, check=True)
    rows = [[parse_value(v) for v in line.split()] for line in completed.stdout.splitlines()]
    if len(rows) != len(points):
        raise RuntimeError(f"{name}: probe returned {len(rows)} rows for {len(points)} points")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", default=str(ROOT / "build" / "excgrid-kernel-probe"))
    args = parser.parse_args()
    probe = Path(args.probe)
    if not probe.exists():
        print(f"probe binary not found: {probe} (build the excgrid-kernel-probe target first)")
        return 1

    print_oracle_citations()
    points = sample_points()
    print(f"checking {len(points)} points against Libxc {pyscf_libxc.__version__} "
          f"(pyscf {pyscf.__version__})")
    references = libxc_reference(points)
    # Libxc's driver clamps an individual spin density and tau to its own
    # thresholds, which changes the spin-edge derivatives; a one-spin-empty
    # point is therefore a finiteness check here, not an oracle match.
    oracle = [point[0] > 0.0 and point[1] > 0.0 for point in points]
    failures = 0
    for name, _ in COMPONENTS:
        rows = run_probe(probe, name, points)
        reference = references[name]
        worst = 0.0
        bad = 0
        finite_only = 0
        for index, got in enumerate(rows):
            if not oracle[index]:
                finite_only += 1
                if not all(math.isfinite(value) for value in got):
                    print(f"  {name} point {index}: non-finite {got}")
                    failures += 1
                    bad += 1
                continue
            ref = reference[index]
            for slot in range(8):
                if not math.isfinite(got[slot]):
                    print(f"  {name} point {index} slot {slot}: non-finite {got[slot]}")
                    failures += 1
                    bad += 1
                    break
                tolerance = (TOL_EXC if slot == 0 else TOL_V) * max(1.0, abs(ref[slot]))
                error = abs(got[slot] - ref[slot])
                scale = max(1.0, abs(ref[slot]))
                worst = max(worst, error / scale)
                if error > tolerance:
                    if bad < 3:
                        print(f"  {name} point {index} slot {slot}: got {got[slot]:.16g} "
                              f"libxc {ref[slot]:.16g} error {error:.3e}")
                    failures += 1
                    bad += 1
                    break
        print(f"{name}: worst relative deviation {worst:.3e}, failures {bad}, "
              f"one-spin-empty finite checks {finite_only}")

    if failures:
        print(f"scan verification FAILED: {failures} point failure(s)")
        return 1
    print("scan verification passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
