#!/usr/bin/env python3
"""Independent verifier for the spin-polarised interval-tier remainder API.

The verifier drives tools/xc_spin_remainder_probe.cpp and compares its
certified lower bounds with an independent high-order path integral built from
the published spin-resolved LDA/PBE formulae.  It samples actual spin-density
and spin-gradient directions, retaining the geometric coupling
x = g . (h_A + h_B), y = ||h_A + h_B||^2, rather than only an independent
scalar box.  It also checks spin-swap bit identity, the structural one-spin
branch, named spin-edge refusals, and the deliberately broken controls.

Run from the tree root:

    python tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe
    python tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe \
        --rows all --samples 64 --functional all
    python tools/verify_xc_spin_remainder.py --probe build/excgrid-xc-spin-remainder-probe \
        --rows pyscf          # optional PySCF/Libxc numeric oracle

Rows: point (spin swap and fixture containment), v1 (geometric path integral),
levels (1/2/4/8 segments), refusals (point and remainder spin edges and the
one-spin branch), controls (deliberately broken controls), pyscf (optional).
--functional all runs pbe_c, vwn5, vwn3, pw92, slater, svwn and spw92.
"""

import argparse
import math
import random
import subprocess
import sys

import numpy as np


# ---------------------------------------------------------------- independent formula
# A small forward-mode second-order automatic-differentiation number supplies the
# three-variable gradient and Hessian of the published spin-resolved formulas
# without using the C++ interval or Taylor code.
class AD:
    __slots__ = ("v", "g", "h")

    def __init__(self, value, grad=None, hess=None):
        self.v = float(value)
        self.g = [0.0, 0.0, 0.0] if grad is None else grad
        self.h = [[0.0] * 3 for _ in range(3)] if hess is None else hess

    @staticmethod
    def constant(value):
        return AD(float(value))

    @staticmethod
    def variable(value, index):
        out = AD(value)
        out.g[index] = 1.0
        return out

    def __add__(self, other):
        o = other if isinstance(other, AD) else AD.constant(other)
        return AD(self.v + o.v,
                  [self.g[i] + o.g[i] for i in range(3)],
                  [[self.h[i][j] + o.h[i][j] for j in range(3)] for i in range(3)])

    __radd__ = __add__

    def __neg__(self):
        return AD(-self.v, [-g for g in self.g],
                  [[-self.h[i][j] for j in range(3)] for i in range(3)])

    def __sub__(self, other):
        o = other if isinstance(other, AD) else AD.constant(other)
        return AD(self.v - o.v,
                  [self.g[i] - o.g[i] for i in range(3)],
                  [[self.h[i][j] - o.h[i][j] for j in range(3)] for i in range(3)])

    def __rsub__(self, other):
        return AD.constant(other) - self

    def __mul__(self, other):
        o = other if isinstance(other, AD) else AD.constant(other)
        grad = [self.v * o.g[i] + o.v * self.g[i] for i in range(3)]
        hess = [[self.v * o.h[i][j] + o.v * self.h[i][j]
                 + self.g[i] * o.g[j] + o.g[i] * self.g[j]
                 for j in range(3)] for i in range(3)]
        return AD(self.v * o.v, grad, hess)

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = other if isinstance(other, AD) else AD.constant(other)
        return self * _inv(o)

    def __rtruediv__(self, other):
        return AD.constant(other) * _inv(self)


def _inv(x):
    v = x.v
    f1 = -1.0 / (v * v)
    f2 = 2.0 / (v * v * v)
    return _compose(x, 1.0 / v, f1, f2)


def _compose(x, value, f1, f2):
    return AD(value,
              [f1 * x.g[i] for i in range(3)],
              [[f1 * x.h[i][j] + f2 * x.g[i] * x.g[j]
                for j in range(3)] for i in range(3)])


def _log1p(x):
    f = math.log1p(x.v)
    d = 1.0 + x.v
    return _compose(x, f, 1.0 / d, -1.0 / (d * d))


def _log(x):
    return _compose(x, math.log(x.v), 1.0 / x.v, -1.0 / (x.v * x.v))


def _exp(x):
    f = math.exp(x.v)
    return _compose(x, f, f, f)


def _expm1(x):
    e = math.exp(x.v)
    return _compose(x, math.expm1(x.v), e, e)


def _sqrt(x):
    f = math.sqrt(x.v)
    return _compose(x, f, 0.5 / f, -0.25 / (x.v * f))


def _atan(x):
    d = 1.0 + x.v * x.v
    return _compose(x, math.atan(x.v), 1.0 / d, -2.0 * x.v / (d * d))


def _power(x, exponent):
    v = x.v
    f0 = v ** exponent
    f1 = exponent * (v ** (exponent - 1.0))
    f2 = exponent * (exponent - 1.0) * (v ** (exponent - 2.0))
    return _compose(x, f0, f1, f2)


PI = math.pi
TINY = 1e-16
C_SPIN = 1.0 - 1e-16
D_SPIN = 2.0 ** (1.0 / 3.0) - 1.0
D2 = 4.0 / (9.0 * D_SPIN)
BETA = 0.06672455060314922
GAMMA_P = (1.0 - math.log(2.0)) / (PI * PI)


def _vwn_e(atomic, x0, b, c, x):
    xx = x * x + b * x + c
    q = math.sqrt(4.0 * c - b * b)
    eta = _atan(q / (2.0 * x + b)) / q
    x0term = (_log((x - x0) * (x - x0) / xx) + 2.0 * (b + 2.0 * x0) * eta) / (
        x0 * x0 + b * x0 + c)
    return atomic * (_log(x * x / xx) + 2.0 * b * eta - b * x0 * x0term)


def _pw92_gc(atomic, a1, b1, b2, b3, b4, r):
    root = _sqrt(r)
    denom = 2.0 * atomic * (b1 * root + b2 * r + b3 * r * root + b4 * r * r)
    return -2.0 * atomic * (1.0 + a1 * r) * _log1p(1.0 / denom)


def spin_energy_ad(functional, rhoA, rhoB, gamma, broken=None):
    a = AD.variable(rhoA, 0)
    b = AD.variable(rhoB, 1)
    g = AD.variable(gamma, 2)
    rho = a + b
    if broken == "half_fraction":
        uA = a / rho
        uB = b / rho
    else:
        uA = 2.0 * a / rho
        uB = 2.0 * b / rho
    z = (uA - uB) / 2.0
    q_plus = (1.0 - C_SPIN) + C_SPIN * uA
    q_minus = (1.0 - C_SPIN) + C_SPIN * uB
    fz = (_power(q_plus, 4.0 / 3.0) + _power(q_minus, 4.0 / 3.0) - 2.0) / (2.0 * D_SPIN)
    phi = (_power(q_plus, 2.0 / 3.0) + _power(q_minus, 2.0 / 3.0)) / 2.0
    one_minus_z4 = uB * (1.0 + z) * (1.0 + z * z)
    rs = _power(3.0 / (4.0 * PI * rho), 1.0 / 3.0)
    xrs = _sqrt(rs)
    cx_spin = 0.75 * (6.0 / PI) ** (1.0 / 3.0)
    slater = -cx_spin * (_power(a, 4.0 / 3.0) + _power(b, 4.0 / 3.0))
    if functional == "slater":
        return slater
    if functional in ("vwn5", "svwn"):
        ac = _vwn_e(-1.0 / (6.0 * PI * PI), -0.0047584, 1.13107, 13.0045, xrs)
        ecp = _vwn_e(0.0310907, -0.10498, 3.72744, 12.9352, xrs)
        ecf = _vwn_e(0.01554535, -0.325, 7.06042, 18.0578, xrs)
        value = rho * (ecp + fz * ((ac / D2) * one_minus_z4 + (ecf - ecp) * z * z * z * z))
        return slater + value if functional == "svwn" else value
    if functional == "vwn3":
        ecp = _vwn_e(0.0310907, -0.409286, 13.072, 42.7198, xrs)
        ecf = _vwn_e(0.01554535, -0.743294, 20.1231, 101.578, xrs)
        return rho * (ecp + (ecf - ecp) * fz)
    if functional in ("pw92", "spw92"):
        ac = _pw92_gc(0.016887, 0.11125, 10.357, 3.6231, 0.88026, 0.49671, rs)
        ecp = _pw92_gc(0.031091, 0.2137, 7.5957, 3.5876, 1.6382, 0.49294, rs)
        ecf = _pw92_gc(0.015545, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517, rs)
        value = rho * (ecp - ac * fz * one_minus_z4 / D2
                       + (ecf - ecp) * fz * z * z * z * z)
        return slater + value if functional == "spw92" else value
    if functional == "pbe_c":
        ac = _pw92_gc(0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671, rs)
        ecp = _pw92_gc(0.0310907, 0.2137, 7.5957, 3.5876, 1.6382, 0.49294, rs)
        ecf = _pw92_gc(0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517, rs)
        eps = ecp - ac * fz * one_minus_z4 / D2 + (ecf - ecp) * fz * z * z * z * z
        kf = _power(3.0 * PI * PI * rho, 1.0 / 3.0)
        ks = 2.0 * _sqrt(kf / PI)
        t2_denom = (ks * rho + TINY) if broken == "t2_no_phi" else (phi * ks * rho + TINY)
        t2 = g / (4.0 * t2_denom * t2_denom)
        q = -eps / (GAMMA_P * _power(phi, 3.0))
        bb = _expm1(q)
        xx = (BETA / GAMMA_P) * t2
        dd = bb * bb + bb * xx + xx * xx
        logarg = -_power(bb, 3.0) / (dd * (1.0 + bb))
        factor = GAMMA_P if broken == "no_phi3" else GAMMA_P * _power(phi, 3.0)
        return rho * factor * _log1p(logarg)
    raise ValueError(f"unsupported independent functional {functional}")


# 16-point Gauss-Legendre on [0, 1].
_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)
_GL_T = 0.5 * (_GL_X + 1.0)
_GL_W = 0.5 * _GL_W


def _h_second(functional, rhoA, rhoB, gamma0, rA, rB, x, y, t):
    energy = spin_energy_ad(functional, rhoA + t * rA, rhoB + t * rB,
                            gamma0 + 2.0 * t * x + t * t * y)
    tangent = [rA, rB, 2.0 * x + 2.0 * t * y]
    value = 0.0
    for i in range(3):
        for j in range(3):
            value += tangent[i] * energy.h[i][j] * tangent[j]
    value += energy.g[2] * (2.0 * y)
    return float(value)


def exact_r3(functional, point, direction, vectors):
    """Exact R3 by Gauss-Legendre of the independent Hessian along the path."""
    rhoA, rhoB, gamma0 = point
    rA, rB = direction
    g_total, hA, hB = vectors
    h_total = [hA[i] + hB[i] for i in range(3)]
    x = sum(g_total[i] * h_total[i] for i in range(3))
    y = sum(h_total[i] * h_total[i] for i in range(3))
    h0 = _h_second(functional, rhoA, rhoB, gamma0, rA, rB, x, y, 0.0)
    total = 0.0
    for tg, wg in zip(_GL_T, _GL_W):
        ht = _h_second(functional, rhoA, rhoB, gamma0, rA, rB, x, y, float(tg))
        total += float(wg) * (1.0 - float(tg)) * (ht - h0)
    return total


def run_probe(probe, args, lines):
    proc = subprocess.run(
        [probe, *args], input="\n".join(lines) + "\n", text=True,
        capture_output=True, check=True)
    if proc.stderr:
        print(proc.stderr, file=sys.stderr)
    return proc.stdout.strip().splitlines()


def parse_remainder(lines):
    out = []
    for line in lines:
        parts = line.split()
        if parts and parts[0] == "ERROR":
            out.append(("ERROR", int(parts[1]), " ".join(parts[2:])))
        else:
            out.append((float(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]),
                        " ".join(parts[4:])))
    return out


def parse_point(lines):
    out = []
    for line in lines:
        parts = line.split()
        if parts and parts[0] == "ERROR":
            out.append(("ERROR", int(parts[1]), " ".join(parts[2:])))
        else:
            branch = int(parts[0])
            values = [(float(parts[1 + 2 * i]), float(parts[2 + 2 * i]))
                      for i in range((len(parts) - 1) // 2)]
            out.append((branch, values))
    return out


def sample_cases(count, seed):
    rng = random.Random(seed)
    cases = []
    for _ in range(count):
        total = 10 ** rng.uniform(math.log10(0.2), math.log10(2.0))
        frac_a = rng.uniform(0.52, 0.98)
        rhoA = total * frac_a
        rhoB = total * (1.0 - frac_a)
        g_mag = 10 ** rng.uniform(math.log10(0.05), math.log10(1.5))
        gA = np.array([rng.uniform(-1, 1) for _ in range(3)])
        gA = gA / np.linalg.norm(gA) * g_mag
        gB = np.array([rng.uniform(-1, 1) for _ in range(3)])
        gB = gB / np.linalg.norm(gB) * (g_mag * rng.uniform(0.1, 0.8))
        g_total = gA + gB
        gamma0 = float(np.dot(g_total, g_total))
        aAminus = rhoA * rng.uniform(0.005, 0.05)
        aAplus = rhoA * rng.uniform(0.005, 0.08)
        aBminus = rhoB * rng.uniform(0.005, 0.05)
        aBplus = rhoB * rng.uniform(0.005, 0.08)
        rA = rng.uniform(-aAminus, aAplus)
        rB = rng.uniform(-aBminus, aBplus)
        bA = g_mag * rng.uniform(0.01, 0.08)
        bB = g_mag * rng.uniform(0.01, 0.08)
        def draw_h(b):
            u = np.array([rng.uniform(-1, 1) for _ in range(3)])
            n = np.linalg.norm(u)
            if n == 0:
                return np.zeros(3)
            return u / n * (b * rng.uniform(0.0, 1.0))
        hA = draw_h(bA)
        hB = draw_h(bB)
        scale = 1e-2
        psiA = 0.2 * math.sqrt(rhoA)
        psiB = 0.2 * math.sqrt(rhoB)
        cases.append({
            "rhoA": rhoA, "rhoB": rhoB, "gamma0": gamma0,
            "aAminus": aAminus, "aAplus": aAplus, "aBminus": aBminus, "aBplus": aBplus,
            "bA": bA, "bB": bB, "gradNorm": math.sqrt(gamma0),
            "rA": rA, "rB": rB, "g_total": g_total, "hA": hA, "hB": hB,
            "scale": scale, "psiA": psiA, "psiB": psiB,
        })
    return cases


def remainder_line(c):
    return (
        f"{c['rhoA']:.17g} {c['rhoB']:.17g} {c['gamma0']:.17g} "
        f"{c['aAminus']:.17g} {c['aAplus']:.17g} {c['aBminus']:.17g} {c['aBplus']:.17g} "
        f"{c['bA']:.17g} {c['bB']:.17g} {c['gradNorm']:.17g} "
        f"1 1 {c['scale']:.17g} {c['psiA']:.17g} {c['psiB']:.17g}")


def check_v1(probe, count, seed, functional="pbe_c"):
    cases = sample_cases(count, seed)
    lines = [remainder_line(c) for c in cases]
    rows = parse_remainder(run_probe(probe, [functional, "6", "1e-14", "8", "8", "1", "4", "4"],
                                     lines))
    failures = 0
    worst_gap = -float("inf")
    for case, row in zip(cases, rows):
        if row[0] == "ERROR" or row[1] != 3 or row[2] != 0:
            print("v1 route failure:", row)
            failures += 1
            continue
        lower = row[0]
        r3 = exact_r3(functional, (case["rhoA"], case["rhoB"], case["gamma0"]),
                      (case["rA"], case["rB"]), (case["g_total"], case["hA"], case["hB"]))
        gap = lower - r3
        worst_gap = max(worst_gap, gap)
        if gap > 1e-11 * max(1.0, abs(r3)):
            print(f"v1 bound violated: lower={lower:.17g} R3={r3:.17g} gap={gap:.3g}")
            failures += 1
    print(f"v1 {functional}: {len(cases)} samples, failures={failures}, "
          f"max(lower - R3)={worst_gap:.3g}")
    return failures == 0


def point_line_sigma(rhoA, rhoB, sigmaAA, sigmaAB, sigmaBB, guard=(1, 1, 0.0, 0.0, 0.0)):
    return (f"{rhoA:.17g} {rhoB:.17g} {sigmaAA:.17g} {sigmaAB:.17g} {sigmaBB:.17g} "
            f"{guard[0]} {guard[1]} {guard[2]:.17g} {guard[3]:.17g} {guard[4]:.17g}")


def point_line(rhoA, rhoB, gamma, guard=(1, 1, 0.0, 0.0, 0.0)):
    # gamma encoded as the Gram matrix (sigmaAA, sigmaAB, sigmaBB) = (gamma, 0, 0).
    return point_line_sigma(rhoA, rhoB, gamma, 0.0, 0.0, guard)


def check_point_swap_and_fixtures(probe):
    failures = 0
    cases = [
        (0.6, 0.4, 0.5), (0.9, 0.1, 0.05), (0.5, 0.5, 0.25), (0.2, 0.7, 0.4),
    ]
    for rhoA, rhoB, gamma in cases:
        guard = (1, 1, 1e-2, 0.1 * math.sqrt(rhoA), 0.1 * math.sqrt(rhoB))
        swapped_guard = (guard[1], guard[0], guard[2], guard[4], guard[3])
        lines = [point_line_sigma(rhoA, rhoB, gamma, 0.0, 0.0, guard),
                 point_line_sigma(rhoB, rhoA, 0.0, 0.0, gamma, swapped_guard)]
        rows = parse_point(run_probe(probe, ["point", "pbe_c"], lines))
        if rows[0][0] == "ERROR" or rows[1][0] == "ERROR":
            print("point swap fixture error", rows)
            failures += 1
            continue
        b0, v0 = rows[0]
        b1, v1 = rows[1]
        # indices: e, vA, vB, vG, fAA, fAB, fBB, fAG, fBG, fGG
        mapping = [0, 2, 1, 3, 6, 5, 4, 8, 7, 9]
        if b0 != b1:
            print("point swap branch differs", b0, b1)
            failures += 1
        for idx, swap_idx in enumerate(mapping):
            if v0[idx] != v1[swap_idx]:
                print(f"point swap bit mismatch at {idx}: {v0[idx]} vs {v1[swap_idx]}")
                failures += 1
        # independent energy value containment
        value = spin_energy_ad("pbe_c", rhoA, rhoB, gamma).v
        if not (v0[0][0] <= value <= v0[0][1]):
            print(f"point energy enclosure misses independent value: {v0[0]} vs {value}")
            failures += 1
    print(f"point swap/fixtures: failures={failures}")
    return failures == 0


def check_point_refusals(probe):
    failures = 0
    # Structural one-spin branch: B empty.
    lines = [
        point_line(1.0, 0.0, 0.05, (1, 0, 0.0, 0.0, 0.0)),
        point_line_sigma(0.0, 1.0, 0.0, 0.0, 0.05, (0, 1, 0.0, 0.0, 0.0)),
        point_line(1.0, 0.0, 0.05, (1, 1, 0.0, 0.0, 0.0)),
        point_line(1.0 - 1e-16, 1e-16, 0.05, (1, 1, 1e-2, 1e-3, 1e-12)),
    ]
    rows = parse_point(run_probe(probe, ["point", "pbe_c"], lines))
    if rows[0][0] != 1 or rows[1][0] != 2:
        print("one-spin branch failure", rows[0][0], rows[1][0])
        failures += 1
    for row in (rows[0], rows[1]):
        if row[0] == "ERROR" or not all(math.isfinite(x) for pair in row[1] for x in pair):
            print("one-spin point not finite", row)
            failures += 1
    # Spin-swap of one-spin branches must swap the populated slot.
    if rows[0][0] != "ERROR" and rows[1][0] != "ERROR":
        if rows[0][1][1] != rows[1][1][2] or rows[0][1][0] != rows[1][1][0]:
            print("one-spin swap mismatch")
            failures += 1
    # ErrorCode values after kNumericalFailure = 6: kSpinEdgeA = 7, kSpinEdgeB = 8.
    if rows[2][0] != "ERROR" or rows[2][2] != "xc.remainder.spin-edge.B" or rows[2][1] != 8:
        print("nodal spin-edge B point refusal wrong", rows[2])
        failures += 1
    if rows[3][0] != 0:
        print("uB=1e-16 should remain two-spin", rows[3])
        failures += 1
    if rows[3][0] != "ERROR" and not all(math.isfinite(x) for pair in rows[3][1] for x in pair):
        print("uB=1e-16 point not finite", rows[3])
        failures += 1
    # Edge A and guard failures.
    edge_lines = [
        point_line(0.0, 1.0, 0.05, (1, 1, 0.0, 0.0, 0.0)),
        point_line(0.6, 0.4, 0.05, (1, 1, 1e3, 1.0, 0.0)),
        point_line(0.6, 0.4, 0.05, (1, 1, 1e2, 0.0, 1.0)),
    ]
    edge_rows = parse_point(run_probe(probe, ["point", "pbe_c"], edge_lines))
    expected = [("xc.remainder.spin-edge.A", 7),
                ("xc.remainder.spin-edge.A", 7),
                ("xc.remainder.spin-edge.B", 8)]
    for row, exp in zip(edge_rows, expected):
        if row[0] != "ERROR" or row[2] != exp[0] or row[1] != exp[1]:
            print("point edge refusal wrong", row, exp)
            failures += 1
    print(f"point refusals: failures={failures}")
    return failures == 0


def check_remainder_refusals(probe):
    failures = 0
    def line(rhoA, rhoB, gamma, aAminus, aAplus, aBminus, aBplus, bA, bB, grad,
             rankA=1, rankB=1, scale=0.0, psiA=0.0, psiB=0.0):
        return (f"{rhoA:.17g} {rhoB:.17g} {gamma:.17g} {aAminus:.17g} {aAplus:.17g} "
                f"{aBminus:.17g} {aBplus:.17g} {bA:.17g} {bB:.17g} {grad:.17g} "
                f"{rankA} {rankB} {scale:.17g} {psiA:.17g} {psiB:.17g}")
    lines = [
        line(0.6, 0.0, 0.5, 1e-3, 1e-3, 0.0, 0.0, 1e-3, 0.0, math.sqrt(0.5),
             1, 0, 0.0, 0.0, 0.0),  # structural empty B: one-spin route
        line(0.0, 0.6, 0.5, 0.0, 0.0, 1e-3, 1e-3, 0.0, 1e-3, math.sqrt(0.5),
             0, 1, 0.0, 0.0, 0.0),  # spin swap of the previous one
        line(0.6, 0.4, 0.5, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, math.sqrt(0.5),
             1, 1, 1e3, 1.0, 0.0),  # guard edge A
        line(0.6, 0.4, 0.5, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, math.sqrt(0.5),
             1, 1, 1e2, 0.0, 1.0),  # guard edge B
        line(0.6, 0.4, 0.5, 0.6, 0.1, 1e-3, 1e-3, 1e-3, 1e-3, math.sqrt(0.5)),  # box edge A
        line(0.6, 0.4, 0.5, 1e-3, 1e-3, 0.4, 0.1, 1e-3, 1e-3, math.sqrt(0.5)),  # box edge B
        # Base point passes the guard, but the path minimum rho_s - a_s^- fails.
        line(10.0, 1.0, 0.0, 9.5, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0,
             1, 1, 1.0, 1.0, 0.2),  # minimum edge A
        line(10.0, 1.0, 0.0, 0.001, 0.001, 0.8, 0.001, 0.001, 0.001, 0.0,
             1, 1, 1.0, 0.1, 0.6),  # minimum edge B
        line(1.0, 10.0, 0.0, 0.8, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0,
             1, 1, 1.0, 0.6, 0.1),  # swapped minimum edge A
        line(10.0, 0.0, 0.0, 9.5, 0.001, 0.0, 0.0, 0.001, 0.0, 0.0,
             1, 0, 1.0, 1.0, 0.0),  # one-spin A minimum edge
        line(0.0, 10.0, 0.0, 0.0, 0.0, 9.5, 0.001, 0.0, 0.001, 0.0,
             0, 1, 1.0, 0.0, 1.0),  # one-spin B minimum edge
    ]
    rows = parse_remainder(run_probe(probe, ["pbe_c"], lines))
    if rows[0][0] == "ERROR" or rows[0][1] != 3 or rows[0][2] != 0:
        print("empty B remainder wrong", rows[0])
        failures += 1
    if rows[0] != rows[1]:
        print("empty spin swap mismatch", rows[0], rows[1])
        failures += 1
    expected = [(2, 3, "xc.remainder.spin-edge.A"),
                (2, 4, "xc.remainder.spin-edge.B"),
                (2, 3, "xc.remainder.spin-edge.A"),
                (2, 4, "xc.remainder.spin-edge.B"),
                (2, 3, "xc.remainder.spin-edge.A"),
                (2, 4, "xc.remainder.spin-edge.B"),
                (2, 3, "xc.remainder.spin-edge.A"),
                (2, 3, "xc.remainder.spin-edge.A"),
                (2, 4, "xc.remainder.spin-edge.B")]
    for row, exp in zip(rows[2:], expected):
        if row[0] == "ERROR" or (row[1], row[2], row[4]) != exp:
            print("remainder edge refusal wrong", row, exp)
            failures += 1
    # The reported vwn5 example and the inconsistent gradient norm pair.
    vwn_rows = parse_remainder(run_probe(
        probe, ["vwn5"],
        [line(10.0, 1.0, 0.0, 9.5, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0,
              1, 1, 1.0, 1.0, 0.2)]))
    if vwn_rows[0][0] == "ERROR" or (vwn_rows[0][1], vwn_rows[0][2], vwn_rows[0][4]) != (
            2, 3, "xc.remainder.spin-edge.A"):
        print("vwn5 minimum-edge refusal wrong", vwn_rows[0])
        failures += 1
    bad_norm = parse_remainder(run_probe(
        probe, ["pbe_c"],
        [line(0.6, 0.4, 0.5, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 0.1)]))
    if bad_norm[0][0] != "ERROR" or bad_norm[0][1] != 0:
        print("inconsistent gradNormTotal not rejected", bad_norm[0])
        failures += 1
    print(f"remainder refusals: failures={failures}")
    return failures == 0


def check_levels(probe, count=16, seed=7):
    failures = 0
    cases = sample_cases(count, seed)
    prev = None
    for seg in (1, 2, 4, 8):
        rows = parse_remainder(run_probe(
            probe, ["pbe_c", "6", "1e-14", "8", "8", "1", str(seg), str(seg)],
            [remainder_line(c) for c in cases]))
        lowers = []
        for case, row in zip(cases, rows):
            if row[0] == "ERROR" or row[1] != 3:
                print("levels route failure", seg, row)
                failures += 1
                continue
            lower = row[0]
            r3 = exact_r3("pbe_c", (case["rhoA"], case["rhoB"], case["gamma0"]),
                          (case["rA"], case["rB"]), (case["g_total"], case["hA"], case["hB"]))
            if lower - r3 > 1e-10 * max(1.0, abs(r3)):
                print("levels bound violated", seg, lower, r3)
                failures += 1
            lowers.append(lower)
        if prev is not None and len(lowers) == len(prev):
            for i, (a, b) in enumerate(zip(prev, lowers)):
                if b < a - 1e-12 * max(1.0, abs(a)):
                    print(f"levels non-monotone sample {i}: {a} -> {b} at seg={seg}")
                    failures += 1
        prev = lowers
    print(f"levels: failures={failures}")
    return failures == 0


def check_negative_controls():
    failures = 0
    if abs(D2 - 1.709921) < 5e-8:
        print("negative control failed: D2 values not distinguishable")
        failures += 1
    rhoA = 1.0
    rhoB = 1e-16
    rho = rhoA + rhoB
    zeta = (rhoA - rhoB) / rho
    true_uB = 2.0 * rhoB / rho
    if abs((1.0 - zeta) - true_uB) <= 0.1 * true_uB:
        print("negative control failed: 1 - zeta did not expose the edge cancellation")
        failures += 1
    val = spin_energy_ad("pbe_c", 0.6, 0.4, 0.05).v
    if abs(val - (-0.0700442468596988982)) > 1e-12:
        print("independent PBE fixture mismatch", val)
        failures += 1
    for broken_name, threshold in (("no_phi3", 1e-6), ("t2_no_phi", 1e-6),
                                   ("half_fraction", 1e-3)):
        broken = spin_energy_ad("pbe_c", 0.6, 0.4, 0.05, broken=broken_name).v
        if abs(broken - val) < threshold:
            print(f"negative control failed: {broken_name} not distinguishable")
            failures += 1
    # The old closed-shell unpolarised branch at rhoA=1, rhoB=0 gives a
    # different value from the explicit fully-polarised branch.
    one_spin = spin_energy_ad("pbe_c", 1.0, 1e-300, 0.05).v
    if abs(one_spin - (-0.0372611100765838343)) > 1e-9:
        print("independent one-spin fixture mismatch", one_spin)
        failures += 1
    # Dropping the 2 y f_gamma curvature term from h''(t) is visible on a
    # path with y > 0.
    rhoA_t, rhoB_t, gamma_t = 0.6, 0.4, 0.5
    y = 1e-2
    energy = spin_energy_ad("pbe_c", rhoA_t, rhoB_t, gamma_t + y)
    curvature = 2.0 * y * energy.g[2]
    full = _h_second("pbe_c", rhoA_t, rhoB_t, gamma_t, 0.0, 0.0, 0.0, y, 1.0)
    if abs(curvature) <= 1e-6 or abs(full) <= 1e-6:
        print("negative control failed: 2 y f_gamma term not distinguishable")
        failures += 1
    print(f"negative controls: failures={failures}")
    return failures == 0



def check_pyscf_oracle(probe):
    """Optional Libxc/PySCF numeric cross-check; never a formula source."""
    try:
        from pyscf.dft import libxc
    except Exception as error:  # pragma: no cover - environment dependent
        print(f"pyscf oracle: skipped ({error})")
        return True
    from oracle_citations import print_oracle_citations

    print_oracle_citations()
    failures = 0
    tolerance = 1e-9
    # LDA rows: probe interval energy against rho * exc.
    lda_rows = [("vwn5", "LDA_C_VWN", 0.6, 0.4), ("vwn3", "LDA_C_VWN_RPA", 0.6, 0.4),
                ("pw92", "LDA_C_PW", 0.6, 0.4)]
    lines = [point_line(rA, rB, 0.0) for _, _, rA, rB in lda_rows]
    rows = parse_point(run_probe(probe, ["point", "vwn5"], lines[:1]))
    rows += parse_point(run_probe(probe, ["point", "vwn3"], lines[1:2]))
    rows += parse_point(run_probe(probe, ["point", "pw92"], lines[2:3]))
    for (name, label, rA, rB), row in zip(lda_rows, rows):
        if row[0] == "ERROR":
            print("pyscf oracle probe error", name, row)
            failures += 1
            continue
        rho = np.array([[rA], [rB]])
        exc = float(libxc.eval_xc(label, (rho,), spin=1, deriv=0)[0][0])
        value = (rA + rB) * exc
        lo, hi = row[1][0]
        if not (lo - tolerance <= value <= hi + tolerance):
            print(f"pyscf oracle mismatch {name}: interval [{lo}, {hi}] vs {value}")
            failures += 1
    # PBE correlation row at rhoA=0.6, rhoB=0.4, gamma=0.05.
    gamma = 0.05
    pbe_line = point_line_sigma(0.6, 0.4, gamma, 0.0, 0.0)
    row = parse_point(run_probe(probe, ["point", "pbe_c"], [pbe_line]))[0]
    if row[0] == "ERROR":
        print("pyscf oracle pbe probe error", row)
        failures += 1
    else:
        grad = math.sqrt(gamma)
        ra = np.array([[0.6], [grad], [0.0], [0.0]])
        rb = np.array([[0.4], [0.0], [0.0], [0.0]])
        exc = float(libxc.eval_xc("GGA_C_PBE", (ra, rb), spin=1, deriv=0)[0][0])
        value = 1.0 * exc
        lo, hi = row[1][0]
        if not (lo - tolerance <= value <= hi + tolerance):
            print(f"pyscf oracle mismatch pbe_c: interval [{lo}, {hi}] vs {value}")
            failures += 1
    print(f"pyscf oracle: failures={failures}")
    return failures == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", required=True, help="excgrid-xc-spin-remainder-probe path")
    parser.add_argument("--rows", default="v1",
                        help="comma list of point,v1,levels,refusals,controls,pyscf or all")
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--seed", type=int, default=20261225)
    parser.add_argument("--functional", default="pbe_c")
    args = parser.parse_args()
    wanted = {row.strip() for row in args.rows.split(",") if row.strip()}
    if "all" in wanted:
        wanted = {"point", "v1", "levels", "refusals", "controls", "pyscf"}
    ok = True
    if "point" in wanted:
        ok &= check_point_swap_and_fixtures(args.probe)
    functionals = (["pbe_c", "vwn5", "vwn3", "pw92", "slater", "svwn", "spw92"]
                   if args.functional == "all" else [args.functional])
    if "v1" in wanted:
        for functional in functionals:
            ok &= check_v1(args.probe, args.samples, args.seed, functional)
    if "refusals" in wanted:
        ok &= check_point_refusals(args.probe)
        ok &= check_remainder_refusals(args.probe)
    if "levels" in wanted:
        ok &= check_levels(args.probe, min(args.samples, 16), args.seed)
    if "controls" in wanted:
        ok &= check_negative_controls()
    if "pyscf" in wanted:
        ok &= check_pyscf_oracle(args.probe)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
