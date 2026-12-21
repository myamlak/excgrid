#!/usr/bin/env python3
"""The third-derivative point check: excgrid tensors vs Libxc via pyscf.

The kernel probe is asked for each functional's materialised third tensor at
sampled points ("third <name> ..." lines, tools/kernel_probe.cpp).  The same
point is evaluated through pyscf's Libxc wrapper with eval_xc(deriv=3), whose
partial derivative arrays are assembled into the same symmetric tensor over
(rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb[, tauA, tauB]) and compared entry by
entry.

The assembly is checked before it is trusted: for a generic point of each
xctype, the derivative of a random contraction of Libxc's analytic second
tensor (eval_xc(deriv=2)) along a random direction is compared with the same
contraction of the assembled third tensor.  A wrong group order in the
assembly fails that check, so a green run cannot be an artefact of matching
two identically wrong layouts.

The check covers every name whose third-derivative mask is non-empty: the
shipped third-tier kernels, `pbe`, `pbe0`, `b3lyp`, `cam_b3lyp`,
`sr_becke88_w033` and (since 0.28.2) `svwn`.  Every other registry name is
sent to the probe too and must be refused through its empty mask; a value or a
zero tensor there is a failure.  At an exactly zero total gradient a sigma-derivative entry
is a corner, reported and counted, never a pass: Libxc's own kxc formulas are
singular there and answer artefacts (a 1e40 scale, or a finite value that is
not the limit), while the kernel's corner value is the true limit (measured
against Libxc's gamma -> 0+ values and pinned by the continuity test).  The
density-derivative entries at the same points are ordinary and are compared.
A non-finite kernel entry elsewhere is a failure, except for the documented
names in NONFINITE_CORNERS.

Run from the tree root, with relative paths:

    wsl -e python3 tools/verify_third_derivatives.py \
        --probe build/Release/excgrid-kernel-probe.exe

A Ninja build puts the probe at `build/excgrid-kernel-probe`, the default
when --probe is omitted.  A red is the finding: never widen a tolerance to
make this green.

Usage: python tools/verify_third_derivatives.py [--probe path/to/probe]
"""

import argparse
import itertools
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from pyscf.dft import libxc as pyscf_libxc

ROOT = Path(__file__).resolve().parent.parent

#: The agreement the tier's evidence requires, absolute against a reference of
#: order one (the second tier's libxc check in tests/tpss_test.cpp uses the same).
TOLERANCE = 1e-8

#: Groups of Libxc's derivative variables: size and the component ids they map
#: to, in Libxc's own order.
GROUP_IDS = {
    "rho": (2, (0, 1)),
    "sigma": (3, (2, 3, 4)),
    "tau": (2, (5, 6)),
}

#: The derivative arrays eval_xc returns for each xctype, in pyscf's order.
#: Each entry is None (a Laplacian slot this tree does not carry) or a list of
#: (group, multiplicity) in the array's row-major group order.
SPECS = {
    "LDA": [
        [("rho", 3)],
    ],
    "GGA": [
        [("rho", 3)],
        [("rho", 2), ("sigma", 1)],
        [("rho", 1), ("sigma", 2)],
        [("sigma", 3)],
    ],
    "MGGA": [
        [("rho", 3)],
        [("rho", 2), ("sigma", 1)],
        [("rho", 1), ("sigma", 2)],
        [("sigma", 3)],
        None,
        [("rho", 2), ("tau", 1)],
        None,
        [("rho", 1), ("sigma", 1), ("tau", 1)],
        None,
        None,
        [("rho", 1), ("tau", 2)],
        None,
        [("sigma", 2), ("tau", 1)],
        None,
        None,
        [("sigma", 1), ("tau", 2)],
        None,
        None,
        None,
        [("tau", 3)],
    ],
}

#: The second-derivative arrays, for the mapping self-check.
SECOND_SPECS = {
    "LDA": [
        [("rho", 2)],
    ],
    "GGA": [
        [("rho", 2)],
        [("rho", 1), ("sigma", 1)],
        [("sigma", 2)],
    ],
    "MGGA": [
        [("rho", 2)],
        [("rho", 1), ("sigma", 1)],
        [("sigma", 2)],
        None,
        [("tau", 2)],
        None,
        [("rho", 1), ("tau", 1)],
        None,
        None,
        [("sigma", 1), ("tau", 1)],
    ],
}

#: (excgrid name, Libxc name, xctype).  The registry's composites map to Libxc
#: aliases; a name whose third derivative is outside Libxc's own formula is in
#: VARIANT_ORACLES instead.
FUNCTIONALS = [
    ("slater", "lda_x", "LDA"),
    ("vwn5", "lda_c_vwn", "LDA"),
    ("vwn3", "lda_c_vwn_rpa", "LDA"),
    ("pw92", "lda_c_pw", "LDA"),
    ("svwn", "LDA_X+VWN5", "LDA"),
    ("spw92", "LDA_X+LDA_C_PW", "LDA"),
    ("becke88", "gga_x_b88", "GGA"),
    ("sr_becke88_w033", "gga_x_ityh", "GGA"),
    ("pw91_x", "gga_x_pw91", "GGA"),
    ("pbe_x", "gga_x_pbe", "GGA"),
    ("revpbe_x", "gga_x_pbe_r", "GGA"),
    ("rpbe_x", "gga_x_rpbe", "GGA"),
    ("mpw91_x", "gga_x_mpw91", "GGA"),
    ("pbesol_x", "gga_x_pbe_sol", "GGA"),
    ("lyp", "gga_c_lyp", "GGA"),
    ("pbe_c", "gga_c_pbe", "GGA"),
    ("pw91_c", "gga_c_pw91", "GGA"),
    ("p86", "gga_c_p86", "GGA"),
    ("pbe", "pbe", "GGA"),
    ("pw91", "PW91", "GGA"),
    ("revpbe", "REVPBE", "GGA"),
    ("rpbe", "RPBE", "GGA"),
    ("mpw91", "MPW91", "GGA"),
    ("pbesol", "GGA_X_PBESOL + GGA_C_PBE", "GGA"),
    ("pbe0", "pbe0", "GGA"),
    ("b3lyp", "b3lyp5", "GGA"),
    ("cam_b3lyp", "camb3lyp", "GGA"),
    ("b3pw91", "0.08*LDA_X + 0.72*GGA_X_B88 + 0.19*LDA_C_VWN + 0.81*GGA_C_PW91", "GGA"),
    ("mpw1pw91", "0.75*GGA_X_MPW91 + GGA_C_PW91", "GGA"),
    ("bhandhlyp", "BHandHLYP", "GGA"),
    ("b3p86", "0.08*LDA_X + 0.72*GGA_X_B88 + 0.19*LDA_C_VWN + 0.81*GGA_C_P86", "GGA"),
]

#: Libxc's range-separation parameter for the kernels that carry one (bohr^-1).
LIBXC_OMEGA = {"gga_x_ityh": 0.33}

#: The registry names outside the 0.15.0 tranche: the probe must refuse every
#: one by name, through the empty ThirdDerivativeMask.
REFUSED = [
    "tau_x", "tpss_x", "tpss_c", "tpss",
    "r2scan_x", "r2scan_c", "r2scan", "scan_x", "scan_c", "scan",
]

#: Published parametrization differences, reported and counted as variants,
#: never passes.  The PW91 correlation difference is the same one recorded by
#: verify_pyscf.py; PW92 here uses the exact f''(0) = 4/9/(2^(1/3)-1), while
#: Libxc rounds it to 1.709921 (a 6.6e-8 difference).
_PW91C_DIFFERS = (
    "this rule's H1 carries the P86 C(rho) form, with the cubic 0.07389 rs^3 "
    "term in the denominator; Libxc's gga_c_pw91 carries the Rasolt-Geldart "
    "C_xc(rs), whose denominator is quadratic. Removing the cubic from this "
    "rule reproduces gga_c_pw91 to 3.5e-16 at the sampled points, so the "
    "difference is that one term and nothing else - Libxc is not truncating "
    "our expression, the two sides follow different published fits.")
_PW91C_CITATIONS = (
    "our form: J. P. Perdew, Phys. Rev. B 33, 8822 (1986) (the C(n) of its "
    "eq. 6); Libxc's form: M. Rasolt and D. J. W. Geldart, Phys. Rev. B 34, "
    "1325 (1986), named as the source in Libxc's own gga_c_pw91 comment.")
_PW92_DIFFERS = (
    "this kernel uses the exact spin-interpolation curvature "
    "f''(0) = 4/9/(2^(1/3)-1) = 1.709920934..., while Libxc uses the rounded "
    "constant 1.709921; the 6.6e-8 difference is visible in the third "
    "derivative on polarized points and is deliberate.")
_PW92_CITATIONS = (
    "J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992) for the "
    "parametrization; the exact f''(0) follows from the definition of "
    "f(z) = ((1+z)^(4/3)+(1-z)^(4/3)-2)/(2^(1/3)-1).")
VARIANT_ORACLES = {
    "pw91_c": {
        "ceiling": 0.05,
        "oracle": "gga_c_pw91",
        "differs": _PW91C_DIFFERS,
        "citations": _PW91C_CITATIONS,
    },
    "pw91": {
        "ceiling": 0.05,
        "oracle": "PW91",
        "differs": _PW91C_DIFFERS,
        "citations": _PW91C_CITATIONS,
    },
    "mpw91": {
        "ceiling": 0.05,
        "oracle": "MPW91",
        "differs": _PW91C_DIFFERS,
        "citations": _PW91C_CITATIONS,
    },
    "b3pw91": {
        "ceiling": 0.12,
        "oracle": "0.08*LDA_X + 0.72*GGA_X_B88 + 0.19*LDA_C_VWN + 0.81*GGA_C_PW91",
        "differs": _PW91C_DIFFERS,
        "citations": _PW91C_CITATIONS,
    },
    "mpw1pw91": {
        "ceiling": 0.05,
        "oracle": "0.75*GGA_X_MPW91 + GGA_C_PW91",
        "differs": _PW91C_DIFFERS,
        "citations": _PW91C_CITATIONS,
    },
    "pw92": {
        "ceiling": 5.0e-7,
        "oracle": "lda_c_pw",
        "differs": _PW92_DIFFERS,
        "citations": _PW92_CITATIONS,
    },
    "spw92": {
        "ceiling": 5.0e-7,
        "oracle": "LDA_X + lda_c_pw",
        "differs": _PW92_DIFFERS,
        "citations": _PW92_CITATIONS,
    },
}

#: At an exactly zero total gradient these forms may answer a non-finite entry
#: on either side: mpw91's x^3.72 curvature and p86's gamma exp(-a sqrt(gamma))
#: curvature are genuinely divergent, and the correlation forms' unguarded
#: Libxc expressions may divide by the vanishing total gradient where this
#: tree's guarded kernels answer the finite limit.  A non-finite pair is
#: skipped and counted at a zero-gradient point for these names only; every
#: finite entry is still compared.
NONFINITE_CORNERS = {
    "mpw91_x", "mpw91", "mpw1pw91", "p86", "b3p86",
    "pbe_c", "pbe", "revpbe", "rpbe", "pbesol", "b3lyp", "pbe0", "bhandhlyp",
    "pw91_c", "pw91", "tpss_c", "tpss",
}


def uniform_gas(rho):
    """(3/10)(6 pi^2)^(2/3) rho^(5/3), the tau a uniform gas carries."""
    return 0.3 * (6.0 * math.pi**2) ** (2.0 / 3.0) * rho ** (5.0 / 3.0)


def sample_points(xctype):
    """The verification points, in component units.

    LDA/GGA reuse the first-tier check's grid of (rho, spin, gradient) points.
    MGGA needs a physical tau: its points carry a reduced gradient s and
    tau = 1.1 tau_uniform, so the publication's z = tau_W/tau <= 1 holds.
    """
    if xctype != "MGGA":
        points = []
        for rho in (0.05, 0.2, 0.8):
            for pol in (0.0, 0.35):
                rho_a = rho * (1.0 + pol)
                rho_b = rho * (1.0 - pol)
                for gamma in (0.0, 0.3, 1.7):
                    # sigma_ab must stay strictly below sqrt(sigma_aa*sigma_bb):
                    # at equality the gradients are parallel and the point's
                    # reconstruction (a difference under a square root) loses
                    # its invariants when a later finite difference moves it.
                    points.append((rho_a, rho_b, 0.25 * gamma, 0.15 * gamma, gamma, 0.0, 0.0))
        return points

    points = []
    for rho in (0.05, 0.2, 0.8):
        for pol in (0.0, 0.35):
            rho_a = rho * (1.0 + pol)
            rho_b = rho * (1.0 - pol)
            kf_a = (3.0 * math.pi**2 * rho_a) ** (1.0 / 3.0)
            kf_b = (3.0 * math.pi**2 * rho_b) ** (1.0 / 3.0)
            for s in (0.0, 0.2, 0.5):
                s_aa = (s * 2.0 * kf_a * rho_a) ** 2
                s_bb = (s * 2.0 * kf_b * rho_b) ** 2
                s_ab = 0.3 * math.sqrt(s_aa * s_bb)
                points.append((rho_a, rho_b, s_aa, s_ab, s_bb,
                               1.1 * uniform_gas(rho_a), 1.1 * uniform_gas(rho_b)))
    return points


def gradient_components(s_aa, s_ab, s_bb):
    """Gradient components realizing a sigma triple; libxc forms sigma as dot products."""
    g_ax = math.sqrt(s_aa)
    if g_ax > 0.0:
        g_bx = s_ab / g_ax
        g_by = math.sqrt(max(0.0, s_bb - g_bx * g_bx))
    else:
        g_bx = math.sqrt(s_bb)
        g_by = 0.0
    return (g_ax, 0.0, 0.0), (g_bx, g_by, 0.0)


def point_array(xctype, point):
    """pyscf's rho array for one point, in eval_xc's layout."""
    rho_a, rho_b, s_aa, s_ab, s_bb, tau_a, tau_b = point
    grad_a, grad_b = gradient_components(s_aa, s_ab, s_bb)

    if xctype == "LDA":
        return np.array([[[rho_a]], [[rho_b]]])

    row_a = [rho_a, grad_a[0], grad_a[1], grad_a[2]]
    row_b = [rho_b, grad_b[0], grad_b[1], grad_b[2]]
    if xctype == "MGGA":
        row_a.extend((0.0, tau_a))
        row_b.extend((0.0, tau_b))
    # eval_xc takes (nspin, nvar, ngrids): one point on the grid axis.
    return np.array([row_a, row_b]).reshape(2, len(row_a), 1)


def group_combinations(group, multiplicity):
    """The group's derivative multi-indices, in Libxc's lexicographic order."""
    size, ids = GROUP_IDS[group]
    return list(itertools.combinations_with_replacement(range(size), multiplicity))


def assemble_tensor(partials, specs, xctype):
    """The unique entries of a derivative tensor from eval_xc's partial arrays.

    Returns a dict from the sorted tuple of component ids to the value.  Each
    array is row-major over its groups' combination lists, which is the order
    Libxc documents and pyscf preserves.
    """
    tensor = {}

    for array, spec in zip(partials, specs):
        if spec is None:
            continue
        assert array is not None, "pyscf returned None for a resolved slot"
        combination_lists = [group_combinations(group, multiplicity)
                             for group, multiplicity in spec]
        flat = np.asarray(array).reshape(-1)
        index = 0

        for combination in itertools.product(*combination_lists):
            ids = []
            for (group, _), values in zip(spec, combination):
                ids.extend(GROUP_IDS[group][1][value] for value in values)
            tensor[tuple(sorted(ids))] = float(flat[index])
            index += 1

        assert index == flat.size, f"{xctype}: group order covers {index} of {flat.size} entries"

    return tensor


def entry_indices(active):
    """The (a, b, c) index triple of each unique entry, in the packing order."""
    return [(a, b, c) for c in range(active) for b in range(c + 1) for a in range(b + 1)]


def packed_unique(tensor, active):
    """The tensor's unique entries in the contract's packing order."""
    return [tensor[(a, b, c)]
            for c in range(active)
            for b in range(c + 1)
            for a in range(b + 1)]


def libxc_tensor(libxc_name, xctype, point, deriv):
    rho = point_array(xctype, point)
    _, _, fxc, kxc = pyscf_libxc.eval_xc(libxc_name, rho, spin=1, deriv=deriv,
                                         omega=LIBXC_OMEGA.get(libxc_name))
    # deriv=2 fills the third slot (fxc); deriv=3 fills the fourth (kxc).
    partials = fxc if deriv == 2 else kxc
    specs = (SPECS if deriv == 3 else SECOND_SPECS)[xctype]
    return assemble_tensor(partials, specs, xctype)


def full_tensor(tensor, active):
    """The symmetric tensor expanded over every index, from the unique-entry dict."""
    full = [[[0.0] * active for _ in range(active)] for _ in range(active)]
    for (i, j, k), value in tensor.items():
        for a, b, c in set(itertools.permutations((i, j, k))):
            full[a][b][c] = value
    return full


def contract(tensor, u, v, active):
    """sum_ijk T_ijk u_j v_k over every permutation; the dict holds each class once."""
    full = full_tensor(tensor, active)
    total = 0.0
    for i in range(active):
        for j in range(active):
            for k in range(active):
                total += full[i][j][k] * u[j] * v[k]
    return total


def contract_second(tensor, w, active):
    """sum_ij T_ij w_i w_j over the symmetric matrix, from the unique-entry dict."""
    full = [[0.0] * active for _ in range(active)]
    for (i, j), value in tensor.items():
        full[i][j] = value
        full[j][i] = value
    return sum(full[i][j] * w[i] * w[j] for i in range(active) for j in range(active))


def self_check(libxc_name, xctype):
    """The assembly against a directional difference of Libxc's second tensor."""
    rng = np.random.default_rng(20261130)
    point = sample_points(xctype)[5]
    active = {"LDA": 2, "GGA": 5, "MGGA": 7}[xctype]

    third = libxc_tensor(libxc_name, xctype, point, deriv=3)

    weights = rng.uniform(-1.0, 1.0, active)
    direction = rng.uniform(-1.0, 1.0, active)
    # d/dstep of sum_ij T2_ij w_i w_j along direction, over every permutation.
    full = full_tensor(third, active)
    expected = sum(full[i][j][k] * weights[i] * weights[j] * direction[k]
                   for i in range(active) for j in range(active) for k in range(active))

    step = 1e-5
    plus = list(point)
    minus = list(point)
    for slot in range(active):
        plus[slot] = point[slot] + step * direction[slot]
        minus[slot] = point[slot] - step * direction[slot]

    second_plus = libxc_tensor(libxc_name, xctype, tuple(plus), deriv=2)
    second_minus = libxc_tensor(libxc_name, xctype, tuple(minus), deriv=2)
    difference = (contract_second(second_plus, weights, active) -
                  contract_second(second_minus, weights, active)) / (2.0 * step)

    scale = max(1.0, abs(expected))
    if abs(difference - expected) > 1e-5 * scale:
        raise SystemExit(
            f"assembly self-check FAILED for {libxc_name} ({xctype}): "
            f"d/dstep = {difference:.12e}, third tensor = {expected:.12e}")


def parse_value(text):
    """One probe output field as a float, accepting MSVC's `-nan(ind)` spelling as well as `nan`."""
    if "nan" in text.lower():
        return math.nan
    return float(text)


def run_probe(probe, name, points):
    lines = []
    for point in points:
        values = " ".join(f"{value:.17g}" for value in point)
        lines.append(f"third {name} {values}")

    out = subprocess.run([probe], input="\n".join(lines) + "\n",
                         capture_output=True, text=True, check=True)
    rows = []
    for line in out.stdout.splitlines():
        fields = line.split()
        if fields and fields[0] == "refused":
            rows.append(None)
        else:
            rows.append([parse_value(value) for value in fields])
    assert len(rows) == len(points), "probe row count mismatch"
    return rows


def compare(name, libxc_name, xctype, probe):
    points = sample_points(xctype)
    rows = run_probe(probe, name, points)
    active = {"LDA": 2, "GGA": 5, "MGGA": 7}[xctype]
    entries = entry_indices(active)
    sigma_slots = {2, 3, 4} if xctype != "LDA" else set()
    variant = name in VARIANT_ORACLES

    compared = 0
    skipped = 0
    failures = 0
    variants = 0
    worst = 0.0
    worst_where = ""

    for index, (point, row) in enumerate(zip(points, rows)):
        if row is None:
            print(f"{name}: refused at point {index}")
            failures += 1
            continue

        reference = packed_unique(libxc_tensor(libxc_name, xctype, point, deriv=3), active)
        assert len(row) == len(reference), f"{name}: probe row has {len(row)} entries"

        for entry, (got, ref) in enumerate(zip(row, reference)):
            corner = point[2] + 2.0 * point[3] + point[4] == 0.0
            if corner and any(slot in sigma_slots for slot in entries[entry]):
                # A sigma-derivative entry at an exactly zero gradient: Libxc's
                # own kxc formulas are singular there and return artefacts (a
                # 1e40 scale, or a finite value that is not the limit), so the
                # entry is counted as a corner, never compared and never a pass.
                skipped += 1
                continue
            if not math.isfinite(ref):
                # The reference is unavailable at a zero-gradient corner: Libxc's
                # own chain can carry a 0 * inf where the limit is finite.
                if corner:
                    skipped += 1
                    continue
                print(f"{name}: non-finite reference {entry} at point {index} (libxc {ref})")
                failures += 1
                continue
            if not math.isfinite(got):
                # A kernel-side corner is documented for the listed names only.
                if corner and name in NONFINITE_CORNERS:
                    skipped += 1
                    continue
                print(f"{name}: non-finite entry {entry} at point {index} "
                      f"(kernel {got}, libxc {ref})")
                failures += 1
                continue

            error = abs(got - ref)
            if abs(ref) > 1e-12:
                error /= abs(ref)
            compared += 1

            if error > worst:
                worst = error
                worst_where = f"point {index} entry {entry}"

            if error > TOLERANCE:
                if variant and error <= VARIANT_ORACLES[name]["ceiling"]:
                    variants += 1
                elif variant:
                    print(f"{name}: entry {entry} at point {index}: "
                          f"{got:.12e} vs {ref:.12e} (rel {error:.2e}) exceeds "
                          f"the named-variant ceiling {VARIANT_ORACLES[name]['ceiling']:.2e}")
                    failures += 1
                else:
                    print(f"{name}: entry {entry} at point {index}: "
                          f"{got:.12e} vs {ref:.12e} (rel {error:.2e})")
                    failures += 1

    return compared, skipped, failures, variants, worst, worst_where


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe",
                        default=str(ROOT / "build" / "excgrid-kernel-probe"))
    args = parser.parse_args()

    if not Path(args.probe).exists():
        print(f"probe binary not found: {args.probe} "
              f"(build the excgrid-kernel-probe target first)")
        return 2

    # The assembly must prove itself before it is used as an oracle.
    for libxc_name, xctype in (("gga_x_pbe", "GGA"), ("mgga_x_tpss", "MGGA"),
                                ("lda_x", "LDA")):
        self_check(libxc_name, xctype)

    print("assembly self-check OK (GGA, MGGA and LDA against eval_xc(deriv=2))")
    print(f"third-derivative point checks, tolerance {TOLERANCE:.0e} "
          f"(absolute against a reference of order one)")

    total_failures = 0
    total_variants = 0
    total_skipped = 0

    for name, libxc_name, xctype in FUNCTIONALS:
        compared, skipped, failures, variants, worst, where = compare(
            name, libxc_name, xctype, args.probe)
        total_failures += failures
        total_variants += variants
        total_skipped += skipped

        if failures:
            verdict = f"{failures} mismatch" + ("es" if failures != 1 else "")
        elif variants:
            verdict = f"{variants} named-variant deviation" + \
                ("s" if variants != 1 else "")
        else:
            verdict = "OK"
        print(f"  {name:10s} entries {compared:5d} compared, "
              f"{skipped:4d} zero-gradient corners, "
              f"worst {worst:.2e} [{where}]  {verdict}")

    # A functional outside the tranche must refuse through its empty mask,
    # not answer a value or a zero tensor.
    refused_failures = 0
    points = sample_points("GGA")[:3]
    for name in REFUSED:
        rows = run_probe(args.probe, name, points)
        if not all(row is None for row in rows):
            print(f"{name}: expected a third-tier refusal, got a tensor")
            refused_failures += 1
    total_failures += refused_failures
    print(f"  refused tranche: {len(REFUSED) - refused_failures}/{len(REFUSED)} "
          f"registry names refused by name")

    # Both citations print, so a green exit cannot be read as "matches".
    for name, entry in sorted(VARIANT_ORACLES.items()):
        print(f"named variant {name} vs {entry['oracle']}: {entry['differs']}")

    if total_failures:
        print(f"third-derivative point checks FAILED: {total_failures} mismatches"
              + (f", plus {total_variants} named-variant deviations"
                 if total_variants else ""))
        return 1
    if total_variants:
        print(f"third-derivative point checks OK for every kernel compared as an "
              f"oracle match; {total_variants} named-variant deviations are "
              f"reported above and are NOT passes")
        return 0
    print(f"third-derivative point checks OK ({total_skipped} zero-gradient "
          f"corners reported, none counted as a pass)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
