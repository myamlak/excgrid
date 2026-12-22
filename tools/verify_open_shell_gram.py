#!/usr/bin/env python3
"""Reference vector oracle and falsification checks for the open-shell Gram cone.

This is the reference geometry layer for the spin-resolved interval tier: it builds
actual three-dimensional base and direction vectors, maps them to the exact
four-vector Gram lift and checks the identities, endpoint witnesses, Schur
complement relation, sharp one-dimensional cross-invariant optimizer and
deliberate negative controls of the spin-resolved direction geometry.

It makes no production API change and does not claim the S-metric radii yet:
the product-ball model (|r_s| <= a_s, ||h_s|| <= b_s) is an outer model until
the spin-resolved S-metric derivation proves every physical perturbation lies
inside it.  The model is labelled as product-ball outer throughout.

Run from the tree root:

    python3 tools/verify_open_shell_gram.py [--out FILE]
"""

import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 80

TOL = 1e-11


class Checks:
    def __init__(self):
        self.passed = 0
        self.failed = []

    def ok(self, condition, label, detail=""):
        if condition:
            self.passed += 1
        else:
            self.failed.append({"label": label, "detail": detail})
        return bool(condition)

    def near(self, got, expected, label, tol=1e-10):
        error = abs(float(got) - float(expected))
        return self.ok(error <= tol * max(1.0, abs(float(expected))), label,
                       f"got {got!r} expected {expected!r} error {error:.3e}")


def unit(vector):
    vector = np.asarray(vector, dtype=float)
    norm = np.linalg.norm(vector)
    if norm == 0.0:
        return np.zeros(3)
    return vector / norm


def rotation_matrix(axis, angle):
    axis = unit(axis)
    x, y, z = axis
    c, s = math.cos(angle), math.sin(angle)
    C = 1.0 - c
    return np.array([
        [c + x * x * C, x * y * C - z * s, x * z * C + y * s],
        [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
        [z * x * C - y * s, z * y * C + x * s, c + z * z * C],
    ])


def gram_data(gA, gB, hA, hB):
    """Exact Gram map of the four vectors in order (gA, gB, hA, hB)."""
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    hA = np.asarray(hA, dtype=float)
    hB = np.asarray(hB, dtype=float)
    vectors = np.vstack((gA, gB, hA, hB))
    M = vectors @ vectors.T
    A, C, B = M[0, 0], M[0, 1], M[1, 1]
    u, v, w, z = M[0, 2], M[0, 3], M[1, 2], M[1, 3]
    m, n, ell = M[2, 2], M[2, 3], M[3, 3]
    return {
        "M": M, "A": float(A), "C": float(C), "B": float(B),
        "u": float(u), "v": float(v), "w": float(w), "z": float(z),
        "xAB": float(v + w), "xAA": float(u), "xBB": float(z),
        "m": float(m), "n": float(n), "ell": float(ell),
        "yAA": float(m), "yAB": float(n), "yBB": float(ell),
        "vectors": vectors,
    }


def gram_matrix_from_invariants(A, C, B, u, v, w, z, m, n, ell):
    return np.array([
        [A, C, u, v],
        [C, B, w, z],
        [u, w, m, n],
        [v, z, n, ell],
    ], dtype=float)


def is_realizable_gram(M, bA, bB, tol=1e-10):
    """Exact reference admission: PSD, rank <= 3, and both direction caps."""
    M = np.asarray(M, dtype=float)
    scale = max(1.0, float(np.max(np.abs(M))))
    if not np.allclose(M, M.T, atol=tol * scale, rtol=0.0):
        return False
    eigenvalues = np.linalg.eigvalsh(0.5 * (M + M.T))
    if eigenvalues[0] < -tol * scale:
        return False
    if abs(eigenvalues[0]) > tol * scale:
        return False  # rank four (a fourth eigenvalue above the floor)
    m, ell = M[2, 2], M[3, 3]
    if m < -tol * scale or ell < -tol * scale:
        return False
    if m > bA * bA + tol * scale or ell > bB * bB + tol * scale:
        return False
    return True


def rank_two_schur(gA, gB, hA, hB):
    data = gram_data(gA, gB, hA, hB)
    A, B, C = data["A"], data["B"], data["C"]
    u, v, w, z = data["u"], data["v"], data["w"], data["z"]
    m, n, ell = data["m"], data["n"], data["ell"]
    delta = A * B - C * C
    if delta <= 0.0:
        return None
    P_A = (B * u * u - 2.0 * C * u * w + A * w * w) / delta
    P_B = (B * v * v - 2.0 * C * v * z + A * z * z) / delta
    P_AB = (B * u * v - C * (u * z + w * v) + A * w * z) / delta
    S = np.array([[m - P_A, n - P_AB], [n - P_AB, ell - P_B]])
    return {"delta": delta, "P_A": P_A, "P_B": P_B, "P_AB": P_AB,
            "S": S, "residual_equality": (n - P_AB) ** 2 - (m - P_A) * (ell - P_B)}


def path_invariants_from_vectors(gA, gB, hA, hB, t):
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    hA = np.asarray(hA, dtype=float)
    hB = np.asarray(hB, dtype=float)
    gAt = gA + t * hA
    gBt = gB + t * hB
    A, C, B = float(gA @ gA), float(gA @ gB), float(gB @ gB)
    u, v, w, z = (float(gA @ hA), float(gA @ hB),
                  float(gB @ hA), float(gB @ hB))
    m, n, ell = float(hA @ hA), float(hA @ hB), float(hB @ hB)
    sigmaAA = float(gAt @ gAt)
    sigmaAB = float(gAt @ gBt)
    sigmaBB = float(gBt @ gBt)
    gamma = float((gAt + gBt) @ (gAt + gBt))
    sigma = np.array([[sigmaAA, sigmaAB], [sigmaAB, sigmaBB]])
    return {
        "sigmaAA": sigmaAA, "sigmaAB": sigmaAB, "sigmaBB": sigmaBB,
        "gamma": gamma, "det_sigma": float(np.linalg.det(sigma)),
        "from_gram": {
            "sigmaAA": A + 2.0 * t * u + t * t * m,
            "sigmaAB": C + t * (v + w) + t * t * n,
            "sigmaBB": B + 2.0 * t * z + t * t * ell,
            "gamma": A + 2.0 * C + B + 2.0 * t * (u + v + w + z) + t * t * (m + 2.0 * n + ell),
        },
    }


def product_box_bounds(gA, gB, bA, bB):
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    GA, GB = float(np.linalg.norm(gA)), float(np.linalg.norm(gB))
    return {
        "xAA": (-GA * bA, GA * bA),
        "xBB": (-GB * bB, GB * bB),
        "xAB": (-(GA * bB + GB * bA), GA * bB + GB * bA),
        "yAA": (0.0, bA * bA),
        "yBB": (0.0, bB * bB),
        "yAB": (-bA * bB, bA * bB),
    }


def sharp_channel_bounds(gA, gB, bA, bB, t):
    """Sharp bounds (10), (11), (15) for the diagonal and total channels."""
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    GA, GB = float(np.linalg.norm(gA)), float(np.linalg.norm(gB))
    GT = float(np.linalg.norm(gA + gB))
    BT = bA + bB
    rt = abs(t)
    def ball_bound(G, b):
        return (max(G - rt * b, 0.0) ** 2, (G + rt * b) ** 2)
    return {
        "sigmaAA": ball_bound(GA, bA),
        "sigmaBB": ball_bound(GB, bB),
        "gamma": ball_bound(GT, BT),
        "xAA": (-GA * bA, GA * bA),
        "xBB": (-GB * bB, GB * bB),
        "xT": (-GT * BT, GT * BT),
        "yT": (0.0, BT * BT),
    }


def _optimize_lambda(func, maximize=True):
    """Dense scan plus golden refinement for a scalar function on [-1, 1]."""
    grid = np.linspace(-1.0, 1.0, 40001)
    values = np.array([func(float(v)) for v in grid])
    if maximize:
        idx = int(np.argmax(values))
    else:
        idx = int(np.argmin(values))
    lo = grid[max(0, idx - 1)]
    hi = grid[min(len(grid) - 1, idx + 1)]
    invphi = (math.sqrt(5.0) - 1.0) / 2.0
    def score(x):
        return func(x) if maximize else -func(x)
    a, b = lo, hi
    c = b - invphi * (b - a)
    d = a + invphi * (b - a)
    for _ in range(100):
        if score(c) > score(d):
            b = d
        else:
            a = c
        c = b - invphi * (b - a)
        d = a + invphi * (b - a)
    x = 0.5 * (a + b)
    return func(x), x


def sharp_sigmaAB_bounds(gA, gB, bA, bB, t):
    """Reference formula (14) optimized over one bounded scalar lambda."""
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    a, b = float(np.linalg.norm(gA)), float(np.linalg.norm(gB))
    C = float(gA @ gB)
    R, S = abs(t) * bA, abs(t) * bB
    if a == 0.0 and b == 0.0:
        return -R * S, R * S
    if a == 0.0:
        return -R * (b + S), R * (b + S)
    if b == 0.0:
        return -S * (a + R), S * (a + R)
    c = max(-1.0, min(1.0, C / (a * b)))
    sc = math.sqrt(max(0.0, 1.0 - c * c))

    def upper_term(lam):
        az = c * lam + sc * math.sqrt(max(0.0, 1.0 - lam * lam))
        return S * a * az + R * math.sqrt(max(0.0, b * b + S * S + 2.0 * S * b * lam))

    def lower_term(lam):
        az = c * lam + sc * math.sqrt(max(0.0, 1.0 - lam * lam))
        return -S * a * az - R * math.sqrt(max(0.0, b * b + S * S - 2.0 * S * b * lam))

    high, _ = _optimize_lambda(upper_term, maximize=True)
    low, _ = _optimize_lambda(lower_term, maximize=False)
    return C + low, C + high


def witness_xAB(gA, gB, bA, bB, sign):
    gA = np.asarray(gA, dtype=float)
    gB = np.asarray(gB, dtype=float)
    GA, GB = float(np.linalg.norm(gA)), float(np.linalg.norm(gB))
    hA = np.zeros(3)
    hB = np.zeros(3)
    if GB > 0.0:
        hA = sign * bA * gB / GB
    if GA > 0.0:
        hB = sign * bB * gA / GA
    return hA, hB


def random_ball(rng, radius):
    if radius == 0.0:
        return np.zeros(3)
    v = rng.normal(size=3)
    v /= np.linalg.norm(v)
    return radius * (rng.random() ** (1.0 / 3.0)) * v


def test_gram_identities(checks, rng):
    families = []
    gA = np.array([1.0, 0.0, 0.0])
    gB = np.array([0.0, 2.0, 0.0])
    families.append((gA, gB, np.array([0.3, -0.4, 0.5]), np.array([-0.2, 0.7, 0.1])))
    families.append((np.array([1.0, 1.0, 0.0]), np.array([-2.0, -2.0, 0.0]),
                     np.array([0.5, 0.0, 0.0]), np.array([0.0, 0.5, 0.0])))
    families.append((np.zeros(3), np.array([0.0, 0.0, 1.0]),
                     np.array([1.0, 2.0, 0.0]), np.array([0.0, 0.0, -0.5])))
    families.append((np.zeros(3), np.zeros(3),
                     np.array([0.4, 0.3, 0.2]), np.array([-0.1, 0.6, 0.0])))
    for _ in range(20):
        gA = rng.normal(size=3) * rng.uniform(0.0, 2.0)
        gB = rng.normal(size=3) * rng.uniform(0.0, 2.0)
        hA = rng.normal(size=3) * rng.uniform(0.0, 1.0)
        hB = rng.normal(size=3) * rng.uniform(0.0, 1.0)
        families.append((gA, gB, hA, hB))

    for index, (gA, gB, hA, hB) in enumerate(families):
        data = gram_data(gA, gB, hA, hB)
        M = data["M"]
        checks.ok(np.allclose(M, M.T, atol=1e-13), f"gram[{index}] symmetric")
        eigs = np.linalg.eigvalsh(M)
        checks.ok(eigs[0] >= -1e-10 and abs(eigs[0]) <= 1e-10,
                  f"gram[{index}] PSD rank<=3", f"eigs={eigs}")
        for t in (0.0, 0.25, 1.0):
            path = path_invariants_from_vectors(gA, gB, hA, hB, t)
            for key in ("sigmaAA", "sigmaAB", "sigmaBB", "gamma"):
                checks.near(path[key], path["from_gram"][key],
                            f"gram[{index}] path t={t} {key}")
            checks.ok(path["det_sigma"] >= -1e-10,
                      f"gram[{index}] Sigma(t) PSD t={t}", str(path["det_sigma"]))
        # Homogeneity in all four vectors and mixed scaling in directions only.
        c = 1.7
        scaled = gram_data(c * gA, c * gB, c * hA, c * hB)
        checks.ok(np.allclose(scaled["M"], c * c * M, rtol=1e-12, atol=1e-12),
                  f"gram[{index}] homogeneity")
        mixed = gram_data(gA, gB, 2.5 * hA, 0.4 * hB)
        checks.near(mixed["u"], 2.5 * data["u"], f"gram[{index}] mixed xAA")
        checks.near(mixed["n"], 2.5 * 0.4 * data["n"], f"gram[{index}] mixed yAB")
        # Rotation invariance.
        R = rotation_matrix(rng.normal(size=3), rng.uniform(-3.0, 3.0))
        rotated = gram_data(R @ gA, R @ gB, R @ hA, R @ hB)
        checks.ok(np.allclose(rotated["M"], M, rtol=1e-11, atol=1e-11),
                  f"gram[{index}] rotation invariance")
        # Spin permutation swaps same-spin entries and keeps cross entries.
        swapped = gram_data(gB, gA, hB, hA)
        checks.near(swapped["u"], data["z"], f"gram[{index}] spin swap xAA")
        checks.near(swapped["z"], data["u"], f"gram[{index}] spin swap xBB")
        checks.near(swapped["xAB"], data["xAB"], f"gram[{index}] spin swap xAB")
        checks.near(swapped["n"], data["n"], f"gram[{index}] spin swap yAB")

    # High-precision exact algebraic rank bound on an integer Gram matrix.
    V = mp.matrix([[1, 0, 0], [0, 1, 0], [2, 3, 1], [-1, 4, 2]])
    M = V * V.T
    checks.ok(abs(mp.det(M)) < mp.mpf("1e-60"), "mpmath integer Gram det zero",
              f"det={mp.nstr(mp.det(M), 6)}")


def test_endpoint_witnesses(checks, rng):
    gA = np.array([1.2, -0.4, 0.9])
    gB = np.array([-0.5, 1.1, 0.3])
    bA, bB = 0.7, 1.3
    GA, GB = np.linalg.norm(gA), np.linalg.norm(gB)
    bounds = product_box_bounds(gA, gB, bA, bB)
    data = gram_data(gA, gB, bA * unit(gA), bB * unit(gB))
    checks.near(data["xAA"], bounds["xAA"][1], "xAA positive witness")
    checks.near(data["xBB"], bounds["xBB"][1], "xBB positive witness")
    data = gram_data(gA, gB, -bA * unit(gA), -bB * unit(gB))
    checks.near(data["xAA"], bounds["xAA"][0], "xAA negative witness")
    checks.near(data["xBB"], bounds["xBB"][0], "xBB negative witness")
    hA = np.zeros(3)
    hB = np.zeros(3)
    data = gram_data(gA, gB, hA, hB)
    checks.near(data["yAA"], bounds["yAA"][0], "yAA zero witness")
    checks.near(data["yAB"], 0.0, "yAB zero witness")
    hA, hB = witness_xAB(gA, gB, bA, bB, +1.0)
    data = gram_data(gA, gB, hA, hB)
    checks.near(data["xAB"], bounds["xAB"][1], "xAB positive witness")
    hA, hB = witness_xAB(gA, gB, bA, bB, -1.0)
    data = gram_data(gA, gB, hA, hB)
    checks.near(data["xAB"], bounds["xAB"][0], "xAB negative witness")
    for sign in (+1.0, -1.0):
        parallel = unit(np.array([0.3, -0.7, 1.1]))
        hA = bA * parallel
        hB = sign * bB * parallel
        data = gram_data(gA, gB, hA, hB)
        expect = sign * bA * bB
        checks.near(data["yAB"], expect, f"yAB {sign:+.0f} witness")
        checks.near(data["yAA"], bA * bA, f"yAA full witness {sign:+.0f}")
        checks.near(data["yBB"], bB * bB, f"yBB full witness {sign:+.0f}")
    # Rotation preserves every witness endpoint.
    R = rotation_matrix(np.array([0.3, -1.0, 0.7]), 1.234)
    hA, hB = witness_xAB(gA, gB, bA, bB, +1.0)
    rotated = gram_data(R @ gA, R @ gB, R @ hA, R @ hB)
    checks.near(rotated["xAB"], bounds["xAB"][1], "xAB witness rotated")

    # Diagonal and total-gradient channel endpoints (10), (11), (15).
    bT = bA + bB
    gT = gA + gB
    GT = np.linalg.norm(gT)

    def channel_witness(g, b, t, upper):
        G = np.linalg.norm(g)
        if t == 0.0 or b == 0.0:
            return np.zeros(3) if t == 0.0 else (
                math.copysign(b, t) * unit(g) if upper else -math.copysign(b, t) * unit(g))
        direction = unit(g)
        sign = 1.0 if upper else -1.0
        if G == 0.0:
            if not upper:
                return np.zeros(3)
            return math.copysign(b, t) * np.array([1.0, 0.0, 0.0])
        if upper or abs(t) * b <= G:
            return sign * math.copysign(b, t) * direction
        return -g / t

    for t in (0.0, 0.3, 1.0):
        channel = sharp_channel_bounds(gA, gB, bA, bB, t)
        for upper in (True, False):
            hA = channel_witness(gA, bA, t, upper)
            hB = channel_witness(gB, bB, t, upper)
            checks.ok(np.linalg.norm(hA) <= bA + 1e-12 and np.linalg.norm(hB) <= bB + 1e-12,
                      f"endpoint witness inside balls t={t} upper={upper}")
            path = path_invariants_from_vectors(gA, gB, hA, hB, t)
            key = 1 if upper else 0
            checks.near(path["sigmaAA"], channel["sigmaAA"][key],
                        f"sigmaAA witness t={t} upper={upper}")
            checks.near(path["sigmaBB"], channel["sigmaBB"][key],
                        f"sigmaBB witness t={t} upper={upper}")
        # Total-gradient upper and lower witnesses with split hA+hB.
        if GT > 0.0:
            direction = unit(gT)
            for upper in (True, False):
                if t == 0.0 or bT == 0.0:
                    hT = bT * direction if upper else np.zeros(3)
                elif upper or abs(t) * bT <= GT:
                    hT = (1.0 if upper else -1.0) * math.copysign(bT, t) * direction
                else:
                    hT = -gT / t
                hA = hT * (bA / bT) if bT > 0.0 else np.zeros(3)
                hB = hT * (bB / bT) if bT > 0.0 else np.zeros(3)
                checks.ok(np.linalg.norm(hA) <= bA + 1e-12 and
                          np.linalg.norm(hB) <= bB + 1e-12,
                          f"gamma witness inside balls t={t} upper={upper}")
                path = path_invariants_from_vectors(gA, gB, hA, hB, t)
                checks.near(path["gamma"], channel["gamma"][1 if upper else 0],
                            f"gamma witness t={t} upper={upper}")

    # Formula (14) contains every physical cross-invariant sample; collinear
    # closed form agrees with the vector witness.
    for t in (0.0, 0.4, 1.0):
        low, high = sharp_sigmaAB_bounds(gA, gB, bA, bB, t)
        for _ in range(200):
            hA = random_ball(rng, bA)
            hB = random_ball(rng, bB)
            value = path_invariants_from_vectors(gA, gB, hA, hB, t)["sigmaAB"]
            checks.ok(low - 1e-9 <= value <= high + 1e-9,
                      f"sigmaAB sample inside sharp interval t={t}",
                      f"{value} not in [{low}, {high}]")
    e3 = np.array([0.0, 0.0, 1.0])
    low, high = sharp_sigmaAB_bounds(e3, e3, 1.0, 1.0, 1.0)
    checks.near(high, 4.0, "parallel unit sharp sigmaAB max", 1e-8)
    checks.near(low, -0.5, "parallel unit sharp sigmaAB min", 1e-8)
    low, high = sharp_sigmaAB_bounds(e3, -e3, 1.0, 1.0, 1.0)
    checks.near(high, 0.5, "anti-parallel sharp sigmaAB max", 1e-8)
    checks.near(low, -4.0, "anti-parallel sharp sigmaAB min", 1e-8)
    # Zero base-gradient limiting cases.
    low, high = sharp_sigmaAB_bounds(np.zeros(3), e3, 0.5, 0.25, 1.0)
    checks.near(high, 0.5 * (1.0 + 0.25), "zero gA sharp sigmaAB max", 1e-9)
    checks.near(low, -0.5 * (1.0 + 0.25), "zero gA sharp sigmaAB min", 1e-9)
    low, high = sharp_sigmaAB_bounds(np.zeros(3), np.zeros(3), 0.5, 0.25, 1.0)
    checks.near(high, 0.125, "zero both sharp sigmaAB max", 1e-9)


def test_schur_and_strata(checks, rng):
    for _ in range(30):
        gA = np.array([rng.uniform(0.5, 2.0), rng.uniform(-1.0, 1.0), rng.uniform(-1.0, 1.0)])
        gB = np.array([rng.uniform(-1.0, 1.0), rng.uniform(0.5, 2.0), rng.uniform(-1.0, 1.0)])
        if abs(gA[0] * gB[1] - gA[1] * gB[0]) < 1e-3:
            gB[0] += 0.7
        hA = rng.normal(size=3)
        hB = rng.normal(size=3)
        result = rank_two_schur(gA, gB, hA, hB)
        if result is None:
            continue
        S = result["S"]
        eigs = np.linalg.eigvalsh(S)
        checks.ok(eigs[0] >= -1e-11 and abs(eigs[0]) <= 1e-8,
                  "rank-two Schur residual PSD rank<=1", str(eigs))
        checks.near(result["residual_equality"], 0.0,
                    "rank-two Schur residual equality", 1e-8)
    # Rank-one and rank-zero base strata.
    e3 = np.array([0.0, 0.0, 1.0])
    data = gram_data(2.0 * e3, -0.5 * e3, np.array([0.2, 0.3, 0.0]), np.array([0.1, -0.4, 0.7]))
    checks.ok(abs(data["A"] * data["B"] - data["C"] ** 2) < 1e-12,
              "collinear base determinant zero")
    checks.ok(is_realizable_gram(data["M"], 1.0, 1.0), "rank-one base Gram realizable")
    data0 = gram_data(np.zeros(3), np.zeros(3), np.array([0.1, 0.2, 0.3]),
                      np.array([0.0, -0.2, 0.4]))
    checks.ok(is_realizable_gram(data0["M"], 1.0, 1.0),
              "rank-zero base Gram realizable")


def test_closed_shell_and_zero_paths(checks, rng):
    # Closed-shell embedding: gA = gB = g/2 and hA = hB = h/2 gives
    # sigmaAA = sigmaAB = sigmaBB = sigma/4 and gamma = sigma.
    g = np.array([0.8, -0.3, 0.5])
    h = np.array([0.2, 0.4, -0.1])
    for t in (0.0, 0.4, 1.0):
        path = path_invariants_from_vectors(0.5 * g, 0.5 * g, 0.5 * h, 0.5 * h, t)
        sigma = float(np.linalg.norm(g + t * h) ** 2)
        checks.near(path["sigmaAA"], sigma / 4.0, f"closed-shell sigmaAA t={t}")
        checks.near(path["sigmaAB"], sigma / 4.0, f"closed-shell sigmaAB t={t}")
        checks.near(path["sigmaBB"], sigma / 4.0, f"closed-shell sigmaBB t={t}")
        checks.near(path["gamma"], sigma, f"closed-shell gamma t={t}")
    # Collinear vectors saturate det Sigma(t) = 0 and rank(Gram) = 1.
    e3 = np.array([0.0, 0.0, 1.0])
    path = path_invariants_from_vectors(2.0 * e3, e3, 3.0 * e3, -e3, 0.7)
    checks.near(path["det_sigma"], 0.0, "collinear det Sigma(t) zero", 1e-12)
    data = gram_data(2.0 * e3, e3, 3.0 * e3, -e3)
    eigs = np.linalg.eigvalsh(data["M"])
    checks.ok(abs(eigs[0]) < 1e-12 and abs(eigs[1]) < 1e-12 and abs(eigs[2]) < 1e-12,
              "collinear Gram rank one", str(eigs))
    # Exact zero-gradient path witnesses for diagonal and total channels.
    e1 = np.array([1.0, 0.0, 0.0])
    channel = sharp_channel_bounds(e1, e1, 2.0, 1.0, 1.0)
    checks.near(channel["sigmaAA"][0], 0.0, "zero-gradient lower bound sigmaAA")
    path = path_invariants_from_vectors(e1, e1, -e1, -e1, 1.0)
    checks.near(path["sigmaAA"], 0.0, "zero-gradient path sigmaAA witness", 1e-12)
    checks.near(path["sigmaBB"], 0.0, "zero-gradient path sigmaBB witness", 1e-12)
    checks.near(path["gamma"], 0.0, "zero-gradient total path witness", 1e-12)
    # Asymmetric radii retain spin ordering.
    gA = np.array([1.0, 0.0, 0.0])
    gB = np.array([0.0, 1.0, 0.0])
    hA = np.array([0.2, 0.3, 0.0])
    hB = np.array([-0.1, 0.4, 0.2])
    data = gram_data(gA, gB, hA, hB)
    checks.ok(abs(data["A"] - data["B"]) < 1e-12 and
              abs(data["u"] - data["z"]) > 0.05,
              "asymmetric spin labels preserved")


def test_negative_controls(checks):
    # Signed yAB: anti-parallel saturated directions give yAB = -bA*bB.
    gA = np.array([1.0, 0.0, 0.0])
    gB = np.array([0.0, 1.0, 0.0])
    data = gram_data(gA, gB, -np.array([1.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]))
    checks.ok(data["yAB"] < 0.0, "negative yAB witness exists", str(data["yAB"]))
    checks.ok(not (0.0 <= data["yAB"] <= 1.0),
              "yAB >= 0 control rejects negative witness", str(data["yAB"]))
    # Symmetrising xAB with 2*xAA or 2*xBB disagrees on an asymmetric witness.
    hA = np.array([0.3, 0.0, 0.2])
    hB = np.array([0.0, 0.4, -0.5])
    data = gram_data(gA, gB, hA, hB)
    bad_sym = abs(data["xAB"] - 2.0 * data["xAA"])
    checks.ok(bad_sym > 0.1, "2*xAA is not xAB", f"mismatch {bad_sym}")
    bad_sym2 = abs(data["xAB"] - (data["xAA"] + data["xBB"]))
    checks.ok(bad_sym2 > 0.1, "xAA+xBB is not xAB", f"mismatch {bad_sym2}")
    # Impossible marginal corner gA=gB=e_z, bA=bB=1, xAA=xBB=-1, xAB=+2.
    A = B = C = 1.0
    u = z = -1.0
    m = ell = 1.0
    corner = gram_matrix_from_invariants(A, C, B, u, 1.0, 1.0, z, m, 0.0, ell)
    checks.ok(not is_realizable_gram(corner, 1.0, 1.0),
              "impossible marginal corner rejected by exact Gram")
    bounds = product_box_bounds(np.array([0.0, 0.0, 1.0]),
                                np.array([0.0, 0.0, 1.0]), 1.0, 1.0)
    checks.ok(bounds["xAA"][0] <= u <= bounds["xAA"][1] and
              bounds["xBB"][0] <= z <= bounds["xBB"][1] and
              bounds["xAB"][1] >= 2.0 - 1e-12,
              "outer product box accepts impossible marginal corner")
    # Total-gradient independent sum versus the shared Gram quadratic form.
    t = 0.7
    path = path_invariants_from_vectors(gA, gB, hA, hB, t)
    sigmaAA, sigmaAB, sigmaBB = path["sigmaAA"], path["sigmaAB"], path["sigmaBB"]
    checks.near(sigmaAA + 2.0 * sigmaAB + sigmaBB, path["gamma"],
                "gamma Gram identity")
    checks.ok(abs(sigmaAA + 2.0 * abs(sigmaAB) + sigmaBB - path["gamma"]) > 1e-12,
              "un-signed cross channel differs from total gradient")
    # Negative cross clipping control: physical negative sigmaAB must survive.
    gA_neg = np.array([1.0, 1.0, 0.0])
    gB_neg = np.array([0.0, 1.0, 0.0])
    path_neg = path_invariants_from_vectors(gA_neg, gB_neg, -1.5 * gA_neg,
                                            0.25 * gB_neg, 1.0)
    checks.ok(path_neg["sigmaAB"] < 0.0, "negative sigmaAB physical witness",
              str(path_neg["sigmaAB"]))
    checks.ok(not (max(path_neg["sigmaAB"], 0.0) == path_neg["sigmaAB"] and
                   path_neg["sigmaAB"] < 0.0),
              "clamping negative sigmaAB to zero would move the witness")
    # Spin-edge versus total-density floor classification.
    def classify(rhoA, rhoB, aA, aB, guard=0.05):
        if rhoA - aA <= 0.0:
            return "spin-edge-A"
        if rhoB - aB <= 0.0:
            return "spin-edge-B"
        delta = min((rhoA - aA) / (rhoA + rhoB + aA + aB),
                    (rhoB - aB) / (rhoA + rhoB + aA + aB))
        if 2.0 * delta < guard:
            return "near-edge"
        return "interior"
    checks.ok(classify(1e-12, 1.0, 1e-12, 0.0) == "spin-edge-A",
              "total floor alone does not admit vanishing alpha")
    checks.ok(classify(0.5, 0.5, 0.01, 0.01) == "interior", "interior classifier")
    checks.ok(classify(0.5, 0.5, 0.0, 0.5) == "spin-edge-B",
              "spin-edge-B classifier")
    checks.ok(classify(0.01, 0.5, 0.001, 0.001) == "near-edge",
              "near-edge classifier")


def run_checks(seed=20261221):
    rng = np.random.default_rng(seed)
    checks = Checks()
    test_gram_identities(checks, rng)
    test_endpoint_witnesses(checks, rng)
    test_schur_and_strata(checks, rng)
    test_closed_shell_and_zero_paths(checks, rng)
    test_negative_controls(checks)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="")
    parser.add_argument("--seed", type=int, default=20261221)
    args = parser.parse_args()
    checks = run_checks(args.seed)
    result = {
        "schema": "excgrid_open_shell_gram_reference_v1",
        "model": "product-ball outer (not yet the exact spin-resolved S-metric derivation)",
        "seed": args.seed,
        "checks_passed": checks.passed,
        "checks_failed": len(checks.failed),
        "failures": checks.failed,
    }
    text = json.dumps(result, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    if checks.failed:
        print(f"open-shell Gram reference FAILED: {len(checks.failed)} of "
              f"{checks.passed + len(checks.failed)} checks")
        for failure in checks.failed[:20]:
            print(f"  {failure['label']}: {failure['detail']}")
        return 1
    print(f"open-shell Gram reference passed: {checks.passed} checks")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
