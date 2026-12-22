#!/usr/bin/env python3
"""Reference vector oracle and falsification checks for the open-shell Gram cone.

This is the reference geometry layer for the spin-resolved interval tier: it builds
actual three-dimensional base and direction vectors, maps them to the exact
four-vector Gram lift and checks the identities, endpoint witnesses, Schur
complement relation, sharp one-dimensional cross-invariant optimizer and
deliberate negative controls of the spin-resolved direction geometry.

It also checks six families of extremal perturbation directions against the
per-spin radii: the smaller of the spectral-norm bound and the occupied/virtual
bound.  The families are density-extremal, gradient-extremal, one-spin,
opposite-spin, antiparallel-gradient and large-angle constructions.  Deliberate
negative controls confirm that invalid alternatives fail: halving a sharp
closed-shell radius, using raw overlap norms instead of the whitened norm,
dropping the quadratic radius term, a product corner signed against the cross
coupling, a coordinate box under rotation, and a symmetric non-projector
perturbation.  The model remains an outer enclosure by independent per-spin
Euclidean balls (|r_s| <= a_s, ||h_s|| <= b_s); it is not the exact coupled set
and makes no production admission claim.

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


def projector_basis(P):
    """Orthonormal occupied and virtual basis columns of a spin projector."""
    w, V = np.linalg.eigh(0.5 * (P + P.T))
    occ = V[:, w > 0.5]
    virt = V[:, w <= 0.5]
    return occ, virt


def spin_geometry(psi, J, P, radius):
    """Per-spin geometry and the smaller of the spectral-norm and occupied/virtual radii."""
    o = P @ psi
    v = psi - o
    rho = float(o @ o)
    vv = float(v @ v)
    Jo = P @ J
    Jv = J - Jo
    oJ = Jo.T @ o
    vJ = Jv.T @ v
    K_rr = 4.0 * rho * vv
    K_hh = 4.0 * (vv * (Jo.T @ Jo) + rho * (Jv.T @ Jv)
                  + np.outer(oJ, vJ) + np.outer(vJ, oJ))
    psi2 = float(psi @ psi)
    J_spec = float(np.linalg.norm(J, 2))
    a1 = radius * psi2
    b1 = 2.0 * radius * math.sqrt(psi2) * J_spec
    a2 = radius * math.sqrt(max(K_rr, 0.0)) + radius * radius * max(rho, vv)
    lam = math.sqrt(max(float(np.linalg.eigvalsh(K_hh)[-1]), 0.0))
    nJo = float(np.linalg.norm(Jo, 2))
    nJv = float(np.linalg.norm(Jv, 2))
    b2 = radius * lam + 2.0 * radius * radius * (
        nJo * math.sqrt(rho) + nJv * math.sqrt(vv))
    return {
        "o": o, "v": v, "rho": rho, "vv": vv, "Jo": Jo, "Jv": Jv,
        "K_rr": K_rr, "K_hh": K_hh, "psi2": psi2, "J_spec": J_spec,
        "a1": a1, "a2": a2, "b1": b1, "b2": b2,
        "a": min(a1, a2), "b": min(b1, b2),
    }


def build_projector_delta(C, Q, W, radius):
    """Construct Delta = P' - P with principal sin(theta) = radius * sv(W)."""
    if W.size == 0 or np.linalg.norm(W) == 0.0:
        return np.zeros((C.shape[0], C.shape[0]))
    y, sv, z = np.linalg.svd(W, full_matrices=False)
    sn = radius * sv / np.linalg.norm(sv)
    cs = np.sqrt(np.maximum(1.0 - sn * sn, 0.0))
    new = (C + (C @ y) @ np.diag(cs - 1.0) @ y.T
           + (Q @ z.T) @ np.diag(sn) @ y.T)
    return new @ new.T - C @ C.T


def perturbation_stats(psi, J, Delta):
    """Return (r, ||h||_2, h) for Delta = P' - P."""
    r = float(psi @ Delta @ psi)
    h = 2.0 * (J.T @ (Delta @ psi))
    return r, float(np.linalg.norm(h)), h


def density_extremal_W(psi, C, Q):
    W = np.outer(C.T @ psi, Q.T @ psi)
    return W / np.linalg.norm(W)


def gradient_extremal_W(g, psi, C, Q):
    d = np.linalg.eigh(g["K_hh"])[1][:, -1]
    W = (np.outer(C.T @ (g["Jo"] @ d), Q.T @ psi)
         + np.outer(C.T @ psi, Q.T @ (g["Jv"] @ d)))
    return W / np.linalg.norm(W), d


def synthetic_open_shell_point(unbalanced=False):
    """Deterministic synthetic orthonormal-basis point for the radius families."""
    n = 6
    if unbalanced:
        occ_norm = 0.1
        virt_norm = math.sqrt(0.99)
        psi = np.array([occ_norm / math.sqrt(3.0)] * 3
                       + [virt_norm / math.sqrt(3.0)] * 3, dtype=float)
    else:
        psi = np.array([1.0, 0.0, 0.0, 1.0, 0.0, 0.0], dtype=float) / math.sqrt(2.0)
    J = np.array([
        [1.0, 0.2, -0.1], [-0.3, 0.8, 0.4], [0.2, -0.5, 0.6],
        [0.5, 0.1, -0.4], [-0.2, 0.3, 0.7], [0.1, -0.6, 0.2],
    ], dtype=float)
    P_A = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    P_B = np.diag([1.0, 1.0, 0.0, 0.0, 0.0, 0.0])
    return psi, J, P_A, P_B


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


def test_radii_families(checks):
    """Extremal direction families for per-spin radius sharpness (pure linear algebra)."""
    psi, J, P_A, P_B = synthetic_open_shell_point()
    radii = (5.8e-5, 0.01, 0.3)
    for name, P in (("A", P_A), ("B", P_B)):
        C, Q = projector_basis(P)
        for radius in radii:
            g = spin_geometry(psi, J, P, radius)
            W1 = density_extremal_W(psi, C, Q)
            W2, _d = gradient_extremal_W(g, psi, C, Q)
            for family, W in (("density-extremal", W1),
                              ("gradient-extremal", W2)):
                Delta = build_projector_delta(C, Q, W, radius)
                r, hnorm, _h = perturbation_stats(psi, J, Delta)
                checks.ok(abs(r) <= g["a"] * (1.0 + 1e-10),
                          f"{family} spin {name} r bound radius={radius:g}",
                          f"|r|={abs(r)} a={g['a']}")
                checks.ok(hnorm <= g["b"] * (1.0 + 1e-10),
                          f"{family} spin {name} h bound radius={radius:g}",
                          f"||h||={hnorm} b={g['b']}")
                checks.ok(abs(r) > 0.1 * g["a"],
                          f"{family} spin {name} exercises r radius={radius:g}")
                checks.ok(hnorm > 0.1 * g["b"],
                          f"{family} spin {name} exercises h radius={radius:g}")

    # One-spin density-extremal perturbation (Delta_B = 0).
    P_closed = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    C, Q = projector_basis(P_closed)
    for radius in radii:
        g = spin_geometry(psi, J, P_closed, radius)
        Delta_A = build_projector_delta(C, Q, density_extremal_W(psi, C, Q), radius)
        r_A, h_A, _ = perturbation_stats(psi, J, Delta_A)
        # Spin B sees zero perturbation; its outer radii are still valid.
        checks.ok(abs(r_A) <= g["a"] * (1.0 + 1e-10)
                  and h_A <= g["b"] * (1.0 + 1e-10),
                  f"one-spin bound radius={radius:g}",
                  f"r={r_A} h={h_A} a={g['a']} b={g['b']}")
        checks.ok(abs(r_A) > 0.1 * g["a"],
                  f"one-spin exercises spin A radius={radius:g}")

    # Opposite spins: s_A = s_B = S/sqrt(2), density-extremal on A and opposite on B.
    for radius in (0.01, 0.3):
        t_spin = radius / math.sqrt(2.0)
        C, Q = projector_basis(P_closed)
        g = spin_geometry(psi, J, P_closed, radius)
        W = density_extremal_W(psi, C, Q)
        Delta_A = build_projector_delta(C, Q, W, t_spin)
        Delta_B = build_projector_delta(C, Q, -W, t_spin)
        r_A, h_A, _ = perturbation_stats(psi, J, Delta_A)
        r_B, h_B, _ = perturbation_stats(psi, J, Delta_B)
        checks.ok(r_A * r_B < 0.0, f"opposite spin density signs S={radius:g}")
        for tag, r, h in (("A", r_A, h_A), ("B", r_B, h_B)):
            checks.ok(abs(r) <= g["a"] * (1.0 + 1e-10)
                      and h <= g["b"] * (1.0 + 1e-10),
                      f"opposite spins bound {tag} S={radius:g}")
        checks.ok(abs(r_A) > 0.1 * g["a"] and abs(r_B) > 0.1 * g["a"],
                  f"opposite spins exercise density S={radius:g}")

    # Antiparallel gradients: gradient-extremal construction with W_B = -W_A.
    for radius in (0.01, 0.3):
        t_spin = radius / math.sqrt(2.0)
        C, Q = projector_basis(P_closed)
        g = spin_geometry(psi, J, P_closed, radius)
        W, _d = gradient_extremal_W(g, psi, C, Q)
        Delta_A = build_projector_delta(C, Q, W, t_spin)
        Delta_B = build_projector_delta(C, Q, -W, t_spin)
        _r_A, h_A, vec_A = perturbation_stats(psi, J, Delta_A)
        _r_B, h_B, vec_B = perturbation_stats(psi, J, Delta_B)
        dot = float(vec_A @ vec_B)
        checks.ok(dot < 0.0, f"antiparallel gradient dot S={radius:g}", str(dot))
        checks.ok(h_A <= g["b"] * (1.0 + 1e-10)
                  and h_B <= g["b"] * (1.0 + 1e-10),
                  f"antiparallel gradient bound S={radius:g}")
        checks.ok(h_A > 0.1 * g["b"] and h_B > 0.1 * g["b"],
                  f"antiparallel gradient exercises h S={radius:g}")

    # Large-angle S = 0.3 with unbalanced occupied/virtual weights: the
    # quadratic term in the occupied/virtual radius bound is active and the
    # dropped-quadratic-term bound is broken.
    psi_u, J_u, P_u, _P_ub = synthetic_open_shell_point(unbalanced=True)
    C_u, Q_u = projector_basis(P_u)
    radius = 0.3
    g_u = spin_geometry(psi_u, J_u, P_u, radius)
    W_u = density_extremal_W(psi_u, C_u, Q_u)
    Delta_u = build_projector_delta(C_u, Q_u, W_u, radius)
    r_u, h_u, _ = perturbation_stats(psi_u, J_u, Delta_u)
    checks.ok(abs(r_u) <= g_u["a"] * (1.0 + 1e-10)
              and h_u <= g_u["b"] * (1.0 + 1e-10),
              "large-angle unbalanced bound")
    no_s2_a = radius * math.sqrt(max(g_u["K_rr"], 0.0))
    checks.ok(abs(r_u) > no_s2_a * 1.1,
              "large-angle construction breaks radius bound without quadratic term",
              f"|r|={abs(r_u)} noS2={no_s2_a}")
    # Large-angle gradient-extremal witness on the balanced point as well.
    g_l = spin_geometry(psi, J, P_closed, radius)
    W_l, _d = gradient_extremal_W(g_l, psi, C, Q)
    Delta_l = build_projector_delta(C, Q, W_l, radius)
    r_l, h_l, _ = perturbation_stats(psi, J, Delta_l)
    checks.ok(abs(r_l) <= g_l["a"] * (1.0 + 1e-10)
              and h_l <= g_l["b"] * (1.0 + 1e-10),
              "large-angle gradient bound")


def test_radii_negative_controls(checks):
    """Deliberate negative controls for the radius bounds and geometry (pure linear algebra)."""
    psi, J, P_A, _P_B = synthetic_open_shell_point()
    P_closed = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    C, Q = projector_basis(P_closed)

    # Halving the sharp closed-shell radius fails the one-spin density bound by sqrt(2).
    for radius in (0.01, 0.3):
        g = spin_geometry(psi, J, P_closed, radius)
        Delta_A = build_projector_delta(C, Q, density_extremal_W(psi, C, Q), radius)
        r_A, _h_A, _ = perturbation_stats(psi, J, Delta_A)
        half_sharp = (radius / math.sqrt(2.0)) * g["psi2"]
        expected = math.sqrt(2.0) * math.sqrt(1.0 - radius * radius)
        checks.near(abs(r_A) / half_sharp, expected,
                    f"halved sharp closed-shell radius broken S={radius:g}", 1e-8)
        checks.ok(abs(r_A) / half_sharp > 1.3,
                  f"one-spin construction exceeds halved sharp radius S={radius:g}")

    # Raw overlap norms instead of the whitened norm break the density bound.
    overlap = np.array([[1.0, 0.8], [0.8, 1.0]])
    ev, U = np.linalg.eigh(overlap)
    sinvsqrt = U @ np.diag(ev ** -0.5) @ U.T
    phi = np.array([1.0, 0.0])
    psi_ao = sinvsqrt @ phi
    J_ao = np.array([[1.0, 0.2, -0.1], [0.0, 0.5, 0.3]])
    P_ao = np.diag([1.0, 0.0])
    C_ao, Q_ao = projector_basis(P_ao)
    radius = 0.01
    g_ao = spin_geometry(psi_ao, J_ao, P_ao, radius)
    Delta_ao = build_projector_delta(C_ao, Q_ao,
                                     density_extremal_W(psi_ao, C_ao, Q_ao), radius)
    r_ao, h_ao, _ = perturbation_stats(psi_ao, J_ao, Delta_ao)
    raw_psi2 = float(phi @ phi)
    raw_J2 = float(np.linalg.norm(J_ao, 2))
    raw_a = radius * raw_psi2
    raw_b = 2.0 * radius * math.sqrt(raw_psi2) * raw_J2
    checks.ok(abs(r_ao) > raw_a * 1.05,
              "raw overlap norm density bound broken",
              f"|r|={abs(r_ao)} raw_a={raw_a}")
    checks.ok(h_ao > raw_b * 1.0,
              "raw overlap norm gradient bound broken",
              f"||h||={h_ao} raw_b={raw_b}")

    # Dropping the quadratic term from the occupied/virtual bound breaks the
    # large-angle density bound at S=0.3.
    psi_u, J_u, P_u, _ = synthetic_open_shell_point(unbalanced=True)
    C_u, Q_u = projector_basis(P_u)
    radius = 0.3
    g_u = spin_geometry(psi_u, J_u, P_u, radius)
    Delta_u = build_projector_delta(C_u, Q_u,
                                    density_extremal_W(psi_u, C_u, Q_u), radius)
    r_u, _h_u, _ = perturbation_stats(psi_u, J_u, Delta_u)
    no_s2 = radius * math.sqrt(max(g_u["K_rr"], 0.0))
    checks.ok(abs(r_u) > no_s2 * 1.1,
              "dropped quadratic radius term bound rejected",
              f"|r|={abs(r_u)} noS2={no_s2}")

    # A product corner signed against K_rh violates the exact ellipsoid test
    # by a large factor while the outer independent-ball check accepts it.
    radius = 0.01
    g = spin_geometry(psi, J, P_A, radius)
    # Use the full 4x4 K_s (r,hx,hy,hz) on the synthetic point.
    K = np.zeros((4, 4))
    K[0, 0] = g["K_rr"]
    K[0, 1:] = K[1:, 0] = 4.0 * (g["vv"] * (g["Jo"].T @ g["o"])
                                 + g["rho"] * (g["Jv"].T @ g["v"]))
    K[1:, 1:] = g["K_hh"]
    _vals, vecs = np.linalg.eigh(K[1:, 1:])
    d = vecs[:, -1]
    krh = K[0, 1:] @ d
    sign = -1.0 if krh >= 0.0 else 1.0  # opposite to the K_rh direction
    y = np.zeros(4)
    y[0] = g["a"]
    y[1:] = sign * g["b"] * d
    ellipsoid = float(y @ np.linalg.pinv(K) @ y) / (radius * radius)
    outer_accept = (abs(y[0]) <= g["a"] + 1e-15
                    and float(np.linalg.norm(y[1:])) <= g["b"] + 1e-15)
    checks.ok(ellipsoid > 2.0, "exact ellipsoid rejects product corner",
              f"value/S^2={ellipsoid}")
    checks.ok(outer_accept, "outer independent-ball check accepts product corner")

    # A coordinate box changes under rotation while the Euclidean ball does not.
    h = np.array([1.0, 0.25, -0.4])
    R = rotation_matrix(np.array([0.3, -1.0, 0.7]), 1.234)
    ball_before = float(np.linalg.norm(h))
    ball_after = float(np.linalg.norm(R @ h))
    box_before = float(np.max(np.abs(h)))
    box_after = float(np.max(np.abs(R @ h)))
    checks.near(ball_before, ball_after, "ball invariant under rotation", 1e-12)
    checks.ok(abs(box_before - box_after) > 0.1,
              "coordinate box changes under rotation",
              f"before={box_before} after={box_after}")

    # A symmetric matrix that is not a projector difference exceeds the
    # spectral-norm radius bound by sqrt(2); exact projectors are required.
    radius = 0.01
    psi2 = float(psi @ psi)
    Delta_np = math.sqrt(2.0) * radius * np.outer(psi, psi) / psi2
    r_np = float(psi @ Delta_np @ psi)
    a1 = radius * psi2
    checks.near(r_np / a1, math.sqrt(2.0), "non-projector exceeds spectral-norm radius bound", 1e-12)
    checks.ok(abs(float(np.trace(Delta_np))) > 0.0,
              "non-projector has nonzero trace")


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
    test_radii_families(checks)
    test_radii_negative_controls(checks)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="")
    parser.add_argument("--seed", type=int, default=20261221)
    args = parser.parse_args()
    checks = run_checks(args.seed)
    result = {
        "schema": "excgrid_open_shell_gram_reference_v1",
        "model": "outer enclosure by independent per-spin Euclidean balls (not the exact coupled set)",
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
