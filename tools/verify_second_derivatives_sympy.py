#!/usr/bin/env python3
"""The SymPy second-derivative cross-check: the .ey energy differentiated
independently and compared entry by entry with the probe's materialised matrix.

The probe's `second <name> <point>` mode prints one JSON Lines record per point
with the materialised second-derivative matrix in the contract's packed
upper-triangle order, every entry printed.  This script builds the same matrix
from the energy defined in xc_defs (transcribed below, one function per kernel,
with its source line), evaluates it at 40-digit mpmath precision and compares

    |H_cpp - H_sympy| <= max(1e-14, 1e-12 * |H_sympy|)

entry by entry, naming the worst entry.  What it certifies is the .ey
expression and its differentiation, not the physics: a wrong energy that both
sides share would pass unchanged.

A kernel whose energy is not transcribed here is reported NOT CHECKED in the
coverage table; it is never silently skipped.

EXCGRID_TEST_CORRUPT_D2=1 perturbs one probe entry; the run must then fail
(the broken-entry control).

Usage: python3 tools/verify_second_derivatives_sympy.py [--probe PATH]
"""

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile

import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

RELATIVE = sp.Rational(1, 10**12)
ABSOLUTE = sp.Rational(1, 10**14)
DPS = 40

# The numeric route evaluates the spin-channel correlations at rho = 0, where
# the PBE piece's TINY denominators reach ~1e48 and cancel to ~1e-2, and the
# energy's fourth derivatives reach ~1e11: the differentiation runs at 120
# digits with steps 1e-9 / 5e-10, where truncation is ~1e-25 and round-off
# ~1e-50 -- far below the 1e-12 cell bar.
NUMERIC_DPS = 120

# The .ey constants (xc_defs/excgrid_defs.ys).
TINY = sp.Rational(1, 10**16)
CX = sp.Rational(3, 4) * (6 / sp.pi) ** sp.Rational(1, 3)
D2FZ0 = sp.Rational(4, 9) / (2 ** sp.Rational(1, 3) - 1)

rhoA, rhoB = sp.symbols("rhoA rhoB", positive=True)
sigmaAa, sigmaAb, sigmaBb = sp.symbols("sigmaAa sigmaAb sigmaBb", nonnegative=True)
tauA, tauB = sp.symbols("tauA tauB", nonnegative=True)

# Per-cell tolerance overrides, each with the measured reason.  The default is
# relative 1e-12 / absolute 1e-14.  P86's six sigma-sigma cells are the
# generically differentiated gradient term, and their double evaluation carries
# cancellation noise against SymPy's exact 40-digit value: measured 2026-12-01,
# worst 7.4e-12 relative at the dilute point.  The cells are checked, not
# exempted; only their bound is 1e-10.
CELL_TOLERANCES = {
    ("p86", "sigmaAa", "sigmaAa"): (10**-10, 10**-14),
    ("p86", "sigmaAa", "sigmaAb"): (10**-10, 10**-14),
    ("p86", "sigmaAa", "sigmaBb"): (10**-10, 10**-14),
    ("p86", "sigmaAb", "sigmaAb"): (10**-10, 10**-14),
    ("p86", "sigmaAb", "sigmaBb"): (10**-10, 10**-14),
    ("p86", "sigmaBb", "sigmaBb"): (10**-10, 10**-14),
}

# A kernel-wide bound where a single measured cause covers every cell.  tpss_c's
# generated second derivatives pass through the spin-channel correlations at
# rho = 0, where the TINY (1e-16) denominators condition the derivative
# expressions: the double evaluation carries a measured worst of 1.24e-10
# relative on the committed points (dilute point, the (rhoB, sigmaBb) cell; the
# exact side is the 120-digit numeric route, calibrated against the symbolic
# route on pbe_x at 1e-13 of the default bar).  The bound is 1e-9 / 1e-12,
# eight times the measured worst; a transcription error is O(1e-2) and still
# fails.
KERNEL_TOLERANCES = {
    "tpss_c": (10**-9, 10**-12),
}

LDA_COMPONENTS = ["rhoA", "rhoB"]
GGA_COMPONENTS = ["rhoA", "rhoB", "sigmaAa", "sigmaAb", "sigmaBb"]
TAU_COMPONENTS = GGA_COMPONENTS + ["tauA", "tauB"]


def dec(text):
    """A source decimal at 30 digits."""
    return sp.Float(text, 30)


# --- The .ey helper functions (xc_defs/excgrid_defs.ys) --------------------

def fz(z):
    """X'Fz(z): the VWN spin interpolation, with the source's Tiny guard."""
    return (sp.Rational(1, 2) * ((1 + z * (1 - TINY)) ** sp.Rational(4, 3)
                                 + (1 - z * (1 - TINY)) ** sp.Rational(4, 3) - 2)
            / (2 ** sp.Rational(1, 3) - 1))


def rs_of(rho):
    """X'Rs(rho)."""
    return (3 / (4 * sp.pi * rho)) ** sp.Rational(1, 3)


def vwn_e(a, x0, b, c, x):
    """X'VwnE(A, X0, B, C, x): the VWN correlation energy integrand."""

    def xx(xx_arg):
        return xx_arg**2 + b * xx_arg + c

    q = sp.sqrt(4 * c - b**2)
    return a * (sp.log(x**2 / xx(x))
                + 2 * b * sp.atan(q / (2 * x + b)) / q
                - b * x0 * (sp.log((x - x0)**2 / xx(x))
                            + 2 * (b + 2 * x0) * sp.atan(q / (2 * x + b)) / q) / xx(x0))


def gc(r, a, a1, b1, b2, b3, b4):
    """X'Gc(r, A, a1, b1..b4)."""
    return (-2 * a * (1 + a1 * r)
            * sp.log(1 + 1 / (2 * a * (b1 * sp.sqrt(r) + b2 * r
                                       + b3 * r ** sp.Rational(3, 2) + b4 * r**2))))


def kf(rho):
    """X'KF(rho)."""
    return (3 * sp.pi**2 * rho) ** sp.Rational(1, 3)


def eps_x(rho):
    """X'EpsX(rho): the per-particle LDA exchange energy density."""
    return -sp.Rational(3, 4) * kf(rho) / sp.pi


def reduced_s(rho, gamma):
    """X'S(rho, gamma)."""
    return sp.Rational(1, 2) * sp.sqrt(gamma) / (kf(rho) * rho + TINY)


def reduced_x(rho, gamma):
    """X'X(rho, gamma): |grad rho| / rho^(4/3)."""
    return sp.sqrt(gamma) / (rho + TINY) ** sp.Rational(4, 3)


def asinh(z):
    """X'Asinh(z): the source's Ln form, exact for the non-negative arguments."""
    return sp.log(z + sp.sqrt(1 + z * z))


def phi(z):
    """X'Phi(z)."""
    return (sp.Rational(1, 2) * (1 + z * (1 - TINY)) ** sp.Rational(2, 3)
            + sp.Rational(1, 2) * (1 - z * (1 - TINY)) ** sp.Rational(2, 3))


def ks(rho):
    """X'KS(rho)."""
    return 2 * sp.sqrt(kf(rho) / sp.pi)


def reduced_t(rho, gamma, z):
    """X'T(rho, gamma, z)."""
    return sp.Rational(1, 2) * sp.sqrt(gamma) / (phi(z) * ks(rho) * rho + TINY)


def tau_unif(rho):
    """X'TauUnif(rho): the spin-scaled Thomas-Fermi kinetic-energy density."""
    return (sp.Rational(3, 10) * (6 * sp.pi**2) ** sp.Rational(2, 3)
            * (rho + TINY) ** sp.Rational(5, 3))


def tau_pauli(rho, sigma, tau):
    """X'TauPauli(rho, sigma, tau)."""
    return tau - sigma / (8 * (rho + TINY))


def pw92_like_ec(r, z, ac_param, ecp_param, ecf_param):
    """X'PbeCorrEc/X'Pw91CorrEc: the PW92 LDA piece with the given A parameters."""
    ac = gc(rs_of(r), ac_param[0], dec("0.11125"), dec("10.357"), dec("3.6231"),
            dec("0.88026"), dec("0.49671"))
    ecp = gc(rs_of(r), ecp_param[0], ecp_param[1], ecp_param[2], ecp_param[3],
             ecp_param[4], ecp_param[5])
    ecf = gc(rs_of(r), ecf_param[0], ecf_param[1], ecf_param[2], ecf_param[3],
             ecf_param[4], ecf_param[5])
    return ecp - ac * fz(z) * (1 - z**4) / D2FZ0 + (ecf - ecp) * fz(z) * z**4


# --- The kernel energies, transcribed from their .ey sources ---------------
# Each returns the energy density the kernel emits; the source line is where the
# .ey driver calls it (xc_defs/<file>.ey) and its definition lives in
# xc_defs/excgrid_defs.ys.

def slater_energy():
    """xc_defs/excgrid_defs.ys:74, called by slater_exchange.ey:13."""
    return -CX * (rhoA ** sp.Rational(4, 3) + rhoB ** sp.Rational(4, 3))


def vwn5_energy():
    """xc_defs/excgrid_defs.ys:81, called by vwn5_correlation.ey:14."""
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    x = sp.sqrt(rs_of(rho))
    ecp = vwn_e(dec("0.0310907"), dec("-0.10498"), dec("3.72744"), dec("12.9352"), x)
    ecf = vwn_e(dec("0.01554535"), dec("-0.325"), dec("7.06042"), dec("18.0578"), x)
    ac = vwn_e(-1 / (6 * sp.pi**2), dec("-0.0047584"), dec("1.13107"), dec("13.0045"), x)
    b2 = D2FZ0 * (ecf - ecp) / ac - 1
    return rho * (ecp + ac * fz(z) * (1 + b2 * z**4) / D2FZ0)


def vwn3_energy():
    """xc_defs/excgrid_defs.ys:97, called by vwn3_correlation.ey:14."""
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    x = sp.sqrt(rs_of(rho))
    ecp = vwn_e(dec("0.0310907"), dec("-0.409286"), dec("13.072"), dec("42.7198"), x)
    ecf = vwn_e(dec("0.01554535"), dec("-0.743294"), dec("20.1231"), dec("101.578"), x)
    return rho * (ecp + (ecf - ecp) * fz(z))


def pw92_energy():
    """xc_defs/excgrid_defs.ys:110, called by pw92_correlation.ey:13."""
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    r = rs_of(rho)
    ac = gc(r, dec("0.016887"), dec("0.11125"), dec("10.357"), dec("3.6231"),
            dec("0.88026"), dec("0.49671"))
    ecp = gc(r, dec("0.031091"), dec("0.2137"), dec("7.5957"), dec("3.5876"),
             dec("1.6382"), dec("0.49294"))
    ecf = gc(r, dec("0.015545"), dec("0.20548"), dec("14.1189"), dec("6.1977"),
             dec("3.3662"), dec("0.62517"))
    return rho * (ecp - ac * fz(z) * (1 - z**4) / D2FZ0 + (ecf - ecp) * fz(z) * z**4)


def becke88_energy():
    """xc_defs/excgrid_defs.ys:131, called by becke88_exchange.ey:13."""
    beta = dec("0.0042")

    def fx(x):
        return (-sp.Rational(3, 2) * (3 / (4 * sp.pi)) ** sp.Rational(1, 3)
                - beta * x**2 / (1 + 6 * beta * x * asinh(x)))

    return (rhoA ** sp.Rational(4, 3) * fx(reduced_x(rhoA, sigmaAa))
            + rhoB ** sp.Rational(4, 3) * fx(reduced_x(rhoB, sigmaBb)))


def pw91_exchange_energy():
    """xc_defs/excgrid_defs.ys:140, called by pw91_exchange.ey:13."""

    def fx(s):
        numerator = (1 + dec("0.19645") * s * asinh(dec("7.7956") * s)
                     + (dec("0.2743") - dec("0.1508") * sp.exp(-100 * s**2)) * s**2)
        denominator = (1 + dec("0.19645") * s * asinh(dec("7.7956") * s)
                       + dec("0.004") * s**4)
        return numerator / denominator

    return (rhoA * eps_x(2 * rhoA) * fx(reduced_s(2 * rhoA, 4 * sigmaAa))
            + rhoB * eps_x(2 * rhoB) * fx(reduced_s(2 * rhoB, 4 * sigmaBb)))


def pbe_exchange_energy():
    """xc_defs/excgrid_defs.ys:155, called by pbe_exchange.ey:13."""
    kappa = dec("0.804")
    mu = dec("0.2195149727645171")

    def fx(s):
        return 1 + kappa - kappa / (1 + mu * s**2 / kappa)

    return (rhoA * eps_x(2 * rhoA) * fx(reduced_s(2 * rhoA, 4 * sigmaAa))
            + rhoB * eps_x(2 * rhoB) * fx(reduced_s(2 * rhoB, 4 * sigmaBb)))


def revpbe_exchange_energy():
    """xc_defs/excgrid_defs.ys:163, called by revpbe_exchange.ey:13."""
    kappa = dec("1.245")
    mu = dec("0.2195149727645171")

    def fx(s):
        return 1 + kappa - kappa / (1 + mu * s**2 / kappa)

    return (rhoA * eps_x(2 * rhoA) * fx(reduced_s(2 * rhoA, 4 * sigmaAa))
            + rhoB * eps_x(2 * rhoB) * fx(reduced_s(2 * rhoB, 4 * sigmaBb)))


def rpbe_exchange_energy():
    """xc_defs/excgrid_defs.ys:173, called by rpbe_exchange.ey:13."""
    kappa = dec("0.804")
    mu = dec("0.2195149727645171")

    def fx(s):
        return 1 + kappa * (1 - sp.exp(-mu * s**2 / kappa))

    return (rhoA * eps_x(2 * rhoA) * fx(reduced_s(2 * rhoA, 4 * sigmaAa))
            + rhoB * eps_x(2 * rhoB) * fx(reduced_s(2 * rhoB, 4 * sigmaBb)))


def pbesol_exchange_energy():
    """xc_defs/excgrid_defs.ys:180, called by pbesol_exchange.ey:13."""
    kappa = dec("0.804")
    mu = sp.Rational(10, 81)

    def fx(s):
        return 1 + kappa - kappa / (1 + mu * s**2 / kappa)

    return (rhoA * eps_x(2 * rhoA) * fx(reduced_s(2 * rhoA, 4 * sigmaAa))
            + rhoB * eps_x(2 * rhoB) * fx(reduced_s(2 * rhoB, 4 * sigmaBb)))


def mpw91_exchange_energy():
    """xc_defs/excgrid_defs.ys:200, called by mpw91_exchange.ey:13."""
    beta = dec("0.00426")
    tiny_two = dec("0.000001")
    expo = sp.Float("3.72", 30)

    def fx(x):
        numerator = (beta * x**2
                     - (beta - 5 * (36 * sp.pi) ** sp.Rational(-5, 3)) * x**2
                     * sp.exp(-sp.Float("1.6455307846", 30) * x**2)
                     - tiny_two * x**expo)
        denominator = (1 + 6 * beta * x * asinh(x)
                       + tiny_two * x**expo * 2 * (4 * sp.pi) ** sp.Rational(1, 3)
                       / 3 ** sp.Rational(4, 3))
        return numerator / denominator

    return (-CX * (rhoA ** sp.Rational(4, 3) + rhoB ** sp.Rational(4, 3))
            - rhoA ** sp.Rational(4, 3) * fx(reduced_x(rhoA, sigmaAa))
            - rhoB ** sp.Rational(4, 3) * fx(reduced_x(rhoB, sigmaBb)))


def pbe_c_energy():
    """xc_defs/excgrid_defs.ys:234, called by pbe_correlation.ey:13."""
    beta = dec("0.06672455060314922")
    gamma_c = (1 - sp.log(2)) / sp.pi**2
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    sigma = sigmaAa + 2 * sigmaAb + sigmaBb
    ac = (dec("0.0168869"),)
    ecp = (dec("0.0310907"), dec("0.2137"), dec("7.5957"), dec("3.5876"),
           dec("1.6382"), dec("0.49294"))
    ecf = (dec("0.01554535"), dec("0.20548"), dec("14.1189"), dec("6.1977"),
           dec("3.3662"), dec("0.62517"))
    ec = pw92_like_ec(rho, z, ac, ecp, ecf)
    phi3 = phi(z) ** 3
    t2 = reduced_t(rho, sigma, z) ** 2
    a = beta / (gamma_c * (sp.exp(-ec / (gamma_c * phi3)) - 1))
    h = (gamma_c * phi3
         * sp.log(1 + beta * t2 * (1 + a * t2) / (gamma_c * (1 + a * t2 + (a * t2) ** 2))))
    return rho * (ec + h)


def lyp_energy():
    """xc_defs/excgrid_defs.ys:250, called by lyp_correlation.ey:13."""
    a = dec("0.04918")
    b = dec("0.132")
    c = dec("0.2533")
    d = dec("0.349")
    rho = rhoA + rhoB
    rho13 = rho ** sp.Rational(1, 3)
    omega = sp.exp(-c / rho13) / (1 + d / rho13) * rho ** sp.Rational(-11, 3)
    delta = c / rho13 + (d / rho13) / (1 + d / rho13)
    return (-(4 * a) / (1 + d / rho13) * (rhoA * rhoB) / rho
            - 2 ** sp.Rational(11, 3) * sp.Rational(3, 10) * (3 * sp.pi**2) ** sp.Rational(2, 3)
            * a * b * omega * rhoA * rhoB
            * (rhoA ** sp.Rational(8, 3) + rhoB ** sp.Rational(8, 3))
            - a * b * omega
            * (sp.Rational(1, 9) * rhoA * rhoB
               * (1 - 3 * delta - (delta - 11) * rhoA / rho) - rhoB**2) * sigmaAa
            - a * b * omega
            * (sp.Rational(1, 9) * rhoA * rhoB * (47 - 7 * delta)
               - sp.Rational(4, 3) * rho**2) * sigmaAb
            - a * b * omega
            * (sp.Rational(1, 9) * rhoA * rhoB
               * (1 - 3 * delta - (delta - 11) * rhoB / rho) - rhoA**2) * sigmaBb)


def pw91_c_energy():
    """xc_defs/excgrid_defs.ys:312, called by pw91_correlation.ey:13."""
    alpha = dec("0.09")
    cc0 = dec("0.004235")
    cx = dec("-0.001667")
    nu = 16 * (3 * sp.pi**2) ** sp.Rational(1, 3) / sp.pi
    beta = nu * cc0
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    sigma = sigmaAa + 2 * sigmaAb + sigmaBb
    ec = pw92_like_ec(
        rho, z, (dec("0.016887"),),
        (dec("0.031091"), dec("0.2137"), dec("7.5957"), dec("3.5876"),
         dec("1.6382"), dec("0.49294")),
        (dec("0.015545"), dec("0.20548"), dec("14.1189"), dec("6.1977"),
         dec("3.3662"), dec("0.62517")))
    phi3 = phi(z) ** 3
    phi4 = phi(z) ** 4
    t2 = reduced_t(rho, sigma, z) ** 2
    a = 2 * alpha / beta / (sp.exp(-2 * alpha * ec / (phi3 * beta**2)) - 1)
    h0 = (sp.Rational(1, 2) * phi3 * beta**2
          * sp.log(1 + 2 * alpha * t2 * (1 + a * t2)
                   / (beta * (1 + a * t2 + (a * t2) ** 2))) / alpha)
    r = rs_of(rho)
    cc = ((dec("2.568") + dec("23.266") * r + dec("0.007389") * r**2)
          / (1000 * (1 + dec("8.723") * r + dec("0.472") * r**2 + dec("0.07389") * r**3)) - cx)
    h1 = (nu * (cc - cc0 - sp.Rational(3, 7) * cx) * phi3 * t2
          * sp.exp(-100 * phi4 * ks(rho) ** 2 * t2 / kf(rho) ** 2))
    return rho * (ec + h0 + h1)


def p86_energy():
    """xc_defs/excgrid_defs.ys:390, called by p86_correlation.ey:16-18.

    The PZ81 LDA piece is piecewise at rs = 1; the SymPy form carries the same
    condition, so each point selects the branch the kernel's `cond` selects.
    """
    f = dec("0.11")
    c1 = dec("0.001667")
    c2 = dec("0.002568")
    c3 = dec("0.023266")
    c4 = dec("7.389e-6")
    c5 = dec("8.723")
    c6 = dec("0.472")
    c7 = dec("0.07389")
    rho = rhoA + rhoB
    z = (rhoA - rhoB) / rho
    sigma = sigmaAa + 2 * sigmaAb + sigmaBb
    r = rs_of(rho)
    cc = c1 + (c2 + c3 * r + c4 * r**2) / (1 + c5 * r + c6 * r**2 + c7 * r**3)
    dd = sp.sqrt(sp.Rational(1, 2) * ((1 + z * (1 - TINY)) ** sp.Rational(5, 3)
                                      + (1 - z * (1 - TINY)) ** sp.Rational(5, 3)))
    ph = dec("1.745") * f * (c1 + c2) / cc * sp.sqrt(sigma) / rho ** sp.Rational(7, 6)
    gradient = sp.exp(-ph) * cc * sigma / rho ** sp.Rational(7, 3) / dd

    def unpol_low(x):
        return -dec("0.1423") / (1 + dec("1.0529") * sp.sqrt(x) + dec("0.3334") * x)

    def ferro_low(x):
        return -dec("0.0843") / (1 + dec("1.3981") * sp.sqrt(x) + dec("0.2611") * x)

    def unpol_high(x):
        return (dec("0.0311") * sp.log(x) - dec("0.048") + dec("0.0020") * x * sp.log(x)
                - dec("0.0116") * x)

    def ferro_high(x):
        return (dec("0.01555") * sp.log(x) - dec("0.0269") + dec("0.0007") * x * sp.log(x)
                - dec("0.0048") * x)

    low = rho * (unpol_low(r) + (ferro_low(r) - unpol_low(r)) * fz(z) + gradient)
    high = rho * (unpol_high(r) + (ferro_high(r) - unpol_high(r)) * fz(z) + gradient)
    return sp.Piecewise((low, r >= 1), (high, True))


def tau_x_energy():
    """xc_defs/excgrid_defs.ys:436, called by tau_x.ey:14."""

    def channel(rho, sigma, tau):
        pauli = tau - sigma / (8 * (rho + TINY))
        unif = (sp.Rational(3, 10) * (6 * sp.pi**2) ** sp.Rational(2, 3)
                * (rho + TINY) ** sp.Rational(5, 3))
        return -CX * rho ** sp.Rational(4, 3) * (1 + (1 - pauli / unif) / 12)

    return channel(rhoA, sigmaAa, tauA) + channel(rhoB, sigmaBb, tauB)


def tpss_x_energy():
    """xc_defs/excgrid_defs.ys:500, called by tpss_exchange.ey:13."""
    kappa = dec("0.804")
    b = dec("0.40")
    c = dec("1.59096")
    e = dec("1.537")
    mu = dec("0.21951")
    ten81 = sp.Rational(10, 81)
    roote = sp.sqrt(e)

    def channel(rho, sigma, tau):
        p = sigma / (4 * (6 * sp.pi**2) ** sp.Rational(2, 3)
                     * (rho + TINY) ** sp.Rational(8, 3) + TINY)
        z = sigma / (8 * (rho + TINY) * (tau + TINY))
        alpha = tau_pauli(rho, sigma, tau) / tau_unif(rho)
        qb = (sp.Rational(9, 20) * (alpha - 1)
              / sp.sqrt(1 + b * alpha * (alpha - 1)) + sp.Rational(2, 3) * p)
        root = sp.sqrt(sp.Rational(1, 2) * ((tau_unif(rho) / (tau + TINY)) ** 2 + 1))
        x = ((ten81 + c * z**2 / (1 + z**2) ** 2) * p
             + sp.Rational(146, 2025) * qb**2
             - sp.Rational(73, 405) * qb * p * root
             + ten81**2 / kappa * p**2
             + 2 * roote * ten81 * sp.Rational(9, 25) * z**2
             + e * mu * p**3) / (1 + roote * p) ** 2
        return -CX * rho ** sp.Rational(4, 3) * (1 + kappa - kappa / (1 + x / kappa))

    return channel(rhoA, sigmaAa, tauA) + channel(rhoB, sigmaBb, tauB)


def sr_becke88_w033_energy():
    """xc_defs/excgrid_defs.ys SrB88 functions, called by sr_becke88_exchange_w033.ey."""
    beta = dec("0.0042")
    omega = sp.Rational(33, 100)
    k0 = 3 * (sp.Rational(3, 4) / sp.pi) ** sp.Rational(1, 3)
    sqrt_pi = sp.sqrt(sp.pi)
    series_coeffs = [
        sp.Rational(1, 9), -sp.Rational(1, 60), sp.Rational(1, 420),
        -sp.Rational(1, 3240), sp.Rational(1, 27720), -sp.Rational(1, 262080),
        sp.Rational(1, 2721600), -sp.Rational(1, 30844800), sp.Rational(1, 379209600),
        -sp.Rational(1, 5029516800), sp.Rational(1, 71610739200),
        -sp.Rational(1, 1089728640000)]

    def channel(rho, sigma):
        x = sp.sqrt(sigma) / (rho + TINY) ** sp.Rational(4, 3)
        k_val = k0 + 2 * beta * x**2 / (1 + 6 * beta * x * sp.asinh(x))
        a = omega / (2 * sp.sqrt(9 * sp.pi / k_val) * (rho + TINY) ** sp.Rational(1, 3))
        g = (-sp.Rational(3, 2) * (sp.Rational(3, 4) / sp.pi) ** sp.Rational(1, 3)
             - beta * x**2 / (1 + 6 * beta * x * sp.asinh(x)))
        closed = 1 - sp.Rational(8, 3) * a * (
            sqrt_pi * sp.erf(1 / (2 * a))
            + (2 * a - 4 * a**3) * sp.exp(-1 / (4 * a**2)) - 3 * a + 4 * a**3)
        tt = 1 / (2 * a)
        series = sum(c * tt ** (2 * k) for k, c in enumerate(series_coeffs, start=1))
        return rho ** sp.Rational(4, 3) * g * sp.Piecewise((closed, a < 1), (series, True))

    return channel(rhoA, sigmaAa) + channel(rhoB, sigmaBb)


# The groups are the plan's three-way split: the PR-blocking group is the LDA and
# simple-GGA set measured at a few minutes; the advisory group is the expensive
# GGA correlation set; the nightly group is the tau tier.
KERNELS = [
    # (name, components, energy or None)
    ("slater", LDA_COMPONENTS, slater_energy, "blocking"),
    ("vwn5", LDA_COMPONENTS, vwn5_energy, "blocking"),
    ("vwn3", LDA_COMPONENTS, vwn3_energy, "blocking"),
    ("pw92", LDA_COMPONENTS, pw92_energy, "blocking"),
    ("becke88", GGA_COMPONENTS, becke88_energy, "blocking"),
    ("sr_becke88_w033", GGA_COMPONENTS, sr_becke88_w033_energy, "blocking"),
    ("pw91_x", GGA_COMPONENTS, pw91_exchange_energy, "blocking"),
    ("pbe_x", GGA_COMPONENTS, pbe_exchange_energy, "blocking"),
    ("revpbe_x", GGA_COMPONENTS, revpbe_exchange_energy, "blocking"),
    ("rpbe_x", GGA_COMPONENTS, rpbe_exchange_energy, "blocking"),
    ("mpw91_x", GGA_COMPONENTS, mpw91_exchange_energy, "blocking"),
    ("pbesol_x", GGA_COMPONENTS, pbesol_exchange_energy, "blocking"),
    ("lyp", GGA_COMPONENTS, lyp_energy, "advisory"),
    ("pbe_c", GGA_COMPONENTS, pbe_c_energy, "advisory"),
    ("pw91_c", GGA_COMPONENTS, pw91_c_energy, "advisory"),
    ("p86", GGA_COMPONENTS, p86_energy, "advisory"),
    ("tau_x", TAU_COMPONENTS, tau_x_energy, "nightly"),
    ("tpss_x", TAU_COMPONENTS, tpss_x_energy, "nightly"),
    ("tpss_c", TAU_COMPONENTS, None, "nightly"),
]

# The five standard points: closed shell, open shell, dense, dilute, and a
# large-gradient point.  The gradients are non-zero because the raw symbolic
# second derivative of a GGA energy divides by sqrt(sigma); the zero-gradient
# corner is the kernels' guarded limit, and it is covered by the C++ corner
# tests, not by this generic-point cross-check.
def tau_guess(rho):
    """A physical kinetic-energy density for the tau tier: 1.1 times uniform."""
    return 1.1 * 0.3 * (6 * math.pi ** 2) ** (2 / 3) * (rho + 1e-16) ** (5 / 3)


POINTS = [
    (0.31, 0.31, 0.05, 0.02, 0.05, tau_guess(0.31), tau_guess(0.31)),
    (0.31, 0.22, 0.05, 0.02, 0.04, tau_guess(0.31), tau_guess(0.22)),
    (1.00, 0.80, 0.20, 0.10, 0.15, tau_guess(1.00), tau_guess(0.80)),
    (0.02, 0.01, 0.001, 0.0005, 0.0008, tau_guess(0.02), tau_guess(0.01)),
    (0.31, 0.22, 1.00, 0.50, 0.80, tau_guess(0.31), tau_guess(0.22)),
]


def packed_index(i, j, active):
    """The contract's upper row-major index."""
    return i * active - i * (i - 1) // 2 + (j - i)


def probe_matrix(probe, name, point):
    """One probe record for the point, or the refusal record."""
    line = "second %s %s\n" % (name, " ".join(repr(value) for value in point))
    out = subprocess.run([probe], input=line, capture_output=True, text=True, check=True)
    return json.loads(out.stdout.strip().splitlines()[-1])


def component_symbols(components):
    table = {"rhoA": rhoA, "rhoB": rhoB, "sigmaAa": sigmaAa, "sigmaAb": sigmaAb,
             "sigmaBb": sigmaBb, "tauA": tauA, "tauB": tauB}
    return [table[name] for name in components]


_PBE_NUMERIC = None


def pbe_c_numeric():
    """pbe_c_energy's expression, lambdified once for mpmath evaluation."""
    global _PBE_NUMERIC

    if _PBE_NUMERIC is None:
        _PBE_NUMERIC = sp.lambdify(component_symbols(GGA_COMPONENTS), pbe_c_energy(),
                                   modules="mpmath")

    return _PBE_NUMERIC


def tpss_c_value(values):
    """tpss_correlation's energy at one point, evaluated numerically.

    The source is xc_defs/excgrid_defs.ys:520, called by tpss_correlation.ey:13.
    The symbolic composition of the two channel correlations exceeded any
    practical SymPy budget (the sums of the substituted PBE-correlation
    expressions did not complete), so this transcription mirrors the source
    formula in plain arithmetic: the PBE-correlation piece is the lambdified
    pbe_c_energy, the max is the source's (a + b + |a - b|)/2, and every TINY
    addition sits where the source has it.  The values follow TAU_COMPONENTS:
    rhoA, rhoB, sigmaAa, sigmaAb, sigmaBb, tauA, tauB.
    """
    rho_a, rho_b, saa, sab, sbb, tau_a, tau_b = [mp.mpf(value) for value in values[:7]]
    tiny = mp.mpf(1) / mp.mpf(10) ** 16
    d = mp.mpf("2.8")
    pbe = pbe_c_numeric()

    n = rho_a + rho_b
    gamma = saa + 2 * sab + sbb
    aux = gamma / (8 * n * (tau_a + tau_b) + tiny)
    aux2 = aux * aux

    eps = pbe(rho_a, rho_b, saa, sab, sbb) / (n + tiny)
    eps_a = pbe(rho_a + tiny, mp.mpf(0), saa, mp.mpf(0), mp.mpf(0)) / (rho_a + 2 * tiny)
    eps_b = pbe(mp.mpf(0), rho_b + tiny, mp.mpf(0), mp.mpf(0), sbb) / (rho_b + 2 * tiny)

    par = (rho_a / n * (eps_a + eps + abs(eps_a - eps)) / 2
           + rho_b / n * (eps_b + eps + abs(eps_b - eps)) / 2)
    zeta = (rho_a - rho_b) / n
    zz = zeta * (1 - tiny)
    cz = (mp.mpf("0.53") + mp.mpf("0.87") * zeta**2 + mp.mpf("0.50") * zeta**4
          + mp.mpf("2.26") * zeta**6)
    xi2 = ((rho_b**2 * saa + rho_a**2 * sbb - 2 * rho_a * rho_b * sab)
           / ((3 * mp.pi**2) ** (mp.mpf(2) / 3) * (n + tiny) ** (mp.mpf(14) / 3)))
    cc = (cz / (1 + xi2 / 2 * ((1 + zz) ** (mp.mpf(-4) / 3)
                               + (1 - zz) ** (mp.mpf(-4) / 3))) ** 4)
    rev = eps * (1 + cc * aux2) - (1 + cc) * aux2 * par
    return n * rev * (1 + d * rev * aux2 * aux)


NUMERIC_VALUES = {"tpss_c": tpss_c_value}


def numeric_second(value, point):
    """The energy's second derivatives at one point, in the entries' order.

    Richardson-extrapolated central differences of a pointwise energy value,
    carried at DPS digits.  Used where symbolic differentiation of the
    transcribed energy is impractical: tpss_c's symbolic composition did not
    complete in measured runs (more than twelve hours of CPU on one core), so
    the transcription is evaluated numerically and differentiated here.  With
    120-digit mpmath and steps 1e-9 / 5e-10 the truncation is ~1e-25 and the
    round-off ~1e-50, far below the 1e-12 cell bar; the record states the
    method.
    """
    base = [mp.mpf(repr(component)) for component in point]
    zero = mp.mpf(0)

    def at(offset):
        shifted = list(base)

        for k, delta in offset.items():
            shifted[k] = base[k] + delta

        return value(shifted)

    def central(i, j, h):
        if i == j:
            return (at({i: h}) - 2 * at({}) + at({i: -h})) / (h * h)

        return (at({i: h, j: h}) - at({i: h, j: -h}) - at({i: -h, j: h})
                + at({i: -h, j: -h})) / (4 * h * h)

    coarse_h = mp.mpf("1e-9")
    fine_h = coarse_h / 2
    out = []

    for i in range(len(point)):
        for j in range(i, len(point)):
            coarse = central(i, j, coarse_h)
            fine = central(i, j, fine_h)
            out.append((4 * fine - coarse) / 3)

    return out


def check_kernel(probe, name, components, energy, corrupt):
    """Compares one kernel's matrix at every point; returns (status, worst, detail)."""
    active = len(components)
    symbols = component_symbols(components)
    numeric_value = NUMERIC_VALUES.get(name)
    expression = None if numeric_value is not None else energy()

    entries = [(i, j) for i in range(active) for j in range(i, active)]

    if numeric_value is not None:
        functions = []
    else:
        second = [sp.diff(expression, symbols[i], symbols[j]) for (i, j) in entries]
        functions = [sp.lambdify(symbols, value, modules="mpmath") for value in second]

    worst_scaled = 0.0
    worst_name = ""
    mismatches = 0
    compared = 0

    for point in POINTS:
        record = probe_matrix(probe, name, point)

        if record.get("status") != "kOk":
            mismatches += 1
            continue

        if record.get("active_components") != components:
            raise SystemExit(f"{name}: probe components {record.get('active_components')} "
                             f"do not match {components}")

        upper = list(record["upper"])

        if corrupt and upper:
            upper[0] += 1.0

        with mp.workdps(NUMERIC_DPS if numeric_value is not None else DPS):
            if numeric_value is not None:
                values = numeric_second(numeric_value, point[:active])
            else:
                values = [function(*[mp.mpf(repr(value)) for value in point[:active]])
                          for function in functions]

        for (i, j), expected, got in zip(entries, values, upper):
            compared += 1
            error = abs(mp.mpf(repr(got)) - expected)
            relative, absolute = CELL_TOLERANCES.get(
                (name, components[i], components[j]),
                KERNEL_TOLERANCES.get(name, (10**-12, 10**-14)))
            scale = max(mp.mpf(absolute), mp.mpf(relative) * abs(expected))

            if error > scale:
                mismatches += 1
                print(f"{name}: entry ({components[i]},{components[j]}) at point "
                      f"{POINTS.index(point)}: cpp {float(got):.17g} sympy {float(expected):.17g}")

            scaled = float(error / scale) if scale > 0 else 0.0

            if scaled > worst_scaled:
                worst_scaled = scaled
                worst_name = f"({components[i]},{components[j]})"

    method = ", numeric" if numeric_value is not None else ""
    if mismatches:
        return f"MISMATCH ({mismatches})", worst_scaled, worst_name
    return "OK", worst_scaled, f"{worst_name} [{compared} entries{method}]"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", default=os.path.join(ROOT, "build", "excgrid-kernel-probe"))
    parser.add_argument("--group", default="all", choices=["all", "blocking", "advisory", "nightly"],
                        help="the cost group to check; the coverage table still lists every kernel")
    parser.add_argument("--only", default="",
                        help="comma-separated kernel names to check, overriding --group")
    args = parser.parse_args()
    corrupt = os.environ.get("EXCGRID_TEST_CORRUPT_D2") not in (None, "", "0")

    if not os.path.exists(args.probe):
        print(f"probe binary not found: {args.probe} (build the excgrid-kernel-probe target)")
        return 2

    print(f"SymPy second-derivative cross-check, {DPS}-digit mpmath, "
          f"relative {float(RELATIVE):.0e} / absolute {float(ABSOLUTE):.0e}")
    print(f"{'kernel':10s} {'width':>5s} {'entries':>7s}  status")

    failures = 0

    for name, components, energy, group in KERNELS:
        active = len(components)
        entries = active * (active + 1) // 2

        if energy is None and name not in NUMERIC_VALUES:
            print(f"{name:10s} {active:5d} {entries:7d}  NOT CHECKED (energy not transcribed)")
            continue

        if args.only:
            if name not in args.only.split(","):
                print(f"{name:10s} {active:5d} {entries:7d}  NOT CHECKED (not in --only)")
                continue
        elif args.group != "all" and group != args.group:
            print(f"{name:10s} {active:5d} {entries:7d}  NOT CHECKED (group {group}, not selected)")
            continue

        status, worst_scaled, detail = check_kernel(args.probe, name, components, energy, corrupt)
        print(f"{name:10s} {active:5d} {entries:7d}  {status}; worst entry {detail}")

        if status != "OK":
            failures += 1

    if corrupt:
        print("corrupt-entry control: the injected error must fail the run")
        return 0 if failures > 0 else 1

    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
