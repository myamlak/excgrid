#!/usr/bin/env python3
"""Generate the high-precision oracle for the short-range B88 kernel (omega = 0.33).

The oracle evaluates the ITYH short-range Becke 88 exchange of the kernel source
(xc_defs/sr_becke88_exchange_w033.ey, xc_defs/excgrid_defs.ys) in 50-digit
mpmath: the closed-form attenuation for a < 1 and the exact t = 1/(2a) series
for a >= 1, both with the source's Tiny guard.  The points are the fixture-like
densities plus a dense range-ratio sweep across the branch switch a = 1
(a in [0.3, 100]).  The C++ test compares the generated kernel to it at the
tier-1 contract bar.

Run where mpmath is installed (the linux/WSL side):
    python3 tools/gen_sr_b88_switch_oracle.py
    python3 tools/gen_sr_b88_switch_oracle.py --check
"""

import argparse
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
HEADER = ROOT / "tests" / "data" / "generated" / "sr_b88_switch_oracle.hpp"
JSON_PATH = ROOT / "tests" / "data" / "sr_b88_switch_oracle.json"

TINY = 1e-16
BETA = 0.0042
OMEGA = 0.33

SERIES_COEFFS = [1 / 9, -1 / 60, 1 / 420, -1 / 3240, 1 / 27720, -1 / 262080,
                 1 / 2721600, -1 / 30844800, 1 / 379209600, -1 / 5029516800,
                 1 / 71610739200, -1 / 1089728640000]


def make_functions(mp):
    def k_of(x):
        c = 3 * (3 / (4 * mp.pi)) ** (mp.mpf(1) / 3)
        return c + 2 * BETA * x * x / (1 + 6 * BETA * x * mp.asinh(x))

    def a_of(rho, sigma):
        x = mp.sqrt(sigma) / (rho + TINY) ** (mp.mpf(4) / 3)
        return OMEGA / (2 * mp.sqrt(9 * mp.pi / k_of(x)) * (rho + TINY) ** (mp.mpf(1) / 3))

    def f_closed(a):
        u = 1 / (2 * a)
        return (1 - mp.mpf(8) / 3 * a *
                (mp.sqrt(mp.pi) * mp.erf(u) + (2 * a - 4 * a**3) * mp.exp(-1 / (4 * a * a))
                 - 3 * a + 4 * a**3))

    def f_series(a):
        t = 1 / (2 * a)
        s = mp.mpf(0)
        for k, c in enumerate(SERIES_COEFFS, start=1):
            s += mp.mpf(c) * t ** (2 * k)
        return s

    def f_of(a):
        return f_closed(a) if a < 1 else f_series(a)

    def channel(rho, sigma):
        x = mp.sqrt(sigma) / (rho + TINY) ** (mp.mpf(4) / 3)
        g = (-mp.mpf(3) / 2 * (3 / (4 * mp.pi)) ** (mp.mpf(1) / 3)
             - BETA * x * x / (1 + 6 * BETA * x * mp.asinh(x)))
        a = OMEGA / (2 * mp.sqrt(9 * mp.pi / k_of(x)) * (rho + TINY) ** (mp.mpf(1) / 3))
        return rho ** (mp.mpf(4) / 3) * g * f_of(a)

    return channel, a_of


def points():
    rows = []

    def add(rho_a, rho_b, s_aa, s_ab, s_bb):
        rows.append((rho_a, rho_b, s_aa, s_ab, s_bb))

    # Fixture-like densities, including spin-polarized and cross-gradient points.
    add(0.31, 0.29, 0.07, 0.05, 0.06)
    add(0.4, 0.4, 0.3, 0.05, 0.2)
    add(0.65, 0.15, 0.09, 0.02, 0.06)
    add(0.09, 0.09, 1.5, 0.3, 1.1)
    add(1.7, 0.25, 0.8, 0.15, 0.55)
    add(0.02, 0.018, 7.0, 1.2, 4.5)
    add(3.2, 0.7, 50.0, 7.0, 22.0)
    add(0.002, 0.001, 0.0004, 0.0001, 0.0003)
    return rows


def sweep_points(mp, channel, a_of):
    """Points whose range ratio a spans [0.3, 100] across the branch switch,
    with the reduced gradient x^2 = u varied independently."""
    # For a target a and a reduced gradient squared u: rho from the a formula
    # with x = sqrt(u), sigma = u (rho + Tiny)^(8/3).
    spec = [(0.3, 0.05), (0.4, 0.5), (0.5, 1.0), (0.6, 0.2), (0.75, 2.0), (0.9, 0.1),
            (0.97, 0.3), (0.995, 1.0), (1.005, 0.25), (1.03, 1.5), (1.1, 0.05),
            (1.25, 1.0), (1.5, 0.4), (2.0, 2.0), (2.5, 0.1), (3.0, 1.0), (4.0, 0.5),
            (6.0, 2.0), (10.0, 0.2), (20.0, 1.0), (50.0, 0.5), (100.0, 0.1)]
    rows = []
    for index, (target_a, u) in enumerate(spec):
        # Solve a(rho, u) = target by fixed-point: a depends on rho weakly via K(x).
        x = mp.sqrt(mp.mpf(u))
        c = 3 * (3 / (4 * mp.pi)) ** (mp.mpf(1) / 3)
        k_val = c + 2 * BETA * x * x / (1 + 6 * BETA * x * mp.asinh(x))
        rho = (OMEGA / (2 * target_a) * mp.sqrt(k_val / (9 * mp.pi))) ** 3
        sigma = mp.mpf(u) * (rho + TINY) ** (mp.mpf(8) / 3)
        # Pair with a second channel at a neighbouring target.
        other_a, other_u = spec[(index + 7) % len(spec)]
        x2 = mp.sqrt(mp.mpf(other_u))
        k2 = c + 2 * BETA * x2 * x2 / (1 + 6 * BETA * x2 * mp.asinh(x2))
        rho2 = (OMEGA / (2 * other_a) * mp.sqrt(k2 / (9 * mp.pi))) ** 3
        sigma2 = mp.mpf(other_u) * (rho2 + TINY) ** (mp.mpf(8) / 3)
        cross = mp.sqrt(sigma * sigma2) * mp.mpf("0.05")
        rows.append((float(rho), float(rho2), float(sigma), float(cross), float(sigma2)))
    return rows


def render(mp):
    channel, a_of = make_functions(mp)
    all_points = points() + sweep_points(mp, channel, a_of)
    entries = []
    for (rho_a, rho_b, s_aa, s_ab, s_bb) in all_points:
        ra, rb = mp.mpf(rho_a), mp.mpf(rho_b)
        saa, sab, sbb = mp.mpf(s_aa), mp.mpf(s_ab), mp.mpf(s_bb)
        if not (saa > 0 and sbb > 0):
            raise SystemExit("oracle points keep both same-spin gradients positive")
        f = lambda pa, pb, qaa, qbb: (channel(pa, qaa) + channel(pb, qbb))
        exc = f(ra, rb, saa, sbb)
        rel = mp.mpf("1e-8")
        vrho_a = mp.diff(lambda pa: f(pa, rb, saa, sbb), ra, h=abs(ra) * rel)
        vrho_b = mp.diff(lambda pb: f(ra, pb, saa, sbb), rb, h=abs(rb) * rel)
        vsig_aa = mp.diff(lambda q: f(ra, rb, q, sbb), saa, h=abs(saa) * rel)
        vsig_bb = mp.diff(lambda q: f(ra, rb, saa, q), sbb, h=abs(sbb) * rel)
        a_a = a_of(ra, saa)
        a_b = a_of(rb, sbb)
        entries.append({
            "rhoA": rho_a, "rhoB": rho_b, "sigmaAa": s_aa, "sigmaAb": s_ab, "sigmaBb": s_bb,
            "exc": float(exc), "vrhoA": float(vrho_a), "vrhoB": float(vrho_b),
            "vsigmaAa": float(vsig_aa), "vsigmaAb": 0.0, "vsigmaBb": float(vsig_bb),
            "aA": float(a_a), "aB": float(a_b),
        })
    return entries


def render_header(entries):
    lines = [
        "// Generated by tools/gen_sr_b88_switch_oracle.py from 50-digit mpmath",
        "// evaluations of the short-range B88 energy; do not edit by hand.  The",
        "// sweep spans the attenuation branch switch a = 1 (a in [0.3, 100]).",
        "#pragma once",
        "",
        "#include <cstddef>",
        "",
        "namespace excgrid::test {",
        "",
        "struct SrB88OracleRow {",
        "    double rhoA;",
        "    double rhoB;",
        "    double sigmaAa;",
        "    double sigmaAb;",
        "    double sigmaBb;",
        "    double exc;",
        "    double vrhoA;",
        "    double vrhoB;",
        "    double vsigmaAa;",
        "    double vsigmaAb;",
        "    double vsigmaBb;",
        "};",
        "",
        f"inline constexpr SrB88OracleRow kSrB88Oracle[] = {{",
    ]
    for row in entries:
        lines.append(
            "    {%(rhoA).17g, %(rhoB).17g, %(sigmaAa).17g, %(sigmaAb).17g, %(sigmaBb).17g, "
            "%(exc).17g, %(vrhoA).17g, %(vrhoB).17g, %(vsigmaAa).17g, %(vsigmaAb).17g, "
            "%(vsigmaBb).17g}," % row)
    lines += ["};", "",
              f"inline constexpr std::size_t kSrB88OracleRows = {len(entries)};", "",
              "} // namespace excgrid::test", ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    try:
        import mpmath as mp
    except ImportError:
        raise SystemExit("mpmath is required (run on the WSL/Linux side)")
    mp.mp.dps = 50
    entries = render(mp)
    header = render_header(entries)
    document = json.dumps({"schema": 1, "dps": 50, "rows": entries}, indent=1) + "\n"
    if args.check:
        committed = HEADER.read_text(encoding="utf-8")
        if committed != header:
            sys.exit("sr_b88_switch_oracle.hpp is stale; re-run without --check")
        print("sr_b88_switch_oracle.hpp is current")
        return
    HEADER.parent.mkdir(parents=True, exist_ok=True)
    HEADER.write_text(header, encoding="utf-8", newline="\n")
    JSON_PATH.write_text(document, encoding="utf-8", newline="\n")
    print(f"wrote {len(entries)} rows to {HEADER.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
