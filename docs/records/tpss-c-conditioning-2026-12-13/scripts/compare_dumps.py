"""Compare two hexfloat dumps (contraction off vs FMA contraction) per functional, tier, component.
Reports worst relative where |ref| >= floor (tier1 1e-14, tier2 1e-12: the numeric contract's absolute
floors), worst ULP there, and the count over the numeric contract's hybrid bars."""
import math, struct, sys
from collections import defaultdict
NAMES1 = ["exc", "vrhoA", "vrhoB", "vsigmaAa", "vsigmaAb", "vsigmaBb", "vtauA", "vtauB"]
BARS = {"1": (1e-12, 1e-14), "2": (1e-10, 1e-12)}
def bits(x):
    b = struct.unpack("<q", struct.pack("<d", x))[0]
    return b if b >= 0 else -(b & 0x7FFFFFFFFFFFFFFF)
def main(ref, cand):
    worst = defaultdict(lambda: [0.0, 0, 0, 0])  # rel, ulp, over-bar, count
    with open(ref) as fr, open(cand) as fc:
        for a, b in zip(fr, fc):
            ta, tb = a.split(), b.split()
            f, tier, _ = ta[:3]
            for k, (x, y) in enumerate(zip(ta[3:], tb[3:])):
                h, d = float.fromhex(x), float.fromhex(y)
                comp = NAMES1[k] if tier == "1" else "upper"
                w = worst[(f, tier, comp)]
                rel_bar, abs_bar = BARS[tier]
                w[3] += 1
                if abs(d - h) > max(rel_bar * abs(h), abs_bar): w[2] += 1
                if abs(h) >= abs_bar:
                    r = abs(d - h) / abs(h)
                    if r > w[0]: w[0], w[1] = r, abs(bits(d) - bits(h))
    print(f"{'functional':9s} tier {'component':9s} {'worst rel':>10s} {'ulp':>8s} {'over contract bar':>18s}")
    for (f, t, c), (r, u, o, n) in sorted(worst.items()):
        print(f"{f:9s} {t:4s} {c:9s} {r:10.3e} {u:8d} {o:9d}/{n}")
if __name__ == "__main__": main(*sys.argv[1:3])
