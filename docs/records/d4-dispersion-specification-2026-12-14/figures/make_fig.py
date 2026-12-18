"""Fig. 1: largest relative energy difference from dftd4 4.3.1 per element.

Usage: python make_fig.py element_errors.json element-errors.pdf
A variant is drawn only for elements where it exceeds the 1e-6 tolerance;
below it, it coincides with the all-conventions line.
"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

el = json.load(open(sys.argv[1])); out = sys.argv[2]
sym = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
       "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
       "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At").split()
Z = list(range(1, 86)); TOL = 1e-6
plt.rcParams.update({"text.usetex": True, "font.family": "serif", "font.size": 8,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "legend.fontsize": 7.5})
ser = [("ablate-cap",      "(1) cap",                         "#257de0", "o"),
       ("ablate-counts",   "(3) counting coordination number", "#f47230", "s"),
       ("ablate-clip",     "(4) zero clip",                   "#00b894", "^"),
       ("ablate-xelement", "(5) partner parameters by index", "#f2a600", "D"),
       ("ablate-charge",   "(6) neutral partner reference",   "#ee7fac", "v")]
fig, ax = plt.subplots(figsize=(7.0, 2.9))
ax.axhspan(1e-11, TOL, color="0.94", zorder=0, lw=0)
ax.axhline(TOL, ls=(0, (2, 2)), c="0.45", lw=0.7, zorder=1)
ax.plot(Z, [el[f"{z}|fixed"] for z in Z], c="k", lw=0.9, zorder=4,
        label="all seven conventions")
for v, lab, c, m in ser:
    pts = [(z, el[f"{z}|{v}"]) for z in Z if el[f"{z}|{v}"] > TOL]
    ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=16, c=c, marker=m,
               edgecolors="white", linewidths=0.5, zorder=3, label=lab + " omitted")
# label the elements that the reference-polarizability and counting conventions move
place = {21: ((-4, 0), "right", "center"), 22: ((-3, 4), "right", "bottom"),
         23: ((0, -5), "center", "top")}
for z in (3, 11, 21, 22, 23, 24, 39, 41, 56, 57, 72, 73):
    y = max(el[f"{z}|{v}"] for v, *_ in ser)
    off, ha, va = place.get(z, ((0, 4.5), "center", "bottom"))
    ax.annotate(sym[z - 1], (z, y), xytext=off, textcoords="offset points",
                ha=ha, va=va, fontsize=6.5)
ax.set_yscale("log"); ax.set_ylim(1e-10, 30); ax.set_xlim(0, 86)
ax.set_yticks([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1])
ax.set_xticks(range(0, 90, 10)); ax.set_xticks(range(0, 86, 2), minor=True)
ax.minorticks_on(); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_xlabel(r"atomic number $Z$")
ax.set_ylabel("largest relative\nenergy difference")
ax.text(85.3, 1.6e-6, r"tolerance $10^{-6}$", ha="right", va="bottom", fontsize=6.5, color="0.35")
for s in ("top", "right"): ax.spines[s].set_visible(False)
h, l = ax.get_legend_handles_labels()
order = [1, 4, 2, 5, 3, 0]  # rows read (1) (3) (4) / (5) (6) all
fig.legend([h[i] for i in order], [l[i] for i in order], ncol=3, loc="upper center",
           bbox_to_anchor=(0.54, 1.0), frameon=False, handletextpad=0.3, columnspacing=1.2,
           borderaxespad=0.1)
fig.tight_layout(rect=(0, 0, 1, 0.885))
fig.savefig(out, bbox_inches="tight", pad_inches=0.02)
