#!/usr/bin/env python3
"""Figure 3: position of the published enhancers relative to the bound (Eq. 13), remaining margin (dB) on the right axis.

Input: data/table_margin.json (written by numbers/make_numbers_1.py; the same rows in the same order as Table II).
Output: figures/out/fig3_benchmark.pdf (+ .png preview). Single column: 8.5 cm (APS), printed as 246 pt = 8.65 cm in the REVTeX reprint column.
Text at printed size: capitals / digits ≥ 2 mm (ticks, legend, numbers 9.5 pt; axis labels 10 pt); grid 0.55 pt (APS lines ≥ 0.18 mm).
Bound line at 100 % (L0 = 0, D = 1.5).
Label numbers are the row order of Table II. Bars: uncertainty of the Q definition (field / power half width). Star: FEM split ring (Sec. III).
"""
import json, math, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = pathlib.Path(__file__).resolve().parent.parent
d = json.loads((K / "data/table_margin.json").read_text())
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "font.size": 9.5,
                     "axes.labelsize": 10, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 9.5,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42})
W1 = 8.5 / 2.54                       # APS single-column width (in)
fig, ax = plt.subplots(figsize=(W1, 3.2))
clr = {"GHz": "#1f5fa8", "VHF": "#b8452f", "HF": "#7a2a1f"}
ofs = {1: (-12, -1), 2: (5, 2), 3: (6, -2), 4: (-11, -4.8), 5: (5, -3.2), 6: (5, -10), 7: (-10, -3), 8: (-11, -2), 9: (5, -8), 10: (5, -7), 11: (5, 2), 12: (5, 2), 13: (5, 2), 14: (5, 2)}   # label positions for 9.5 pt numbers
ARROWED = set()   # no leader line needed (label 7 is left of the point)
# the indicative group (below the line of Table II) is drawn faded
for n, r in enumerate(d["rows"], 1):
    f, lo, hi, c = r["f_GHz"], r["lo"], r["hi"], clr[r["regime"]]
    al = 1.0 if r.get("group", "K") == "K" else 0.45
    mid = math.sqrt(lo * hi)
    if hi / lo > 1.01:
        ax.plot([f, f], [lo, hi], "-", color=c, lw=2.2, alpha=0.75 * al, solid_capstyle="butt")
    ax.plot(f, mid, "o" if r["kind"] == "M" else "s", mfc=c if r["kind"] == "M" else "white", mec=c, ms=4.2, mew=1.0, alpha=al)
    ok = {"arrowstyle": "-", "lw": 0.4, "color": "0.4", "shrinkA": 0, "shrinkB": 2.5} if n in ARROWED else None
    ax.annotate(str(n), (f, mid), fontsize=9.5, xytext=ofs.get(n, (4, 2)), textcoords="offset points", arrowprops=ok)
fe = d["fem"]
ax.plot(fe["f_GHz"], fe["ratio"], "*", color="k", ms=8)
ax.axhline(100, color="0.25", lw=0.9, ls="--")
ax.text(0.0125, 165, "limit", fontsize=9.5, color="0.25")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(7e-3, 30); ax.set_ylim(1e-6, 1e3)
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("Fraction of the applicable limit (%)", fontsize=10)   # no equation number on the axis; the caption gives it with \eqref
ax.grid(True, which="major", lw=0.55, alpha=0.5)
ax2 = ax.twinx(); ax2.set_yscale("log"); ax2.set_ylim(ax.get_ylim())
tick = [1e2, 1e1, 1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
ax2.set_yticks(tick); ax2.set_yticklabels([f"{10*math.log10(100/t):.0f}" for t in tick], fontsize=9.5)
ax2.minorticks_off()
ax2.set_ylabel("Headroom (dB)", fontsize=10)
# legend: filled circle measurement, open square simulation
ax.plot([], [], "o", color="0.3", ms=4, label="measured")
ax.plot([], [], "s", mfc="white", mec="0.3", ms=4, label="simulated")
ax.plot([], [], "o", color="0.3", ms=4, alpha=0.45, label="indicative")
ax.plot([], [], "*", color="k", ms=7, label="split ring, full wave")   # no section number in the legend
ax.legend(loc="lower right", fontsize=9.5, frameon=True, framealpha=0.9, handletextpad=0.7, borderpad=0.4)
fig.subplots_adjust(left=0.165, right=0.865, bottom=0.14, top=0.965)
(K / "figures" / "out").mkdir(parents=True, exist_ok=True)
fig.savefig(K / "figures" / "out" / "fig3_benchmark.pdf")
fig.savefig(K / "figures" / "out" / "fig3_benchmark.png", dpi=220)
print("written:", K / "figures" / "out" / "fig3_benchmark.pdf")
