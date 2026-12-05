#!/usr/bin/env python3
"""Figure 4: sensitivity–band law and the published sensitivity gains.
(a) Measured sensitivity gain S0/S ↔ x = (V_p/λ³)·FBW; line: bound G = sqrt(D/(2π² x)), D = 1.5. Filled circle: homogeneous row;
    open triangle: indicative (feed not a plane wave, or D / Q not reported). Horizontal bar: Q definition / Q range.
(b) Resonator band f0/Q ↔ f0; hatched band: published atomic instantaneous bandwidths 0.46–10 MHz (list BA of analysis/sensitivity_band.py).
Input: data/enhancer/sensitivity_band.json (analysis/sensitivity_band.py). Output: figures/out/fig4_sensitivity_band.pdf (+ .png).
Style: serif, TrueType; colours blue [0 .447 .698], cinnabar [.835 .369 0].
Width 8.5 cm (APS single column; printed as 246 pt = 8.65 cm in the REVTeX reprint column); text at printed size: capitals / digits ≥ 2 mm
(ticks, legend, numbers, notes 9.5 pt; axis labels 10 pt); "excluded by the limit" parallel to the bound line, 6 pt above it.
"""
import json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = pathlib.Path(__file__).resolve().parent.parent
d = json.loads((K / "data/enhancer/sensitivity_band.json").read_text())
BLUE = (0, 0.447, 0.698); RED = (0.835, 0.369, 0); D = d["D"]
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "font.size": 9.5,
                     "axes.labelsize": 10, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 9.5,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42})
W1 = 8.5 / 2.54                       # APS single-column width (in)
fig, (a, b) = plt.subplots(2, 1, figsize=(W1, 4.5), gridspec_kw={"height_ratios": [1.1, 0.9]})
fig.subplots_adjust(left=0.17, right=0.955, top=0.985, bottom=0.095, hspace=0.27)

x = np.geomspace(1e-17, 1e-2, 200)
a.loglog(x, np.sqrt(D / (2 * math.pi**2 * x)), color="k", lw=1.1)
a.fill_between(x, np.sqrt(D / (2 * math.pi**2 * x)), 1e9, color="0.88", lw=0)
XE = 3e-10                            # text parallel to the bound line, 6 pt normal distance from the point x = XE of the line (angle after the limits)
ex = a.annotate("excluded by the limit", (XE, math.sqrt(D / (2 * math.pi**2 * XE))), fontsize=9.5, color="0.3", textcoords="offset points",
                xytext=(0, 0), ha="center", va="bottom", rotation_mode="anchor")
# the Sandidge row is not drawn (Q_L of the sensitivity measurement not reported; the text gives it as a Q_L condition). Numbers are the table rows.
# numbers offset from the marker in pt (before: data factor); (a) all left of the marker, (b) 5 on the left, the others on the right
LEFT_POS, RIGHT_POS = (-10.2, -3.2), (5.4, -3.2)
shift = {i: LEFT_POS for i in range(1, 7)}; shift[3] = (LEFT_POS[0], -3.8)          # 3: slightly below marker 4
kb = {i: (LEFT_POS if i == 5 else RIGHT_POS) for i in range(1, 7)}
for i, o in enumerate([r for r in d["rows"] if not r["name"].startswith("Waveguide cavity")], 1):
    xs = o["x = (Vp/lam3)·FBW"]; xm = math.sqrt(xs[0] * xs[1]); G = o["G_measured (S0/S)"]
    kw = ({"marker": "o", "mfc": BLUE, "mec": BLUE, "ms": 4.2} if o["homog"] else {"marker": "^", "mfc": "none", "mec": RED, "ms": 4.4, "mew": 0.9})
    a.plot([min(xs), max(xs)], [G, G], color=kw["mec"], lw=0.8)
    a.plot(xm, G, ls="none", **kw)
    a.annotate(str(i), (xm, G), xytext=shift[i], textcoords="offset points", fontsize=9.5)
    f0 = o["f"]; rb = o["res_band_Hz"]
    b.plot([f0, f0], [min(rb), max(rb)], color=kw["mec"], lw=0.8)
    b.plot(f0, math.sqrt(rb[0] * rb[1]), ls="none", **kw)
    b.annotate(str(i), (f0, math.sqrt(rb[0] * rb[1])), xytext=kb[i], textcoords="offset points", fontsize=9.5)
a.set_xlim(1e-17, 1e-2); a.set_ylim(5, 3e8)
a.set_xlabel(r"$(V_p/\lambda^3)\,\mathrm{FBW}$"); a.set_ylabel(r"sensitivity gain $S_0/S$")
a.text(0.03, 0.06, "(a)", transform=a.transAxes)
a.plot([], [], "o", color=BLUE, ms=4.2, label="homogeneous"); a.plot([], [], "^", mfc="none", mec=RED, ms=4.4, label="indicative")
a.plot([], [], "k-", lw=1.1, label=r"limit, $D=1.5$")
a.legend(loc="upper right", fontsize=9.5, frameon=False, handlelength=1.4, borderaxespad=0.2)

ba = [e["B_a_Hz"] for e in d["B_a"] if e["B_a_Hz"] <= 10e6]
b.axhspan(min(ba), max(ba), color=BLUE, alpha=0.15, lw=0)
b.text(6e8, 3.8e6, r"atomic bandwidth $B_a$", fontsize=9.5, color=BLUE)   # in the upper half of the band, right of bar 4
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(8e6, 3e10); b.set_ylim(5e3, 1e9)
b.set_xlabel(r"$f_0$ (Hz)"); b.set_ylabel(r"resonator band $f_0/Q$ (Hz)")
b.text(0.03, 0.88, "(b)", transform=b.transAxes)
for ax in (a, b):
    ax.tick_params(direction="in", which="both", top=True, right=True, length=2.5)
# on-screen slope of the bound line (after the limits and margins are fixed): text parallel to it, 6 pt normal distance
p1, p2 = a.transData.transform([(XE / 10, math.sqrt(D / (2 * math.pi**2 * XE / 10))), (XE * 10, math.sqrt(D / (2 * math.pi**2 * XE * 10)))])
angle = math.degrees(math.atan2(p2[1] - p1[1], p2[0] - p1[0])); ex.set_rotation(angle)
ex.set_position((-6 * math.sin(math.radians(angle)), 6 * math.cos(math.radians(angle))))
(K / "figures/out").mkdir(parents=True, exist_ok=True)
fig.savefig(K / "figures/out/fig4_sensitivity_band.pdf"); fig.savefig(K / "figures/out/fig4_sensitivity_band.png", dpi=300)
print("written: figures/out/fig4_sensitivity_band.pdf")
