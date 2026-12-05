#!/usr/bin/env python3
"""Figure 5: closure of the sum rule (Eq. 12) with frequency, closed-form examples.
N(W) = ∫_0^W Re Z dω / [π d²/(2 ε0 V_p)]; sphere (L0 = 1/3 → 2/3), TEM line with glass (L0 = 0 → 1), Lorentz dispersive lossy glass (→ 1).
Upper panel N; lower panel remaining gap (1 − L0) − N (log), 1/W tail. Horizontal axis: probe size / wavelength (sphere 2b/λ, line ℓ/λ).
Input: data/enhancer/appendix_a.json (analysis/appendix_a.py). Output: figures/out/fig5_closure.pdf (+ .png).
Width 8.5 cm (APS single column; printed as 246 pt = 8.65 cm in the REVTeX reprint column); text at printed size: capitals / digits ≥ 2 mm
(ticks, legend 9.5 pt; axis labels 10 pt); legend above panel (a); prediction lines 0.55 pt (APS lines ≥ 0.18 mm).
"""
import json, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = pathlib.Path(__file__).resolve().parent.parent
d = json.loads((K / "data/enhancer/appendix_a.json").read_text())
BLUE = (0, 0.447, 0.698); RED = (0.835, 0.369, 0); GREEN = (0, 0.62, 0.451)
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "font.size": 9.5,
                     "axes.labelsize": 10, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 9.5,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42})
W1 = 8.5 / 2.54                       # APS single-column width (in)
fig, (a, b) = plt.subplots(2, 1, figsize=(W1, 4.1), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
fig.subplots_adjust(left=0.175, right=0.955, top=0.845, bottom=0.105, hspace=0.12)
for name, clr, ls, et in (("A_sphere", BLUE, "-", "sphere, $L_0=1/3$"), ("B_TEM_glass", RED, (0, (3, 2)), "TEM line, touching glass"),
                         ("C_TEM_Lorentz_glass", GREEN, "-.", "TEM line, lossy Lorentz glass")):
    o = d[name]; x = np.array(o["length/lambda"]); N = np.array(o["N"])
    a.semilogx(x, N, color=clr, ls=ls, lw=1.1, label=et)
    a.axhline(o["pred"], color="0.6", lw=0.55, zorder=0)
    b.loglog(x, np.abs(o["pred"] - N), color=clr, ls=ls, lw=0.8)
a.set_ylim(0, 1.08); a.set_ylabel(r"$N(W)$"); a.legend(loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.3, fontsize=9.5, frameon=False, labelspacing=0.35)   # 9.5 pt legend: does not fit inside panel (a)
# (it covers the rising curves) → above the panel, outside the axes
b.set_ylim(1e-5, 2); b.set_xlim(0.02, 600); b.set_ylabel(r"$|1-L_0-N|$"); b.set_xlabel(r"probe size / wavelength at $W$")
for ax in (a, b):
    ax.tick_params(direction="in", which="both", top=True, right=True, length=2.5)
(K / "figures/out").mkdir(parents=True, exist_ok=True)
fig.savefig(K / "figures/out/fig5_closure.pdf"); fig.savefig(K / "figures/out/fig5_closure.png", dpi=300)
print("written: figures/out/fig5_closure.pdf")
