#!/usr/bin/env python3
"""Figure 2: passive enhancer designs approaching the bound.
(a) Share of the bound (pole share ρ) ↔ slot / wavelength g/λ0: two rings, one slot block (series Lg 20, t 60 mm, V_p = the whole slot) and
    short-circuited quarter-wave plates (V_p = the whole gap and 70 % at the open end). Star: design with mesh convergence (k4). Horizontal line: bound.
    Vertical line: g = λ0/50 (lower limit of the pre-registration).
(b) Receive curve G²(f)/G²_peak of the best design (FEM points) and the Lorentzian of the pole fit.
Input: data/enhancer/analysis.json (analysis/enhancer_analysis.py) and the *_sweep.json file of the best design.
Output: figures/out/fig2_approaching_bound.pdf (+ .png) and figures/out/fig2_data.json.
Style: serif, TrueType. Width 8.5 cm (APS single column; printed as 246 pt = 8.65 cm in the REVTeX reprint column);
text at printed size: capitals / digits ≥ 2 mm (ticks, legend, notes 9.5 pt; axis labels 10 pt).
Usage: python figures/fig2_approaching_bound.py <name of the best design> <direction name (+x, -x, +z)>
       (the article: python figures/fig2_approaching_bound.py k4_mesh2_pml +z)
"""
import json, math, pathlib, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = pathlib.Path(__file__).resolve().parent.parent
S = K / "data/enhancer"
BLUE = (0, 0.447, 0.698); RED = (0.835, 0.369, 0); GREEN = (0, 0.62, 0.45)
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "font.size": 9.5,
                     "axes.labelsize": 10, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "legend.fontsize": 9.5,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42})


def main(best, dir_):
    an = json.loads((S / "analysis.json").read_text())
    data = {"plate": [], "keyhole": [], "en_good": best}
    for name, o in sorted(an.items()):
        if o["family"] == "folded" and name.startswith(("b2f_", "b4_", "b5_", "b6_", "b7_")):
            for s in o["choices"]:
                data["plate"].append({"file": name, "k": s["k"], "g/lam0": s["g/lam0"], "rho": s["rho_pole"], "xi": s.get("xi_energy (P·Rd/c removed)"),
                                      "Q": s["Q"], "Vp/lam3": s["V_p/lam0^3"]})
        if o["family"] == "keyhole":
            s = o["choices"][0]
            data["keyhole"].append({"file": name, "g/lam0": s["g/lam0"], "rho": s["rho_pole"], "xi": s.get("xi_energy (P·Rd/c removed)"),
                                    "Q": s["Q"], "Vp/lam3": s["V_p/lam0^3"]})
    W1 = 8.5 / 2.54                                                   # APS single-column width (in)
    fig, (a, b) = plt.subplots(2, 1, figsize=(W1, 4.45), gridspec_kw={"height_ratios": [1.55, 1]})   # (a) taller: the legend fits below the curves
    fig.subplots_adjust(left=0.165, right=0.955, top=0.985, bottom=0.085, hspace=0.30)
    pk = sorted([(v["g/lam0"], v["rho"]) for v in data["keyhole"] if "_Lg20_t60" in v["file"]])
    a.plot(*zip(*pk), ls="-", marker="s", ms=3.4, color=RED, lw=1.0, label="loop-gap block, whole gap")
    for k, (ls, mfc, et) in zip((3, 0), (("--", BLUE, "plate, outer 70% of gap"), (":", "none", "plate, whole gap"))):
        pts = sorted([(v["g/lam0"], v["rho"]) for v in data["plate"] if v["k"] == k])
        a.plot(*zip(*pts), ls=ls, marker="o", ms=3.2, color=BLUE, mfc=mfc, lw=1.0, label=et)
    eo = an[f"{best}_sweep.json"]["choices"][0]
    a.plot(eo["g/lam0"], eo["rho_pole"], marker="*", ms=7, color="k", ls="none", label="verified design")
    data["en_good_point"] = {"g/lam0": eo["g/lam0"], "rho": eo["rho_pole"]}
    a.axhline(1.0, color="k", lw=1.0); a.text(0.062, 1.025, "limit", fontsize=9.5)
    a.axvline(0.02, color="0.5", lw=0.6, ls=":")
    a.set_xlim(0, 0.08); a.set_ylim(0.05, 1.1)
    a.set_xlabel(r"gap width $g/\lambda_0$"); a.set_ylabel(r"$G^2\,\mathrm{FBW}$ / limit")
    a.legend(loc="lower right", fontsize=9.5, frameon=False, handlelength=1.8, borderaxespad=0.3, labelspacing=0.2, borderpad=0.2)
    a.text(0.03, 0.06, "(a)", transform=a.transAxes)   # legend at the lower right, (a) at the lower left

    d = json.loads((S / f"{best}_sweep.json").read_text()); o = an[f"{best}_sweep.json"]["choices"][0]
    f = np.array([n["f_Hz"] for n in d["points"]]); g2 = np.array([n["recv_G2"][dir_][0] for n in d["points"]])
    f0 = o["f0_GHz"] * 1e9; Q = o["Q"]; e = o["curve"][dir_]
    ff = np.linspace(f[0], f[-1], 400); lor = 1 / (1 + (2 * Q * (ff - f0) / f0) ** 2)
    b.plot((ff / f0 - 1) * 100, lor, color=BLUE, lw=1.1, label="single pole")
    b.plot((f / f0 - 1) * 100, g2 / e["G2_peak"], "o", ms=3.2, mfc="none", mec=RED, mew=0.9, label="FEM")
    b.set_xlabel(r"$(f-f_0)/f_0$ (%)"); b.set_ylabel(r"$G^2/G^2_{\max}$")
    b.set_ylim(0, 1.08); b.legend(loc="upper right", fontsize=9.5, frameon=False, handlelength=1.6)
    b.text(0.03, 0.86, "(b)", transform=b.transAxes)
    data["curve"] = {"f_Hz": f.tolist(), "G2": g2.tolist(), "f0_Hz": f0, "Q": Q, "dir": dir_}
    for ax in (a, b):
        ax.tick_params(direction="in", which="both", top=True, right=True, length=2.5)
    (K / "figures/out").mkdir(parents=True, exist_ok=True)
    fig.savefig(K / "figures/out/fig2_approaching_bound.pdf"); fig.savefig(K / "figures/out/fig2_approaching_bound.png", dpi=300)
    (K / "figures/out/fig2_data.json").write_text(json.dumps(data, indent=1, ensure_ascii=False, default=float))
    print("written: figures/out/fig2_approaching_bound.pdf, figures/out/fig2_data.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
