#!/usr/bin/env python3
"""Benchmark: position of the published Rydberg-receiver enhancers relative to the bound, quantum quantities and the sensitivity × band form.

Inputs (data/):
  published/published_rows_scan.json      (Holloway, Sandidge, Nan, Gao, Wu 2026; literature scan)
  published/published_rows_fulltext.json  (Wang 2026, Wu 2025, Yang 2024, Zhou 2025; read from the full texts)
  mao2024_fig3c.json  (digitized Fig. 3c of Mao 2024), arc_quantum.json (ARC 3.10.2)
  derivation/regime.json  (HF regime: Chu share)
  fem/analysis.json   (NGSolve split-ring check, if present)
Bound forms: single Lorentzian G²·FBW ≤ D·λ³/(2π²V_p) (L_0 = 0 is taken, so the ratio is conservative);
2nd-order Butterworth in-band: peak×band ≤ [(4/π)·sin(π/4)]·D·λ³/(4π V_p).
Sensitivity form: bare-cell sensitivity S0, with the enhancer S = S0/G ⇒ S²/FBW ≥ S0²·2π²·V_p/(D·λ³)  (single Lorentzian)
  ⇒ for a given FBW the best reachable S_min = S0·√(2π² V_p FBW/(D λ³)).
Output: results/benchmark.json, results/benchmark_table.md, results/benchmark_quicklook.png
"""
import json, math, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = pathlib.Path(__file__).resolve().parent.parent
TAR = K / "data" / "published"
c = 299792458.0
lam_mm = lambda f: c / f * 1e3
bound_L = lambda f, Vp, D=1.5: D * lam_mm(f)**3 / (2 * math.pi**2 * Vp)
bound_IB = lambda f, Vp, D=1.5: D * lam_mm(f)**3 / (4 * math.pi * Vp)   # in-band minimum G², rectangular shape
bound_B2 = lambda f, Vp, D=1.5: (4 / math.pi) * math.sin(math.pi / 4) * D * lam_mm(f)**3 / (4 * math.pi * Vp)

scan = {r["name"]: r for r in json.load(open(TAR / "published_rows_scan.json"))["D_published"]}
extra = {r["name"]: r for r in json.load(open(TAR / "published_rows_fulltext.json"))["rows"]}
mao = json.load(open(K / "data" / "mao2024_fig3c.json"))
arc = json.load(open(K / "data" / "arc_quantum.json"))
regimes = json.load(open(K / "data" / "derivation" / "regime.json"))

S = []
def share_source(regime_name, name):
    if "Zhou" in name:
        return "ξ (filling factor) 62–66 dB + Chu/η 8–11 dB [computed, analysis/regimes.py]"
    if regime_name in ("HF", "VHF"):
        return "ξ = V_p/V_eff (field in a volume much larger than the cell) + η_rad ≤ Q_L/Q_Chu; raising Q does not close the margin"
    return "ξ = V_p/V_eff (concentrating the field on the probe volume; fringe, glass, field outside the cell); η ≈ 1; Q only trades G against band"
def add(name, source, f, G, Qlo, Qhi, Vp, regime_name, atom, D=1.5, note="", S0=None, Sres=None, shape="L"):
    ratios = []
    for Q in (Qlo, Qhi):
        gf = G**2 / Q
        if shape == "IB":   # G = in-band minimum, 1/Q = B: G²·B·(1 + B²/12) ≤ Dλ0³/(4πV_p)
            ratios.append(100 * gf * (1 + 1 / (12 * Q**2)) / bound_IB(f, Vp, D))
        else:
            ratios.append(100 * gf / (bound_B2(f, Vp, D) if shape == "B2" else bound_L(f, Vp, D)))
    r = {"design": name, "source": source, "f_Hz": f, "G": G, "Q_power_range": [Qlo, Qhi], "V_p_mm3": Vp, "D": D,
         "shape": {"B2": "2nd-order Butterworth in-band", "IB": "in-band minimum (rectangular, independent of line shape)"}.get(shape, "single Lorentzian"),
         "ratio_%_range": [min(ratios), max(ratios)], "regime": regime_name, "atom": atom, "note": note}
    # remaining margin: bound / measured; gain margin in the same band (dB, power) = 10 log10(margin); band factor at the same gain = margin
    share = [100 / o for o in r["ratio_%_range"]]
    r["remaining_share_factor_range"] = [min(share), max(share)]
    r["gain_share_dB_range"] = [10 * math.log10(min(share)), 10 * math.log10(max(share))]
    r["source_share"] = share_source(regime_name, name)
    if S0 and Sres:
        FBW = 1 / Qlo
        r["S0_bare"] = S0; r["S_enhancer"] = Sres; r["S0/S"] = S0 / Sres
        r["S_min_bound (same FBW, single Lorentzian)"] = S0 * math.sqrt(2 * math.pi**2 * Vp * FBW / (D * lam_mm(f)**3))
    S.append(r)

q = arc["off_resonance"]; rz = arc["resonant_Wu2025"]
at_44 = "Cs 44D5/2, AC Stark: α(mj=1/2) ≈ %.0f MHz·cm²/V² [ARC]" % q["Wang 2026 Size 4"]["alfa_mj_MHzcm2V2"]
# --- GHz regime ---
# Holloway Fig. 2(a) inset [source: holloway2022, p. 2]: "Num.: Quality factor = 1.307 GHz/FWHM ≅ 135",
# "Meas.: Quality factor = 1.309 GHz/FWHM ≅ 32"; the FWHM is of the plotted E-field curve → power Q = √3·Q_field (Lorentzian assumption).
# G: simulation 130, measurement "roughly 100" [source p. 2 text; Fig. 2(a) peak ≈ 19.5 V/m / 0.2 V/m ≈ 97]. The measured E was found at each RF
# frequency from the resonant AT relation (Eq. 1) [source p. 3]; detuning may widen the wings, the effect is small at the FWHM points (high field).
# V_p = volume between the plates 12 × 12 × 10.03 mm³ [source p. 2].
add("Holloway SRR (HFSS)", "APL 2022, 10.1063/5.0088532 [source, Fig. 2(a)]", 1.307e9, 130.0, math.sqrt(3) * 135, math.sqrt(3) * 135, 1444.32, "GHz", "Cs, resonant AT", note="Q = √3 × 135 (field FWHM)")
add("Holloway SRR (measured)", "APL 2022, 10.1063/5.0088532 [source, Fig. 2(a)]", 1.309e9, 100.0, math.sqrt(3) * 32, math.sqrt(3) * 32, 1444.32, "GHz", "Cs, resonant AT", note="Q = √3 × 32 (field FWHM); wings wider than a Lorentzian")
h = scan["Sandidge 15.096 GHz (HFSS)"]
add("Sandidge waveguide cavity 15.1 GHz (HFSS)", "TMTT 2024 / thesis 2026 [source]", 15.096e9, 20.4, 900.0, 900.0, 701.675, "GHz", "resonant AT")
h = scan["Sandidge 10.22 GHz (HFSS)"]
add("Sandidge waveguide cavity 10.2 GHz (HFSS)", "TMTT 2024 / thesis 2026 [source]", 10.2195e9, h["G"], h["Q_power"], h["Q_power"], 1570.8, "GHz", "resonant AT")
# Wu's F is the PEAK field at the open end; on a quarter-wave plate the coherent average over the gap = (2/π)·peak (field ∝ sin)
add("Wu PPR (FEM)", "Commun. Eng. 2026 [source]", 8e9, 27.0 * 2 / math.pi, 20.1062, 20.1062, 56.0, "GHz", "Cs, resonant AT", D=10**0.126, note="gap volume assumed")
add("Wu TSR (FEM)", "Commun. Eng. 2026 [source]", 8e9, 57.0 * 2 / math.pi, 56.5487, 56.5487, 19.95, "GHz", "Cs, resonant AT", D=10**0.142, note="gap volume assumed")
for name, f0, GdB, BW in [("Wang Size 3 (measured)", 3.0e9, 14.8, 1.8e9), ("Wang Size 4 (measured)", 2.05e9, 16.8, 0.9e9)]:
    G = 10**(GdB / 20); FBW = BW / f0
    for shp in ("IB",):   # wide band: one shape, the in-band minimum, independent of the line shape (G = reported band value)
        add(name + " — in-band minimum", "AWPL 2026, 10.1109/LAWP.2026.3667578 [source]", f0, G / math.sqrt(2),   # minimum G² over the half-power band = peak²/2

             1 / FBW, 1 / (FBW * 1.1 / 0.9) if "4" in name else 1 / FBW, 1000.0, "GHz (wide band)", at_44, shape=shp,
             note="2nd-order LC; the single-Lorentzian form does not hold over a wide band (counterexample T5)")
# Gao et al. AWPL 25(1):189, 2026 (10.1109/LAWP.2025.3621295) [source]: WR-284 based 3rd-order cascaded cavity (Chebyshev 0.5 dB),
# cell 2.5 mm diameter × 5 mm (p. 191), measurement: ≥ 27.2 dB, 2.781–3.008 GHz (−3 dB band 227.03 MHz, p. 192), peak 29.8 dB @ 2.906 GHz (AT, p. 192).
# In-band minimum form: G = 10^(27.2/20), B = 227.03 MHz / 2.8945 GHz; D unknown (waveguide aperture; D = 1.5 overestimates the ratio).
fg0 = (2.781e9 + 3.008e9) / 2; Bg = 227.03e6 / fg0
add("Gao cascaded cavity (measured) — in-band minimum", "AWPL 2026, 10.1109/LAWP.2025.3621295 [source]", fg0, 10**(27.2 / 20), 1 / Bg, 1 / Bg,
     math.pi * 1.25**2 * 5, "GHz (wide band)", "Cs 62D5/2 (paper)", shape="IB",
     note="3rd-order Chebyshev cavity; D unknown (waveguide aperture), D = 1.5 overestimates the ratio; peak G = 30.9")
add("Wu FP cavity (simulated, with cell)", "TAP 2025, 10.1109/TAP.2024.3480459 [source]", 8.57e9, 27.5, 435.0, 435.0, 5000.0, "GHz",
     "Cs 44D5/2→45P3/2 resonant: d = %.0f ea0, Ω/2π = %.2f MHz/(V/m) [ARC]" % (rz["d (mj=0.5->0.5, pi)_ea0"], rz["Omega/2pi per V/m (mj=0.5)_MHz"]),
     note="D unknown (open FP); D = 1.5 gives >100 % → the bound needs D ≥ 2.3–4.0", S0=56e-9, Sres=5e-9)
# --- HF/VHF regime ---
add("Yang PETR (measured)", "TAP 2024, 10.1109/TAP.2024.3385918 [source]", 250.5e6, 56.23, 96.38, math.sqrt(3) * 96.38, math.pi * 100 * 84, "VHF",
     "Cs 70S1/2 AC Stark heterodyne: α = %.1f MHz·cm²/V² [ARC; paper 591.5]" % q["Yang 2024 PETR"]["alfa_mj_MHzcm2V2"],
     note="feed is not a plane wave (PPWG); V_p cell", S0=97.44e-6, Sres=1.73e-6)
add("Zhou square spiral (measured)", "TAP 2025, 10.1109/TAP.2025.3596373 [source]", 15.54e6, 3981.07, 778.0, math.sqrt(3) * 778, math.pi * 0.25 * 2, "HF",
     "Cs 72D5/2 AC Stark: α(mj=1/2) = %.0f MHz·cm²/V² [ARC]" % q["Zhou 2025 helix"]["alfa_mj_MHzcm2V2"],
     note="Chu share 8–11 dB, filling factor 62–66 dB", S0=10.39e-6, Sres=2.60e-9)
# Wan 2026 AWPL [source]: MSRR 20.51 MHz; G = 944 = sensitivity ratio (the authors' definition E_MSRR/E_air, p. 22);
# FWHM 25 kHz from the AC-Stark shift versus frequency curve (shift ∝ E², i.e. a power curve → Q = 820); cell 20 mm × Ø10 mm; monopole antenna feed.
add("Wan MSRR (measured)", "AWPL 2026, 10.1109/LAWP.2025.3614240 [source]", 20.51e6, 27.46e-6 / 29.09e-9, 20.51e6 / 25e3, 20.51e6 / 25e3,
     math.pi * 25 * 20, "HF", "Cs 78D5/2 AC Stark heterodyne",
     note="monopole antenna feed (not a plane wave); G = S0/S; V_p cell", S0=27.46e-6, Sres=29.09e-9)
b = mao["t=0 mm (blue)"]
add("Mao spiral (simulated, Fig. 3c)", "TAP 2024, 10.1109/TAP.2024.3439862 [source + digitized]", b["f0_MHz"] * 1e6, b["peak"],
     b["Q_field = f0/FWHM_field"], b["Q_power = sqrt3*Q_field"], math.pi * 25 * 20, "HF",
     "Cs 64D5/2 AC Stark: α(mj=1/2) = %.0f MHz·cm²/V² [ARC; paper 5559 ≈ mj=3/2]" % q["Mao 2024 helix"]["alfa_mj_MHzcm2V2"],
     note="measured G = 8633 (with the same Q the ratio is ≈ 0.3 times)")
add("Nan RAFEF1 (measured), V_p = envelope", "arXiv:2610.35315 [source]", 93.97e6, 365.59, 313.23, 313.23, 1.15e6, "VHF",
     "Rb/Cs AC Stark", note="V_p = feed envelope; with the atom volume (1 cm³ assumed) %0.017")

# --- FEM check ---
fem = {}
p = K / "data" / "fem" / "analysis.json"
if p.exists():
    for name, r in json.load(open(p)).items():
        fem[name] = {"f0_GHz": r["f0_GHz (pole)"], "Q": r["Q = w0/(2γ)"], "rho_%": 100 * r["rho = pole share / Bode"],
                   "rho_mode_%": 100 * r.get("rho_mode = V_p/V_eff", float("nan")), "V_p_mm3": r["V_p_mm3"]}

out = {"rows": S, "fem": fem, "description": __doc__}
(K / "results").mkdir(exist_ok=True)
(K / "results" / "benchmark.json").write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float))
row = ["| Design | f | G | Q_power | V_p (mm³) | Shape | % of bound | Remaining margin: +dB in the same band / band × at the same gain | Source of margin | Regime | Atom (ARC) | Note |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
for r in S:
    fs = f"{r['f_Hz']/1e9:.3g} GHz" if r["f_Hz"] > 1e9 else f"{r['f_Hz']/1e6:.4g} MHz"
    q1, q2 = r["Q_power_range"]; o1, o2 = r["ratio_%_range"]
    row.append(f"| {r['design']} | {fs} | {r['G']:.3g} | {q1:.3g}–{q2:.3g} | {r['V_p_mm3']:.4g} | {r['shape']} | {o1:.2g}–{o2:.2g} | +{r['gain_share_dB_range'][0]:.1f}…{r['gain_share_dB_range'][1]:.1f} dB / ×{r['remaining_share_factor_range'][0]:.3g}…{r['remaining_share_factor_range'][1]:.3g} | {r['source_share']} | {r['regime']} | {r['atom']} | {r['note']} |")
row += ["", "Sensitivity × band (single Lorentzian, D = 1.5, same FBW): S_min = S0·√(2π² V_p FBW/(D λ³))", "",
          "| Design | S0 (bare) | S (enhancer) | S0/S | S_min (bound) |", "|---|---|---|---|---|"]
for r in S:
    if "S0/S" in r:
        row.append(f"| {r['design']} | {r['S0_bare']:.3g} V/cm/√Hz | {r['S_enhancer']:.3g} | {r['S0/S']:.3g} | {r['S_min_bound (same FBW, single Lorentzian)']:.3g} |")
(K / "results" / "benchmark_table.md").write_text("\n".join(row) + "\n")
print("\n".join(row)); print(json.dumps(fem, indent=1))

# --- figure ---
fig, ax = plt.subplots(figsize=(7.6, 4.2))
clr = {"GHz": "#1f6fb4", "GHz (wide band)": "#6aa6d8", "VHF": "#c0504d", "HF": "#8b2f2f"}
label = []
for r in S:
    if "single Lorentzian" in r["design"] and "Wang" in r["design"]:
        continue
    o1, o2 = r["ratio_%_range"]; f = r["f_Hz"] / 1e9; n = len(label) + 1
    isopen = "Wu FP" in r["design"]
    ax.plot([f, f], [o1, o2], "-", color=clr[r["regime"]], lw=2.5, alpha=0.7)
    ax.plot(f, math.sqrt(o1 * o2), "o", mfc="white" if isopen else clr[r["regime"]], mec=clr[r["regime"]], ms=6)
    ax.annotate(str(n), (f, math.sqrt(o1 * o2)), fontsize=7, xytext=(4, 2), textcoords="offset points")
    label.append(f"{n}: {r['design'].replace(' — in-band B2', ' (in-band)')}".replace("Wu FP cavity (simulated, with cell)", "Wu FP (simulated F = centre field)"))
    if isopen and "S0/S" in r:   # the same row with the SNR ratio (close to the volume average)
        g2 = r["S0/S"]**2; fbw = 1 / np.array(r["Q_power_range"])
        oo = 100 * g2 * fbw / bound_L(r["f_Hz"], r["V_p_mm3"])
        ax.plot([f, f], [oo.min(), oo.max()], "-", color=clr[r["regime"]], lw=2.5, alpha=0.7)
        ax.plot(f, math.sqrt(oo.min() * oo.max()), "s", color=clr[r["regime"]], ms=5)
        n += 1; ax.annotate(str(n), (f, math.sqrt(oo.min() * oo.max())), fontsize=7, xytext=(4, -9), textcoords="offset points")
        label.append(f"{n}: Wu FP, measured SNR ratio (S0/S = 11.2)")
for name, v in fem.items():
    ax.plot(v["f0_GHz"], v["rho_%"], "*", color="k", ms=11)
    ax.annotate("FEM", (v["f0_GHz"], v["rho_%"]), fontsize=7, xytext=(-18, -11), textcoords="offset points")
    label.append("★: FEM split ring (this work, NGSolve)")
    break
ax.axhline(100, color="0.3", lw=1, ls="--"); ax.text(0.012, 130, "bound (L₀ = 0)", fontsize=7, color="0.3")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-8, 1e3); ax.set_xlim(8e-3, 30)
ax.set_xlabel("frequency (GHz)"); ax.set_ylabel("G²·FBW / [D λ³/(2π² V_p)]  (%)")
ax.grid(True, which="both", lw=0.3, alpha=0.5)
ax2 = ax.twinx(); ax2.set_yscale("log"); ax2.set_ylim(ax.get_ylim())
tick = [1e2, 1e0, 1e-2, 1e-4, 1e-6, 1e-8]
ax2.set_yticks(tick); ax2.set_yticklabels([f"{10*math.log10(100/t):.0f}" for t in tick], fontsize=7)
ax2.set_ylabel("remaining margin: + dB in the same band", fontsize=8)
ax.set_title("Rydberg enhancers relative to the bound (D = 1.5; bar: uncertainty of the Q definition)", fontsize=8)
fig.text(0.715, 0.95, "\n".join(label), fontsize=6, va="top", family="DejaVu Sans")
fig.subplots_adjust(left=0.1, right=0.64, bottom=0.13, top=0.92)
fig.savefig(K / "results" / "benchmark_quicklook.png", dpi=200)
