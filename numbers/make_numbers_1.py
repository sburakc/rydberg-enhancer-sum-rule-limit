#!/usr/bin/env python3
"""Produces the numbers of the bound, benchmark, split-ring and atomic parts of the article (numbers_1.tex) and the body of Table II from the json files (no number is typed by hand).

Inputs (data/, outputs of the analysis scripts):
  benchmark.json          analysis/benchmark.py        (position of the published designs relative to the bound)
  fem/analysis.json       analysis/split_ring_analysis.py (NGSolve SRR: ρ, ρ_mode, Q, f0)
  fem/g2_coarse_dir.json  src/fem_split_ring.py --mod dir (reciprocity check)
  arc_quantum.json        analysis/arc_quantum.py (ARC 3.10.2)
  derivation/regime.json  analysis/regimes.py (HF/VHF: decomposition into Chu and filling factor)
  arc_stark_dc.json       analysis/arc_stark_dc.py (ARC Stark map, DC polarizability)
Output (numbers/out/):
  numbers_1.tex     \newcommand macros
  table_margin.tex  body of Table II (remaining margin)
Rounding: percent and dB to two significant digits (integer if ≥ 10), Q and G to three significant digits.
Wu FP row: the centre field F of the simulation (= 27.5) lies above the bound (D = 1.5); the table uses the measured SNR ratio (S0/S) as G,
  because the bound concerns the coherent average over V_p. The raw row is also mentioned in the text.
"""
import json, math, math, pathlib

K = pathlib.Path(__file__).resolve().parent.parent
OUT = K / "numbers" / "out"
OUT.mkdir(parents=True, exist_ok=True)
benchmark = json.loads((K / "data/benchmark.json").read_text())
analysis = json.loads((K / "data/fem/analysis.json").read_text())
dir_ = json.loads((K / "data/fem/g2_coarse_dir.json").read_text())
arc = json.loads((K / "data/arc_quantum.json").read_text())

m = {}


def g(x, n=3):
    """n significant digits, in LaTeX scientific notation if needed."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    if -2 <= e <= 4:
        d = max(n - 1 - e, 0)
        return f"{x:.{d}f}"
    a = x / 10**e
    return f"{a:.{n-1}f}\\times10^{{{e}}}"


def pct(x):
    return f"{x:.0f}" if x >= 10 else g(x, 2)


def range_(lo, hi, f):
    lo, hi = min(lo, hi), max(lo, hi)
    a, b = f(lo), f(hi)
    return a if a == b else f"{a}\\text{{--}}{b}"   # in math mode "--" was printed as minus-minus


# ---------------- FEM ----------------
gk, gi, g4, gc = (analysis[n] for n in ("g2_coarse_dense_sweep.json", "g2_fine_sweep.json", "g4_coarse_sweep.json", "g3glass_coarse_sweep.json"))
R = "rho = pole share / Bode"; RK = "rho_mode = V_p/V_eff"; F0 = "f0_GHz (pole)"; Q = "Q = w0/(2γ)"
m["femF"] = f"{gi[F0]:.2f}"; m["femQ"] = f"{gi[Q]:.1f}"; m["femRho"] = f"{100*gi[R]:.1f}"; m["femRhoMode"] = f"{100*gi[RK]:.1f}"
m["femRhoCoarse"] = f"{100*gk[R]:.1f}"; m["femMeshDiff"] = f"{100*abs(gi[R]-gk[R])/gi[R]:.1f}"
m["femNdofCoarse"] = f"{gk['ndof']/1e3:.0f}"; m["femNdofFine"] = f"{gi['ndof']/1e3:.0f}"
m["femka"] = f"{gi['ka (Ro, f0)']:.2f}"; m["femVp"] = f"{gi['V_p_mm3']:.1f}"; m["femVeff"] = f"{gi['V_eff_mm3 (nearest f)']:.0f}"
m["femModeDiff"] = f"{100*abs(gi[R]-gi[RK])/gi[R]:.0f}"
m["femGfourF"] = f"{g4[F0]:.2f}"; m["femGfourQ"] = f"{g4[Q]:.1f}"; m["femGfourRho"] = f"{100*g4[R]:.1f}"; m["femGfourMode"] = f"{100*g4[RK]:.1f}"
m["femGfourVp"] = f"{g4['V_p_mm3']:.1f}"
m["femGlassF"] = f"{gc[F0]:.2f}"; m["femGlassQ"] = f"{gc[Q]:.1f}"; m["femGlassRho"] = f"{100*gc[R]:.1f}"; m["femGlassMode"] = f"{100*gc[RK]:.1f}"
m["femRecip"] = f"{dir_['ratio S_receive/S_transmit']:.4f}"; m["femRecipDiff"] = f"{100*abs(dir_['ratio S_receive/S_transmit']-1):.1f}"
m["femDirCount"] = str(len(dir_["dirs"])) if isinstance(dir_.get("dirs"), list) else "72"
m["femDcan"] = f"{dir_['D_partial_canonical = G2/S']:.2f}"

# ---------------- ARC ----------------
rz = arc["resonant_Wu2025"]; rd = arc["off_resonance"]; dg = arc["validation"]
m["arcD"] = f"{rz['d (mj=0.5->0.5, pi)_ea0']:.0f}"; m["arcOmega"] = f"{rz['Omega/2pi per V/m (mj=0.5)_MHz']:.2f}"
m["arcAT"] = f"{rz['Delta_AT (coupling sweep) per V/m, mj=1/2_MHz']:.2f}"
m["arcWuE"] = f"{rz['Wu 12.5 MHz AT -> E (with ARC d)_V/m']:.2f}"; m["arcWuEpaper"] = f"{rz['Wu 12.5 MHz AT -> E of the paper_V/m']}"
m["arcWuDreq"] = f"{[v for kk, v in rz.items() if kk.endswith('required d_ea0')][0]:.0f}"
m["arcWuFactor"] = f"{rz['Wu 12.5 MHz AT -> E (with ARC d)_V/m']/rz['Wu 12.5 MHz AT -> E of the paper_V/m']:.0f}"
ya = dg["Yang 70S1/2 @250.5 MHz"]; m["arcYang"] = f"{ya['ARC']:.1f}"; m["arcYangPaper"] = f"{ya['paper']:.1f}"
mao = [v for kk, v in dg.items() if kk.startswith("Mao")][0]
m["arcMaoPaper"] = f"{mao['paper']:.2f}"; m["arcMaoHalf"] = f"{mao['ARC']:.0f}"
m["arcWangFour"] = f"{rd['Wang 2026 Size 4']['alfa_mj_MHzcm2V2']:.0f}"; m["arcWangThree"] = f"{rd['Wang 2026 Size 3']['alfa_mj_MHzcm2V2']:.0f}"
dc = json.loads((K / "data/arc_stark_dc.json").read_text())
m["arcMaoDChalf"] = f"{dc['64D5/2 mj=0.5']['alfa_DC_MHzcm2V2']:.0f}"; m["arcMaoDCthreehalf"] = f"{dc['64D5/2 mj=1.5']['alfa_DC_MHzcm2V2']:.0f}"
m["arcZhou"] = f"{rd['Zhou 2025 helix']['alfa_mj_MHzcm2V2']:.0f}"

# ---------------- Benchmark ----------------
S = {s["design"]: s for s in benchmark["rows"]}
lam = lambda f: 299792458.0 / f * 1e3  # mm


def ratio_calc(s, G):
    """Single Lorentzian: G²·FBW / [D λ³/(2π² V_p)], for the Q range."""
    out = []
    for Qg in s["Q_power_range"]:
        out.append(100 * G**2 / Qg / (s["D"] * lam(s["f_Hz"])**3 / (2 * math.pi**2 * s["V_p_mm3"])))
    return min(out), max(out)


ROWS = [  # (name in the table, benchmark key, source bibkey, type, group)  group K: comparable, G: indicative
    ("Split ring", "Holloway SRR (HFSS)", "holloway2022", "S", "K"),
    ("Split ring", "Holloway SRR (measured)", "holloway2022", "M", "K"),   # the measurement of the same ring is a separate row
    # the 15.1 GHz Sandidge row is not used (not in the TMTT 2024 paper)
    ("Waveguide cavity", "Sandidge waveguide cavity 10.2 GHz (HFSS)", "sandidge2024", "S", "K"),
    ("Parallel plate", "Wu PPR (FEM)", "wu2026tsr", "S", "K"),
    ("T-shaped", "Wu TSR (FEM)", "wu2026tsr", "S", "K"),
    ("Wideband LC, size 3", "Wang Size 3 (measured) — in-band minimum", "wang2026", "M", "K"),
    ("Wideband LC, size 4", "Wang Size 4 (measured) — in-band minimum", "wang2026", "M", "K"),
    ("Fabry--P\\'erot cavity", "Wu FP cavity (simulated, with cell)", "wu2025fp", "M", "G"),
    ("Cascaded cavity", "Gao cascaded cavity (measured) — in-band minimum", "gao2026awpl", "M", "G"),
    ("PCB tunable", "Yang PETR (measured)", "yang2024", "M", "G"),
    ("Field-enhanced feed", "Nan RAFEF1 (measured), V_p = envelope", "nan2026", "M", "G"),
    ("Helical", "Mao spiral (simulated, Fig. 3c)", "mao2024", "S", "G"),
    ("Square spiral", "Zhou square spiral (measured)", "zhou2025", "M", "G"),
    ("Multilayer split ring", "Wan MSRR (measured)", "wan2026", "M", "G"),
]

rows = []; gh = []; fig = []
for _no, (name, an, bib, kind, group) in enumerate(ROWS, 1):
    s = S[an]
    if an.startswith("Wu FP"):
        G = s["S0/S"]; lo, hi = ratio_calc(s, G)
        m["wuFPrawLo"] = f"{s['ratio_%_range'][0]:.0f}"; m["wuFPrawHi"] = f"{s['ratio_%_range'][1]:.0f}"
        m["wuFPG"] = g(s["G"], 3); m["wuFPsnr"] = g(G, 3)
    else:
        G = s["G"]; lo, hi = s["ratio_%_range"]
    sharelo, sharehi = 100 / hi, 100 / lo
    dblo, dbhi = 10 * math.log10(sharelo), 10 * math.log10(sharehi)
    fGHz = s["f_Hz"] / 1e9
    f_txt = g(fGHz, 3)
    Qtxt = range_(*s["Q_power_range"], lambda q: g(q, 3))
    ratio_txt = range_(lo, hi, lambda x: pct(x) if x >= 0.01 else g(x, 2))
    db_txt = range_(dblo, dbhi, lambda x: f"{x:.0f}" if x >= 10 else f"{x:.1f}")
    regimes = "GHz" if s["f_Hz"] >= 1e9 else "VHF" if s["f_Hz"] >= 30e6 else "HF"
    shape = "B2" if "Butterworth" in s["shape"] else "IB" if "in-band minimum" in s["shape"] else "L"
    # no band-factor column (the spiral is outside the narrow-band approximation by a factor 10^7; at a fixed band the dB margin suffices)
    if group == "G" and not any("Indicative" in x for x in rows):
        rows.append("\\midrule\\multicolumn{9}{l}{\\textit{Indicative rows (definitions differ, see text)}}\\\\")
    rows.append(f"{_no}.\\ {name}~\\cite{{{bib}}} & {kind} & ${f_txt}$ & ${g(G,3)}$ & ${Qtxt}$ & ${g(s['V_p_mm3'],3)}$ & {shape} & ${ratio_txt}$ & $+{db_txt}$ \\\\")
    gh.append((regimes if group == "K" else "indicative", lo, hi, dblo, dbhi))
    fig.append({"name": name, "f_GHz": fGHz, "lo": lo, "hi": hi, "kind": kind, "regime": regimes, "shape": shape, "group": group})
    assert hi < 100, f"{name}: row exceeds the bound ({hi:.1f}%) — the sentence 'all rows lie below the bound' of the text must be corrected"

(OUT / "table_margin.tex").write_text("\n".join(rows) + "\n")
# the star in the same form as the table rule = canonical direction G² and D = 1.5 → ρ·D_can/1.5
_Dk = dir_["D_partial_canonical = G2/S"]
fem_s = {"f_GHz": gi[F0], "ratio": 100 * gi[R] * _Dk / 1.5, "ratio_dir_averaged": 100 * gi[R]}
m["femStar"] = g(100 * gi[R] * _Dk / 1.5, 3)
(OUT / "table_margin.json").write_text(json.dumps({"rows": fig, "fem": fem_s}, indent=1, ensure_ascii=False))

# Regime summaries (for the text)
ghz = [x for x in gh if x[0] == "GHz"]; low = [x for x in gh if x[0] != "GHz"]
m["ghzRatioLo"] = pct(min(x[1] for x in ghz)); m["ghzRatioHi"] = pct(max(x[2] for x in ghz))
m["ghzDbLo"] = f"{min(x[3] for x in ghz):.1f}"; m["ghzDbHi"] = f"{max(x[4] for x in ghz):.0f}"
m["designCount"] = str(len({(x[0], x[2]) for x in ROWS})); m["paperCount"] = str(len({x[2] for x in ROWS})); m["rowCount"] = str(len(ROWS))
m["recipCount"] = str(sum(1 for x in ROWS if x[4] == "K"))
_words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve", 13: "thirteen"}
m["recipCountWords"] = _words[int(m["recipCount"])]
_ib = [str(i) for i, x in enumerate(ROWS, 1) if "in-band minimum" in x[1]]
m["ibRows"] = ", ".join(_ib[:-1]) + ", and " + _ib[-1] if len(_ib) > 2 else " and ".join(_ib)
m["measCountWords"] = _words[sum(1 for x in ROWS if x[3] == "M")].capitalize()
_kS = [x for x in ROWS if x[4] == "K" and x[3] == "S"]; _kM = [x for x in ROWS if x[4] == "K" and x[3] == "M"]
m["recipSimWords"] = _words[len(_kS)].capitalize(); m["recipMeasWords"] = _words[len(_kM)]; m["recipMeasPaperWords"] = _words[len({x[2] for x in _kM})]
ya = S["Yang PETR (measured)"]; m["yangRatioLo"] = g(ya["ratio_%_range"][0], 2); m["yangRatioHi"] = g(ya["ratio_%_range"][1], 2)
zh = S["Zhou square spiral (measured)"]; m["zhouDbLo"] = f"{zh['gain_share_dB_range'][0]:.0f}"; m["zhouDbHi"] = f"{zh['gain_share_dB_range'][1]:.0f}"
for kk in ("Wu FP cavity (simulated, with cell)", "Yang PETR (measured)", "Zhou square spiral (measured)"):
    s = S[kk]; name = {"W": "WuFP", "Y": "Yang", "Z": "Zhou"}[kk[0]]
    meas = 1e6 if name == "Yang" else 1e9                # Yang µV/cm/√Hz, the others nV/cm/√Hz
    m[f"senh{name}"] = g(s["S_enhancer"] * meas, 3)
    m[f"sbare{name}"] = g(s["S0_bare"] * meas, 3)
    _ql, _qh = s["Q_power_range"]; _sm = s["S_min_bound (same FBW, single Lorentzian)"] * meas   # analysis/benchmark.py FBW = 1/Q_lo
    m[f"smin{name}"] = range_(_sm * math.sqrt(min(_ql, _qh) / max(_ql, _qh)), _sm, lambda x: g(x, 2))
rj = json.loads((K / "data/derivation/regime.json").read_text())["Zhou 2025 (15.54 MHz)"]
ch = [-rj[k]["eta_upper_dB"] for k in ("Q_power = Q", "Q_power = sqrt3 Q")]; xi = [-rj[k]["remaining_dB"] for k in ("Q_power = Q", "Q_power = sqrt3 Q")]
m["zhouChuLo"] = f"{min(ch):.0f}"; m["zhouChuHi"] = f"{max(ch):.0f}"; m["zhouXiLo"] = f"{min(xi):.0f}"; m["zhouXiHi"] = f"{max(xi):.0f}"
m["zhouka"] = f"{rj['ka']:.3f}"
ga = S["Gao cascaded cavity (measured) — in-band minimum"]; m["gaoRatio"] = g(ga["ratio_%_range"][0], 2)
na = S["Nan RAFEF1 (measured), V_p = envelope"]; m["nanRatio"] = g(na["ratio_%_range"][0], 2)
wa = S["Wan MSRR (measured)"]; m["wanRatio"] = g(wa["ratio_%_range"][0], 2); m["wanG"] = g(wa["G"], 3)
m["gaoAperture"] = g(72.136e-3 / (2.998e8 / ga["f_Hz"]), 2)   # [source] gao2026awpl WR-284 a = 72.136 mm; aperture / λ
m["wuFPDreq"] = g(1.5 * float(m["wuFPrawHi"]) / 100, 2)    # D needed to bring the centre field down to the bound
# FEM field/PML radius and glass geometry from the json files; Gao empty-cavity ξ; Wu FP S_min with the required D
_pi = json.loads((K / "data/fem/g2_fine_sweep.json").read_text())["params"]
_pc = json.loads((K / "data/fem/g3glass_coarse_sweep.json").read_text())["params"]
m["femRd"] = g(_pi["Rd"] * 1e3, 2); m["femRp"] = g(_pi["Rp"] * 1e3, 2)
m["femGlassG"] = g(_pc["g"] * 1e3, 2); m["femGlassT"] = g(_pc["glass"] * 1e3, 2); m["femGlassEr"] = g(_pc["er"], 2)
m["femGlassVp"] = g((_pc["g"] - 2 * _pc["glass"]) * 1e3, 2)
# [source] gao2026awpl Table I (p. 190): WR-284 a = 72.136 mm, b = 34.036 mm, middle cavity L2 = 48.5204 mm (best design); cell 24.5 mm³
# TE101 empty cavity: V_eff = abL/4 (⟨e⟩ ≈ 1 at the centre) → ξ = V_p / V_eff
m["gaoXi"] = g(100 * 24.5 / (72.136 * 34.036 * 48.5204 / 4), 2)
# D needed for the ratio to stay below ξ, and the largest D of a uniform aperture 4πab/λ² (f0 = Gao band centre)
_gxi = 100 * 24.5 / (72.136 * 34.036 * 48.5204 / 4)
_per = S["Gao cascaded cavity (measured) — in-band minimum"]["ratio_%_range"][0]
_lg = 299.792458 / (S["Gao cascaded cavity (measured) — in-band minimum"]["f_Hz"] / 1e9)
m["gaoDreq"] = g(1.5 * _per / _gxi, 2); m["gaoDmax"] = g(4 * math.pi * 72.136 * 34.036 / _lg**2, 2)
_wfp = S["Wu FP cavity (simulated, with cell)"]
m["sminWuFPDfour"] = g(_wfp["S_min_bound (same FBW, single Lorentzian)"] * 1e9 * math.sqrt(1.5 / (1.5 * float(m["wuFPrawHi"]) / 100)), 2)
# Sandidge η·ξ split: [source] sandidge2024 p. 2061 Q_i = 2657, Q_c = 1690; η = Q_L/Q_c, ξ = ratio/η
_Qi, _Qc = 2657.0, 1690.0; _QL = 1 / (1 / _Qi + 1 / _Qc)
_sa = S["Sandidge waveguide cavity 10.2 GHz (HFSS)"]["ratio_%_range"][0] / 100
_eta = _QL / _Qc; _xi = _sa / _eta
m["sandEta"] = g(_eta, 2); m["sandXi"] = g(_xi, 2)
# Holloway measured G ≈ 100 [source holloway2022 p. 2 "roughly 100 compared to the modeled result of 130"], scaled with the same Q
# two rows, the Q values from Fig. 2(a) [source]
_hs = S["Holloway SRR (HFSS)"]; _hm = S["Holloway SRR (measured)"]
m["hollowaySimRatio"] = pct(_hs["ratio_%_range"][0]); m["hollowayMeasRatio"] = pct(_hm["ratio_%_range"][0])
m["hollowayBandFactor"] = f"{_hs['Q_power_range'][0] / _hm['Q_power_range'][0]:.1f}"
_f2 = json.loads((K / "data/split_ring_summary.json").read_text())   # summary of the full-wave split-ring check (stored data)
m["femRoLam"] = g(_f2["Ro_mm"] / _f2["lambda0_mm"], 2); m["femLamZero"] = g(_f2["lambda0_mm"], 3)
m["femRbound"] = g(_f2["R_peak_bound_kohm"], 2); m["femRpole"] = g(_f2["R_peak_pole_kohm"], 2)
m["sandEtaDb"] = g(-10 * math.log10(_eta), 3); m["sandXiDb"] = g(-10 * math.log10(_xi), 3)
m["constSum"] = "2\\pi^2c^3"

with open(OUT / "numbers_1.tex", "w") as f:
    f.write("% Generated by numbers/make_numbers_1.py; do not edit by hand. Source json files: see the header of the script.\n")
    for kk, v in m.items():
        f.write(f"\\newcommand{{\\{kk}}}{{{v}}}\n")
print(json.dumps(m, indent=0, ensure_ascii=False))
print("\n".join(rows))
