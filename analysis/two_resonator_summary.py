#!/usr/bin/env python3
"""Summary table of the selected design with two resonators (block k4 + strip dipoles on both ends).
Mesh levels (g4 = mesh 1, s_mesh2, s_mesh3), direction sweep (reciprocity, D(f)), comparison with the full model, integral of the sum rule,
ratios to Eqs. (13) and (14) for the direction-averaged S = G²/D and for G² in the +z direction with D at that frequency. Output: results/symmetric/two_resonator_summary.json"""
import json, math, pathlib, sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from symmetric_analysis import analysis, half_power, in_band_14
from coupled_modes_fem import cmt_extract
K = pathlib.Path(__file__).resolve().parent.parent / "data" / "symmetric"
R_OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric"; R_OUT.mkdir(parents=True, exist_ok=True)
c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0
out = {"mesh": {}}; KEY13 = "G²·FBW / [D_m λ_m³/(2π²V_p)] (ratio to (13))"
for name, label in (("g4_wa2_La22_hd2.5", "mesh 1 (sweep)"), ("s_mesh2", "mesh 2"), ("s_mesh3", "mesh 3")):
    route = K / f"{name}_sweep.json"
    if not route.exists(): continue
    d = json.loads(route.read_text()); o = analysis(route, 2, 0)["ports"][0]; c = cmt_extract(route)["with_background"]; b = o["band_S"]; received = o["recv"]["+z"]
    f = np.array([n["f_Hz"] for n in d["points"]]); Vp = d["ports"][0]["V_p_m3"]; dd = d["ports"][0]["d_m"]
    Z = np.array([n["transmit"][0]["Z_re"] + 1j * n["transmit"][0]["Z_im"] for n in d["points"]])
    S = Z.real * (c0 / f)**2 / (math.pi * eta0 * dd**2); G2 = np.array([n["recv"]["+z"]["G2"][0] for n in d["points"]])
    yg = half_power(f, S); fm = 0.5 * (yg["f_lower"] + yg["f_upper"]); lam_m = c0 / fm
    # measure weighted by ω² (the weight of the sum rule itself): ∫ω²S dω in the band / (2π²c³/V_p)
    w = 2 * math.pi * f; cs = CubicSpline(w, w**2 * S)
    share_band = cs.integrate(2 * math.pi * yg["f_lower"], 2 * math.pi * yg["f_upper"]) / (2 * math.pi**2 * c0**3 / Vp)
    share_all = cs.integrate(w[0], w[-1]) / (2 * math.pi**2 * c0**3 / Vp)
    out["mesh"][label] = {"file": route.name, "ndof": d["ndof"], "Sigma_rho": o["pole2"]["rho_total"], "poles": o["pole2"]["poles"], "residual": o["pole2"]["residual_max"],
        "cmt": {k: v for k, v in c.items() if not k.startswith("_")},
        "S_peak": b["peak"], "f_peak_GHz": b["f_peak"] / 1e9, "f_lower_GHz": yg["f_lower"] / 1e9, "f_upper_GHz": yg["f_upper"] / 1e9, "FBW (relative to the band center)": b["FBW_center"],
        "factor_13 (lam peak)": b["factor_13 (lam peak)"], "factor_13 (lam at the band center)": b["factor_13 (lam at the band center)"],
        "ratio_14_best": b["ratio_14_best"], "B_best": b["B_best"], "ratio_14 (in the half-power band, B = FBW)": float(0.5 * b["peak"] * b["FBW_center"] * (1 + b["FBW_center"]**2 / 12) / (lam_m**3 / (4 * math.pi * Vp))),
        "in_band_min/peak": b["in_band_min/peak"], "sum rule: share in the half-power band (∫ω²S)": float(share_band), "sum rule: share in the sweep (∫ω²S)": float(share_all),
        "∫ReZ dω (sweep)/Bode": o["integral_ReZ_sweep/bode"], "sweep_GHz": o["sweep_GHz"],
        "+z: G_peak": received.get("G_peak"), "+z: FBW": received.get("FBW"), "+z: G²FBW/[λ³/(2π²V_p)] (D = 1 level)": received.get("G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)"),
        "+z: D(f) = G²/S in the band [min, max]": [float((G2 / S)[(f >= yg["f_lower"]) & (f <= yg["f_upper"])].min()), float((G2 / S)[(f >= yg["f_lower"]) & (f <= yg["f_upper"])].max())],
        "+z: D at the band center": float(np.interp(fm, f, G2 / S)), "+z: (14) with G², D = 1 (best B)": received.get("ratio (14) for G2, D = 1 (best B)"), "V_p/lam_m^3": Vp / lam_m**3, "lam_m_mm": lam_m * 1e3}
    if "+x" in d["points"][0]["recv"]:
        Gx = np.array([n["recv"]["+x"]["G2"][0] for n in d["points"]]); ex = half_power(f, Gx); Dx = Gx / S; inner = (f >= yg["f_lower"]) & (f <= yg["f_upper"])
        fmx = 0.5 * (ex["f_lower"] + ex["f_upper"]); lamx = c0 / fmx; Dm = float(np.interp(fmx, f, Dx)); FBWx = (ex["f_upper"] - ex["f_lower"]) / fmx
        o14 = in_band_14(f, Gx, Vp)
        out["mesh"][label]["+x"] = {"G_peak": math.sqrt(ex["peak"]), "f_peak_GHz": ex["f_peak"] / 1e9, "band_GHz": [ex["f_lower"] / 1e9, ex["f_upper"] / 1e9], "FBW": FBWx, "in_band_min/peak": ex["in_band_min/peak"],
            "D(f) in the half-power band [min, max]": [float(Dx[inner].min()), float(Dx[inner].max())], "D at the band center": Dm, "D at the peak frequency": float(np.interp(ex["f_peak"], f, Dx)),
            "G²·FBW / [D_m λ_m³/(2π²V_p)] (ratio to (13))": ex["peak"] * FBWx / (Dm * lamx**3 / (2 * math.pi**2 * Vp)),
            "(14): G²_min·B(1+B²/12) / [D_m λ0³/(4πV_p)] (best B)": o14[0] / Dm, "B_best": o14[1],
            "(14) worst case: with D_max": o14[0] / float(Dx[inner].max())}
# direction sweep
y = K / "s_mesh2_dir.json"
if y.exists():
    out["dir"] = [{"f_GHz": q["f_Hz"] / 1e9, "reciprocity": q["ratio_recv_transmit"][0], "D": {k: v[0] for k, v in q["D_canonical"].items()}, "D_max": q["D_max"][0], "S_recv": q["S_recv"][0]} for q in json.loads(y.read_text())["freqs"]]
# full model against 1/8 model (same mesh settings: mesh 1 = sweep g4; cubic interpolation when a frequency is not on the grid of g4)
t = K / "s_full_sweep.json"; g = K / "g4_wa2_La22_hd2.5_sweep.json"
if t.exists():
    dt = json.loads(t.read_text()); dg = json.loads(g.read_text())
    fg = np.array([n["f_Hz"] for n in dg["points"]]); Zg = np.array([n["transmit"][0]["Z_re"] + 1j * n["transmit"][0]["Z_im"] for n in dg["points"]]); Gg = np.array([n["recv"]["+z"]["G2"][0] for n in dg["points"]])
    out["full_model"] = {"ndof": dt["ndof"], "points": []}
    for n in dt["points"]:
        f0 = n["f_Hz"]; Zr = float(CubicSpline(fg, Zg.real)(f0)); Zi = float(CubicSpline(fg, Zg.imag)(f0)); G2 = float(CubicSpline(fg, Gg)(f0))
        out["full_model"]["points"].append({"f_GHz": f0 / 1e9, "Z_full": [n["transmit"][0]["Z_re"], n["transmit"][0]["Z_im"]], "Z_one_eighth (interpolated)": [Zr, Zi],
                                             "G2_full": {k: v["G2"][0] for k, v in n["recv"].items()}, "G2(+z)_one_eighth (interpolated)": G2})
(R_OUT / "two_resonator_summary.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
for et, o in out["mesh"].items():
    print(f"{et}: ndof {o['ndof']} Σρ {o['Sigma_rho']:.4f} | CMT κ/ω0 {o['cmt']['kappa/w0']:.4f} γ2/κ {o['cmt']['g2/kappa (target 1.414)']:.3f} Δf/κ {o['cmt']['(f2-f1)/(kappa/2pi) (target 0)']:+.3f} γ1/κ {o['cmt']['g1/kappa']:.3f} c {o['cmt']['c = g12/sqrt(g1 g2)']:+.3f}")
    print(f"     S_peak {o['S_peak']:.2f} @ {o['f_peak_GHz']:.4f}; band {o['f_lower_GHz']:.4f}–{o['f_upper_GHz']:.4f} GHz, FBW {100*o['FBW (relative to the band center)']:.2f} %; factor(13) {o['factor_13 (lam peak)']:.4f} / {o['factor_13 (lam at the band center)']:.4f}; (14) best {o['ratio_14_best']:.4f} @ B {100*o['B_best']:.2f} %, in the half-power band {o['ratio_14 (in the half-power band, B = FBW)']:.4f}; in-band min/peak {o['in_band_min/peak']:.3f}")
    print(f"     share of the sum rule: band {o['sum rule: share in the half-power band (∫ω²S)']:.4f}, sweep {o['sum rule: share in the sweep (∫ω²S)']:.4f}; ∫ReZ/Bode {o['∫ReZ dω (sweep)/Bode']:.4f} | +z: G {o['+z: G_peak']:.3f} FBW {100*o['+z: FBW']:.2f} % D=1 level {o['+z: G²FBW/[λ³/(2π²V_p)] (D = 1 level)']:.4f} D in the band {o['+z: D(f) = G²/S in the band [min, max]'][0]:.3f}–{o['+z: D(f) = G²/S in the band [min, max]'][1]:.3f} (center {o['+z: D at the band center']:.3f}) (14)G² {o['+z: (14) with G², D = 1 (best B)']:.4f}")
for et, o in out["mesh"].items():
    if "+x" in o:
        x = o["+x"]; print(f"{et} +x: G {x['G_peak']:.3f} @ {x['f_peak_GHz']:.4f}, band {x['band_GHz'][0]:.4f}–{x['band_GHz'][1]:.4f}, FBW {100*x['FBW']:.2f} %, D in the band {x['D(f) in the half-power band [min, max]'][0]:.3f}–{x['D(f) in the half-power band [min, max]'][1]:.3f} (center {x['D at the band center']:.3f}), ratio to (13) {x[KEY13]:.4f}, (14) {x['(14): G²_min·B(1+B²/12) / [D_m λ0³/(4πV_p)] (best B)']:.4f} @ B {100*x['B_best']:.2f} %")
for q in out.get("dir", []): print(f"dir {q['f_GHz']:.3f} GHz: recip {q['reciprocity']:.5f} D(+z) {q['D']['+z']:.4f} D(+x) {q['D']['+x']:.4f} D_max {q['D_max']:.3f}")
for n in out.get("full_model", {}).get("points", []): print("full", n)
