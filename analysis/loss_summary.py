#!/usr/bin/env python3
"""Loss of the final block: copper (σ = 5.8e7 S/m) and BOROFLOAT 33 glass (tan δ = 58e-4, supplier table at 2.45 GHz). FEM with loss against perturbation theory.
Share (radiated) = ρ_lossless × Q_L/Q_0  (loss does not change the pole share; radiation efficiency η = Q_L/Q_0); independent route: G²·FBW/(Dλ³/2π²V_p) of the receive curve, D from the lossless pattern.
Output: results/symmetric/loss_summary.json"""
import json, math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from symmetric_analysis import analysis
K = pathlib.Path(__file__).resolve().parent.parent / "data" / "symmetric"
R_OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric"; R_OUT.mkdir(parents=True, exist_ok=True)
c0 = 299792458.0; mu0 = 4e-7 * math.pi; SIG = 5.8e7; TAND = 0.0058
def load_case(name):
    o = analysis(K / f"{name}_sweep.json", 1, 0)["ports"][0]; k = o["pole1"]["poles"][0]; a = o["recv"]["+z"]
    return {"f0_GHz": k["f0_GHz"], "Q": k["Q"], "rho": k["rho"], "f_g": o["energy"]["f_g (energy share of the glass)"], "Lambda_m": o["energy"]["Lambda_m"], "G": a.get("G_peak"), "FBW": a.get("FBW"),
            "curve_D1": a.get("G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)"), "D_f0": a["D_f0 (G²/S, lossless)"], "xi": o["energy"]["xi (P·Rd/c removed)"]}
out = {"inputs": {"sigma_S/m": SIG, "tan_delta": TAND, "source": "PGO BOROFLOAT 33 table: 58e-4 at 2.45 GHz, 66e-4 at 5 GHz, ε_r 4.4 (1–110 GHz)"}, "cases": {}}
def row(name0, names, label):
    b = load_case(name0); delta = math.sqrt(2 / (2 * math.pi * b["f0_GHz"] * 1e9 * mu0 * SIG)); QCu = b["Lambda_m"] / delta
    r = {"lossless": b, "Q_Cu (Λ/δ)": QCu, "perturbation": {}}
    for short, cu, td in (("cu", 1, 0), ("d", 0, 1), ("dcu", 1, 1)):
        eta = 1 / (1 + cu * b["Q"] / QCu + td * b["f_g"] * TAND * b["Q"]); r["perturbation"][short] = {"eta": eta, "Q_L": b["Q"] * eta, "share": b["rho"] * eta}
    r["direct"] = {}
    for short, name in names.items():
        if not (K / f"{name}_sweep.json").exists(): continue
        x = load_case(name); eta = x["Q"] / b["Q"]
        if x["G"] is None: continue
        r["direct"][short] = {"f0_GHz": x["f0_GHz"], "Q_L": x["Q"], "eta = Q_L/Q_0": eta, "share = rho_0·eta": b["rho"] * eta, "G": x["G"], "G/G_0": x["G"] / b["G"],
                               "share (curve route, D lossless)": x["curve_D1"] / b["D_f0"], "lossless curve route": b["curve_D1"] / b["D_f0"]}
    out["cases"][label] = r
row("k4_eighth", {"cu": "loss_k4_cu"}, "vacuum")
for kap, et in ((0, "with glass plates"), (1, "with closed cell")):
    row(f"loss_c{kap}_0", {"cu": f"loss_c{kap}_cu", "d": f"loss_c{kap}_d", "dcu": f"loss_c{kap}_dcu"}, et + " (ε_r 4.6)")
    if (K / f"loss_c{kap}_e44_0_sweep.json").exists(): row(f"loss_c{kap}_e44_0", {"dcu": f"loss_c{kap}_e44_dcu"}, et + " (ε_r 4.4)")
(R_OUT / "loss_summary.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
for et, r in out["cases"].items():
    b = r["lossless"]; print(f"{et}: f0 {b['f0_GHz']:.4f} Q0 {b['Q']:.2f} ρ0 {b['rho']:.4f} ξ {b['xi']:.4f} f_g {b['f_g']:.4f} Q_Cu {r['Q_Cu (Λ/δ)']:.0f} G0 {b['G']:.2f}")
    for k in ("cu", "d", "dcu"):
        p = r["perturbation"][k]; d = r["direct"].get(k)
        print(f"    {k:4s} perturbation: η {p['eta']:.4f} share {p['share']:.4f}" + (f" | with loss: Q_L {d['Q_L']:.2f} η {d['eta = Q_L/Q_0']:.4f} share {d['share = rho_0·eta']:.4f} (curve route {d['share (curve route, D lossless)']:.4f}) G {d['G']:.2f} | diff {100*(d['eta = Q_L/Q_0']/p['eta']-1):+.2f} %" if d else ""))
