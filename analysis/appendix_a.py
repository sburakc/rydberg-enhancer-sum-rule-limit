#!/usr/bin/env python3
"""Appendix A data: closure of the sum rule (Eq. 12) with frequency in closed-form examples + counterexample table.

Closure curve N(W) = ∫_0^W Re Z dω / [π d²/(2 ε0 V_p)]  →  1 − L0  (W → ∞).
  A  uniform current inside a sphere (radius b) in free space: R(k) = (η0 k² d²/6π)·[3 j1(kb)/(kb)]²  → N(x) = (4/π)∫_0^x j1(u)² du, x = kb; prediction 2/3.
  B  parallel-plate TEM line; V_p (length ℓ) touches both plates, on both sides glass TOUCHING V_p (ε_r = 4.6, length 0.25 ℓ), then an infinite empty line:
     the closed form is the same as Z_sim of analysis/sum_rule_exact.py (copied here); prediction 1 (L0 = 0).
  C  the same line, glass Lorentz dispersive and lossy (static 4.6, ω0 ℓ/c = 40, γ ℓ/c = 2); prediction 1.
Table: data/derivation/counterexample_tests.json (nine tests) + data/sum_rule_exact.json → summary rows (nothing is recomputed, the json files are read).
Output: results/enhancer/appendix_a.json, appendix_a_table.md
Run: python analysis/appendix_a.py
"""
import json, math, pathlib
import numpy as np
from scipy import integrate, special

K = pathlib.Path(__file__).resolve().parent.parent
OUT = K / "results/enhancer"
OUT.mkdir(parents=True, exist_ok=True)


def cumulative(f, x):
    y = f(x)
    return integrate.cumulative_simpson(y, x=x, initial=0.0)


def Z_sim(wn, er_fun, tl):
    th = wn / 2; er = er_fun(wn); n = np.sqrt(er + 0j); Yg = n
    tg = np.tan(n * wn * tl)
    Yout = Yg * (1 + 1j * Yg * tg) / (Yg + 1j * tg)
    return (1 / (1j * wn)) * (1 - Yout * np.sinc(th / np.pi) / (Yout * np.cos(th) + 1j * np.sin(th)))


if __name__ == "__main__":
    out = {"description": "N(W) closure curves; x axis probe size / wavelength (sphere: 2b/λ = kb/π; line: ℓ/λ = ωℓ/(2πc))."}
    # --- A: sphere ---
    x = np.linspace(1e-9, 4000.0, 4000001)
    NA = (4 / math.pi) * cumulative(lambda u: special.spherical_jn(1, u)**2, x)
    NA_last = NA[-1] + (4 / math.pi) * 0.5 / x[-1]          # tail: mean j1² ≈ 1/(2u²)
    # --- B, C: TEM line with glass ---
    w = np.linspace(1e-6, 3000.0, 3000001)
    const = lambda er: (lambda wn: er + 0 * wn)
    lorentz = lambda es, w0, gam: (lambda wn: 1 + (es - 1) * w0**2 / (w0**2 - wn**2 + 1j * gam * wn))
    NB = cumulative(lambda u: Z_sim(u, const(4.6), 0.25).real, w) / (math.pi / 2)
    NC = cumulative(lambda u: Z_sim(u, lorentz(4.6, 40.0, 2.0), 0.25).real, w) / (math.pi / 2)
    h = len(w) // 2
    richardson = lambda N: 2 * N[-1] - N[h]                # N(W) = N∞ − c/W
    sel = np.unique(np.round(np.geomspace(1, len(x) - 1, 400)).astype(int))
    selw = np.unique(np.round(np.geomspace(1, len(w) - 1, 400)).astype(int))
    out["A_sphere"] = {"pred": 2 / 3, "N_final (with tail)": NA_last, "N(X=4000)": NA[-1], "length/lambda": (x[sel] / math.pi).tolist(), "N": NA[sel].tolist()}
    out["B_TEM_glass"] = {"pred": 1.0, "N_final (Richardson)": richardson(NB), "N(W=3000)": NB[-1], "length/lambda": (w[selw] / (2 * math.pi)).tolist(), "N": NB[selw].tolist()}
    out["C_TEM_Lorentz_glass"] = {"pred": 1.0, "N_final (Richardson)": richardson(NC), "N(W=3000)": NC[-1], "length/lambda": (w[selw] / (2 * math.pi)).tolist(), "N": NC[selw].tolist()}
    for name in ("A_sphere", "B_TEM_glass", "C_TEM_Lorentz_glass"):
        o = out[name]; last = o.get("N_final (with tail)", o.get("N_final (Richardson)"))
        o["dev"] = last - o["pred"]
        # size/λ at which 50 %, 90 %, 99 % of the closure is reached
        N = np.array(o["N"]); bl = np.array(o["length/lambda"])
        o["length/lambda @ %50,%90,%99"] = [float(np.interp(q * o["pred"], N, bl)) for q in (0.5, 0.9, 0.99)]
        print(name, "last", last, "pred", o["pred"], "dev", o["dev"], "thresholds", o["length/lambda @ %50,%90,%99"])

    # --- table: nine counterexamples + two closed forms ---
    s = json.loads((K / "data/derivation/counterexample_tests.json").read_text())
    kk = json.loads((K / "data/sum_rule_exact.json").read_text())
    body = []
    def add(no, name, pred, calc, verdict):
        body.append({"no": no, "test": name, "pred": pred, "calc": calc, "calc/pred": (calc / pred if pred else None), "verdict": verdict})
    add("A", "Sphere in free space, uniform current (closed form)", 2 / 3, kk["A_sphere_empty_space"]["N (with tail)"], "sum rule, L0 = 1/3")
    bb = kk["B_TEM_line (N raw, N with tail); prediction 1"]
    add("B", "TEM line, glass (eps_r 4.6) touching V_p (closed form)", 1.0, bb["touching glass er=4.6, t=0.25 l (nondispersive)"][1], "sum rule, L0 = 0")
    t1 = s["T1_lossy_circuit"]
    for r in t1[1:3]:
        add("1", f"Lossy LC circuit, eta = {r['eta']:.1f}: radiated share", r["eta"], r["int R_rad / [pi/(2Cp)]"], "share = eta")
    for r in s["T2_concentric_sphere"]:
        d = r["case"]
        if d.startswith("(a) glass shell V_p"):
            add("2", "Sphere with touching glass shell (Mie), eps 4.6, r2 = 1.25 b", r["prediction 1-L_0"], r["N_outer"], "holds with touching glass")
        if d.startswith("(a) high"):
            add("2", "Sphere with touching shell (Mie), eps 20, r2 = 1.5 b", r["prediction 1-L_0"], r["N_outer"], "holds")
        if d.startswith("(b)"):
            add("3", "Sphere with detached glass shell (Mie)", r["prediction 1-L_0"], r["N_outer"], "holds")
        if d.startswith("(c) V_p dielectric-filled eps=2.0"):
            add("4", "V_p filled with non-dispersive dielectric, eps 2 (Mie)", r["prediction 1/eps - L_0"], r["N_outer"], "bound tightens by 1/eps")
        if d.startswith("(d)") and "gamma=0.5" in d:
            add("5", "Lossy Lorentz shell, gamma = 0.5 (Mie): radiated share", r["upper bound 1-L_0"], r["N_outer"], "inequality (loss)")
    for r in s["T3_pec_plane_touching_sphere"][:2]:
        add("6", f"Sphere touching a PEC plane, {'vertical' if r['polarization'] == 'vertical' else 'horizontal'} polarization (images)", r["prediction 1-L_0"], r["N_outer"], "holds with touching PEC")
    r = s["T4_parallel_plate_TEM"][0]
    add("7", "TEM line, V_p touching both plates and the shorting wall", r["pred"], r["N_outer"], "L0 = 0")
    for r in s["T5_butterworth"][1:3]:
        add("8", f"Butterworth response, n = {r['n']}: peak x band over Eq. (13)", r["closed form n sin(π/2n)"], r["peak*band / single-Lorentzian bound = (π/2)/area"], "exceeds single-Lorentzian form; Eqs. (12), (14) hold")
    t6 = s["T6_meansq_mean"]
    add("9", "Incoherent (rms) average, empty space: no all-frequency rule", None, t6["x2 = k2 b where N_sq = 1"], "integral exceeds 1 beyond k b = 2.77")
    out["table"] = body
    md = ["| # | Test | Prediction | Computed | Ratio | Finding |", "|---|---|---|---|---|---|"]
    for r in body:
        pred_txt = "—" if r["pred"] is None else f"{r['pred']:.6f}"
        examples = "—" if r["pred"] is None else f"{r['calc']/r['pred']:.7f}"
        md.append(f"| {r['no']} | {r['test']} | {pred_txt} | {r['calc']:.6f} | {examples} | {r['verdict']} |")
    (OUT / "appendix_a_table.md").write_text("\n".join(md) + "\n")
    (OUT / "appendix_a.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    print("\n".join(md))
