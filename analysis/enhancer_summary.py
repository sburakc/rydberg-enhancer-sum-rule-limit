#!/usr/bin/env python3
"""G2 summary: family tables, fringing-field fit and copper efficiency from analysis.json (analysis/enhancer_analysis.py).
Output: results/enhancer/g2_summary.json and g2_summary.md.
 - Two holes and one slot: 1 − ρ ≈ a·g/Lg + b·g/t (least squares, only the rows with g/λ0 ≈ 1/49).
 - Copper efficiency: δ = sqrt(2/(ω μ0 σ)), σ = 5.8e7 S/m (IACS annealed copper, 5.8001e7 S/m; rounded) → Q_loss = Λ/δ, η = 1/(1 + Q/Q_loss).
Usage: python analysis/enhancer_summary.py
"""
import json, math, pathlib
import numpy as np

K = pathlib.Path(__file__).resolve().parent.parent
S = K / "data/enhancer"
R = K / "results/enhancer"
mu0 = 4e-7 * math.pi; SIGMA_CU = 5.8e7


def eta_copper(s):
    f0 = s["f0_GHz"] * 1e9; delta = math.sqrt(2 / (2 * math.pi * f0 * mu0 * SIGMA_CU))
    Qk = s["Lambda_m (Q_loss = Lambda/delta)"] / delta
    return delta, Qk, 1 / (1 + s["Q"] / Qk)


def main():
    an = json.loads((S / "analysis.json").read_text()); out = {"keyhole": [], "plate": [], "sigma_Cu_S_m": SIGMA_CU}
    for name, o in sorted(an.items()):
        sweep = json.loads((S / name).read_text()); P = sweep["params"]
        for s in o["choices"]:
            if "Lambda_m (Q_loss = Lambda/delta)" not in s:
                continue
            delta, Qk, eta = eta_copper(s); lam = s["lam0_mm"]
            r = {"file": name, "ndof": o["ndof"], "k": s["k"], "f0_GHz": s["f0_GHz"], "g/lam0": s["g/lam0"], "Vp/lam3": s["V_p/lam0^3"], "Q": s["Q"],
                 "rho": s["rho_pole"], "xi_energy": s["xi_energy (P·Rd/c removed)"], "uniformity": s["uniformity |<E>|^2/<|E|^2>"],
                 "Lambda/lam0": s["Lambda/lam0"], "delta_um": delta * 1e6, "Q_loss_Cu": Qk, "eta_Cu": eta, "share_Cu (eta·rho)": eta * s["rho_pole"]}
            for dir_, e in s.get("curve", {}).items():
                if "share_curve" in e:
                    r[f"share_curve {dir_}"] = e["share_curve"]; r[f"D {dir_}"] = e["D (receive pattern)"]; r[f"G {dir_}"] = math.sqrt(e["G2_peak"]); r["FBW_curve"] = e["FBW"]
            if "reciprocity S_receive/S_transmit" in s:
                r["reciprocity"] = s["reciprocity S_receive/S_transmit"]; r["D_max"] = s.get("D_max (sampled directions)")
            if o["family"] == "keyhole":
                r.update({"nholes": P["nholes"], "Rb/lam0": P["Rb"] * 1e3 / lam, "Lg/lam0": P["Lg"] * 1e3 / lam, "t/lam0": P["t"] * 1e3 / lam,
                          "g/Lg": P["g"] / P["Lg"], "g/t": P["g"] / P["t"], "dim_mm": {x: P[x] * 1e3 for x in ("Rb", "Lg", "t", "g", "tw")}})
                out["keyhole"].append(r)
            elif o["family"] == "folded":
                r.update({"L/lam0": P["L"] * 1e3 / lam, "w/lam0": P["w"] * 1e3 / lam, "slices": P["slices"]}); out["plate"].append(r)
    # fringing-field fit: two holes, g/λ0 0.019–0.022, coarse mesh (names starting with k1…k9, without mesh refinement)
    sel = [r for r in out["keyhole"] if r["nholes"] == 2 and 0.019 < r["g/lam0"] < 0.022 and "_mesh" not in r["file"] and "fine" not in r["file"]]
    if len(sel) >= 3:
        A = np.array([[r["g/Lg"], r["g/t"]] for r in sel]); y = np.array([1 - r["rho"] for r in sel])
        (a, b), *_ = np.linalg.lstsq(A, y, rcond=None)
        out["fringe_fit"] = {"a (g/Lg)": a, "b (g/t)": b, "n": len(sel), "largest_residual": float(np.max(np.abs(A @ [a, b] - y))),
                               "rows": [{"file": r["file"], "rho": r["rho"], "model": float(1 - (a * r["g/Lg"] + b * r["g/t"]))} for r in sel]}
    R.mkdir(parents=True, exist_ok=True)
    (R / "g2_summary.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
    L = ["## Two rings, one slot block (V_p = the whole slot)", "",
         "| file | ndof | Rb/λ | Lg/λ | t/λ | g/λ | V_p/λ³ | Q | ρ (pole) | ξ (energy) | uniformity | Λ/λ | η_Cu | reciprocity |", "|" + "---|" * 14]
    for r in out["keyhole"]:
        L.append(f"| {r['file'].replace('_sweep.json','')} | {r['ndof']} | {r['Rb/lam0']:.4f} | {r['Lg/lam0']:.3f} | {r['t/lam0']:.3f} | {r['g/lam0']:.4f} | {r['Vp/lam3']:.2e} | "
                 f"{r['Q']:.1f} | {r['rho']:.4f} | {r['xi_energy']:.4f} | {r['uniformity']:.3f} | {r['Lambda/lam0']:.4f} | {r['eta_Cu']:.4f} | {r.get('reciprocity', float('nan')):.4f} |")
    L += ["", "## Short-circuited quarter-wave plates (k: V_p slice)", "", "| file | k | g/λ | V_p/λ³ | Q | ρ (pole) | ξ (energy) | uniformity | η_Cu |", "|" + "---|" * 9]
    for r in out["plate"]:
        L.append(f"| {r['file'].replace('_sweep.json','')} | {r['k']} | {r['g/lam0']:.4f} | {r['Vp/lam3']:.2e} | {r['Q']:.1f} | {r['rho']:.4f} | {r['xi_energy']:.4f} | {r['uniformity']:.3f} | {r['eta_Cu']:.4f} |")
    if "fringe_fit" in out:
        y = out["fringe_fit"]
        L += ["", f"Fringing-field fit (n = {y['n']}): 1 − ρ ≈ {y['a (g/Lg)']:.3f}·g/Lg + {y['b (g/t)']:.3f}·g/t, largest residual {y['largest_residual']:.4f}"]
    (R / "g2_summary.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
