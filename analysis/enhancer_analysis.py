#!/usr/bin/env python3
"""Share of the bound (margin) from the outputs of src/fem_enhancer.py --mod sweep (and --mod dir if present), by three independent routes.

For each V_p choice k:
  (b) pole route  : fit Z(ω) = A/(ω − p) + B + C(ω − ω_m) (split_ring_analysis.pole_fit) → ρ = π·Im A / [π d²/(2 ε0 V_p)];  f0, Q.
  (c) energy route: ξ = V_p·ε0·|⟨E_y⟩|² / (2 W_dep),  W_dep = W_e + W_m − P·Rd/c  (the energy of the radiated wave inside the sphere is removed);
                    also the raw value ξ_raw = V_p ε0 |⟨E_y⟩|²/(4 W_e) (definition of fem_split_ring.py). Linear interpolation from the two points nearest to f0.
  (a) curve route : G²(f) from the receive sweep (canonical direction), peak and half-power width (cubic interpolation) → FBW; D from the receive
                    pattern (if <name>_dir.json exists) → share_a = G²·FBW / [D λ0³/(2π² V_p)].
Copper loss (perturbation): Λ = 4 W_dep/(μ0 ∮|H|²dS) → Q_loss = Λ/δ (δ skin depth); η = 1/(1 + Q·δ/Λ).
Usage: python analysis/enhancer_analysis.py data/enhancer/<name>_sweep.json [...]   → results/enhancer/analysis.json (cumulative) + summary on screen
"""
import json, math, pathlib, sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from split_ring_analysis import pole_fit  # noqa: E402

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0


def curve_route(f, g2):
    """Peak and half-power width of the G²(f) curve (cubic interpolation). None if the half-power points are not inside the sweep."""
    cs = CubicSpline(f, g2); ff = np.linspace(f[0], f[-1], 20001); y = cs(ff)
    i = int(np.argmax(y)); pk = y[i]
    left_idx = np.where(y[:i] < pk / 2)[0]; right_idx = np.where(y[i:] < pk / 2)[0]
    if len(left_idx) == 0 or len(right_idx) == 0 or i in (0, len(ff) - 1):
        return None
    return {"f_peak": ff[i], "G2_peak": pk, "FBW": (ff[i + right_idx[0]] - ff[left_idx[-1]]) / ff[i]}


def analysis(route):
    route = pathlib.Path(route); d = json.loads(route.read_text()); P = d["params"]
    nk = d["points"]; f = np.array([n["f_Hz"] for n in nk]); w = 2 * math.pi * f
    dd = d["d_m"]; Rd = P["Rd"]; nd = len(d["V_p_m3"])
    dir_route = route.with_name(route.name.replace("_sweep.json", "_dir.json"))
    # a fine sweep file uses the direction file of the same design: <name>_fine_sweep.json → <name>_dir.json
    if not dir_route.exists():
        dir_route = route.with_name(route.name.replace("_fine_sweep.json", "_dir.json"))
    dir_ = json.loads(dir_route.read_text()) if (dir_route.exists() and dir_route.name.endswith("_dir.json")) else None
    out = {"file": route.name, "family": P["family"], "ndof": d["ndof"], "choices": []}
    for k in range(nd):
        Vp = d["V_p_m3"][k]; bode = math.pi * dd**2 / (2 * eps0 * Vp)
        Z = np.array([n["transmit"][k]["Z_re"] + 1j * n["transmit"][k]["Z_im"] for n in nk])
        p, (A, B, C), residual = pole_fit(w, Z)
        w0, gam = p.real, -p.imag; f0 = w0 / 2 / math.pi; lam0 = c0 / f0; Q = w0 / (2 * gam)
        rho = math.pi * A.imag / bode
        s = {"k": k, "V_p_mm3": Vp * 1e9, "V_p/lam0^3": Vp / lam0**3, "f0_GHz": f0 / 1e9, "lam0_mm": lam0 * 1e3, "g/lam0": P["g"] / lam0,
             "d/lam0": dd / lam0, "Q": Q, "rho_pole": rho, "fit_residual": residual, "f0_sweep_inside": bool(f[0] < f0 < f[-1])}
        g0 = nk[0]["transmit"][k]
        if "W_e" in g0:
            def xi_at(n):
                g = n["transmit"][k]; Wdep = g["W_e"] + g["W_m"] - g["P_port (I=Aport)"] * Rd / c0
                return (Vp * eps0 * g["Ep_coherent"]**2 / (2 * Wdep), Vp * eps0 * g["Ep_coherent"]**2 / (4 * g["W_e"]),
                        Vp * eps0 * g["Ep_coherent"]**2 / (2 * (g["W_e"] + g["W_m"])), 4 * Wdep / (mu0 * g["Hs2_metal"]),
                        g["Ep_coherent"]**2 / g["Ep2_meansq"], g["W_e"] / g["W_m"])
            tab = np.array([xi_at(n) for n in nk])
            deg = [float(np.interp(f0, f, tab[:, j])) for j in range(tab.shape[1])]
            s.update({"xi_energy (P·Rd/c removed)": deg[0], "xi_raw (4W_e)": deg[1], "xi_raw (W_e+W_m)": deg[2],
                      "Lambda_m (Q_loss = Lambda/delta)": deg[3], "Lambda/lam0": deg[3] / lam0,
                      "uniformity |<E>|^2/<|E|^2>": deg[4], "W_e/W_m (f0)": deg[5]})
        if "recv_G2" in nk[0]:
            s["curve"] = {}
            for name in nk[0]["recv_G2"]:
                g2 = np.array([n["recv_G2"][name][k] for n in nk]); e = curve_route(f, g2)
                if e is None:
                    continue
                lam = c0 / e["f_peak"]
                e["G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)"] = e["G2_peak"] * e["FBW"] / (lam**3 / (2 * math.pi**2 * Vp))
                if dir_ is not None:
                    D = dir_["D_canonical (from the receive pattern)"][name][k]
                    e["D (receive pattern)"] = D; e["share_curve"] = e["G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)"] / D
                    e["share_D1.5"] = e["G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)"] / 1.5
                s["curve"][name] = e
        if dir_ is not None:
            s["reciprocity S_receive/S_transmit"] = dir_["ratio_recv_transmit"][k]; s["dir f_GHz"] = dir_["f_Hz"] / 1e9
            max_ = max(dir_["dirs"], key=lambda y: max(y["G2_theta"][k], y["G2_phi"][k]))
            s["D_max (sampled directions)"] = max(max_["G2_theta"][k], max_["G2_phi"][k]) / dir_["S_recv"][k]; s["D_max direction"] = max_["k"]
        out["choices"].append(s)
    return out


if __name__ == "__main__":
    target = pathlib.Path(__file__).resolve().parent.parent / "results" / "enhancer" / "analysis.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(target.read_text()) if target.exists() else {}
    for y in sys.argv[1:]:
        o = analysis(y); old[o["file"]] = o
        print(f"\n{o['file']}  ({o['family']}, ndof {o['ndof']})")
        for s in o["choices"]:
            extra = ""
            if "xi_energy (P·Rd/c removed)" in s:
                extra = f"  xi_en {s['xi_energy (P·Rd/c removed)']:.4f} (raw {s['xi_raw (4W_e)']:.4f})  Λ/λ {s['Lambda/lam0']:.4f}  unif {s['uniformity |<E>|^2/<|E|^2>']:.3f}"
            eg = ""
            for name, e in s.get("curve", {}).items():
                eg += f"  [{name}: G {math.sqrt(e['G2_peak']):.2f} FBW {e['FBW']:.4f}" + (f" D {e['D (receive pattern)']:.3f} share {e['share_curve']:.4f}]" if "share_curve" in e else f" D=1 level {e['G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)']:.4f}]")
            print(f" k={s['k']} Vp/λ³ {s['V_p/lam0^3']:.2e} f0 {s['f0_GHz']:.4f} g/λ {s['g/lam0']:.4f} Q {s['Q']:.2f} ρ {s['rho_pole']:.4f}{extra}{eg}"
                  + (f"  recip {s['reciprocity S_receive/S_transmit']:.4f}" if "reciprocity S_receive/S_transmit" in s else ""))
    target.write_text(json.dumps(old, indent=1, ensure_ascii=False, default=float))
