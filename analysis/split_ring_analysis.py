#!/usr/bin/env python3
"""Share of the bound used by the resonance, from the FEM transmit sweep (output of src/fem_split_ring.py --mod sweep).

Model near the resonance: Z(ω) = A/(ω − p) + B + C·(ω − ω_m)  (one pole + slow background; p = ω0 − iγ, e^{-iωt}).
Resistance integral of the pole term  ∫ R dω = π·Im(A)  (Lorentzian area; also by the trapezoidal rule from the raw data).
Bode sum (DC short circuit, 1/C0 = 0):  π d² / (2 ε0 V_p).
  ρ = ∫_res R dω / [π d²/(2 ε0 V_p)]  =  S_peak·FBW / [λ³/(2π² V_p)]   (single Lorentzian; S direction-averaged enhancement, D = 1 level)
  ⇒ for a canonical direction G²·FBW / [D·λ³/(2π² V_p)] = ρ (D = partial directivity in that direction).
Single-mode formula check: ρ_mode = V_p / V_eff  (V_eff = 4 W_e / (ε0 |⟨E_y⟩|²), at the point nearest to resonance, if computed with --energy).
Usage: python analysis/split_ring_analysis.py data/fem/g2_coarse_dense_sweep.json [other.json ...]   → results/fem/analysis.json
"""
import json, math, sys, pathlib
import numpy as np
from scipy.optimize import least_squares

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2)


def pole_fit(w, Z):
    """One pole + linear background in the scaled variable u = (ω − ω_m)/s; the returned p and A are in units of ω."""
    wm = w.mean(); s = w[-1] - w[0]; u = (w - wm) / s; zs = np.abs(Z).max()
    def lin(q):
        M = np.column_stack([1 / (u - q), np.ones_like(u), u])
        coef, *_ = np.linalg.lstsq(M, Z / zs, rcond=None)
        return coef, M
    def art(v):
        coef, M = lin(v[0] + 1j * v[1])
        r = (M @ coef - Z / zs)
        return np.concatenate([r.real, r.imag])
    i = np.argmax(Z.real)
    half = u[Z.real >= Z.real[i] / 2]
    v0 = [u[i], -max(half[-1] - half[0], u[1] - u[0]) / 2]
    sol = least_squares(art, v0)
    q = sol.x[0] + 1j * sol.x[1]
    (A, B, C), M = lin(q)
    p = wm + s * q
    return p, (A * zs * s, B * zs, C * zs / s), float(np.max(np.abs(sol.fun)))


def analysis(route):
    d = json.load(open(route))
    nk = d["points"]
    f = np.array([n["f_Hz"] for n in nk]); w = 2 * math.pi * f
    Z = np.array([n["Z_re"] + 1j * n["Z_im"] for n in nk])
    Vp, dd = d["V_p_m3"], d["d_m"]
    bode = math.pi * dd**2 / (2 * eps0 * Vp)
    p, (A, B, C), residual = pole_fit(w, Z)
    w0, gam = p.real, -p.imag
    Rint_pole = math.pi * A.imag
    # raw data: peak and half width (linear interpolation), trapezoidal integral
    R = Z.real; i = np.argmax(R); Rpk = R[i]
    def cut(j_ar):
        for j in j_ar:
            if R[j] < Rpk / 2:
                return j
        return None
    jl = cut(range(i, -1, -1)); jr = cut(range(i, len(R)))
    fbw_raw = None
    if jl is not None and jr is not None:
        fl = np.interp(Rpk / 2, [R[jl], R[jl + 1]], [w[jl], w[jl + 1]])
        fr = np.interp(Rpk / 2, [R[jr], R[jr - 1]], [w[jr], w[jr - 1]])
        fbw_raw = (fr - fl) / w[i]
    lam0 = 2 * math.pi * c0 / w0
    S_pk_pole = (A / (1j * gam)).real * lam0**2 / (math.pi * 376.730313668 * dd**2)
    out = {"file": str(route), "V_p_mm3": Vp * 1e9, "d_mm": dd * 1e3, "ndof": d.get("ndof"),
           "f0_GHz (pole)": w0 / 2 / math.pi / 1e9, "Q = w0/(2γ)": w0 / (2 * gam), "FBW = 2γ/w0": 2 * gam / w0,
           "R_peak_pole_ohm": (A / (1j * gam)).real, "R_peak_raw_ohm": Rpk, "FBW_raw": fbw_raw,
           "fit_rel_residual_max": residual,
           "Bode_total pi d²/(2 eps0 Vp)": bode, "∫R dω (pole)": Rint_pole,
           "∫R dω (trapezoid, sweep range)": float(np.trapezoid(R, w)),
           "rho = pole share / Bode": Rint_pole / bode,
           "S_peak (direction averaged)": S_pk_pole,
           "S_peak*FBW/[lam³/(2π²Vp)]": S_pk_pole * (2 * gam / w0) / (lam0**3 / (2 * math.pi**2 * Vp)),
           "ka (Ro, f0)": None}
    par = d.get("params", {})
    if "Ro" in par:
        out["ka (Ro, f0)"] = w0 / c0 * par["Ro"]
    erows = [n for n in nk if "V_eff_m3 (2*2We/eps0|Ep|^2)" in n]
    if erows:
        j = int(np.argmin([abs(2 * math.pi * n["f_Hz"] - w0) for n in erows]))
        Veff = erows[j]["V_eff_m3 (2*2We/eps0|Ep|^2)"]
        out["V_eff_mm3 (nearest f)"] = Veff * 1e9; out["V_eff f_GHz"] = erows[j]["f_Hz"] / 1e9
        out["rho_mode = V_p/V_eff"] = Vp / Veff
    return out


if __name__ == "__main__":
    results = [analysis(y) for y in sys.argv[1:]]
    for s in results:
        print(json.dumps(s, indent=1, ensure_ascii=False, default=float))
    target = pathlib.Path(__file__).resolve().parent.parent / "results" / "fem" / "analysis.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(target.read_text()) if target.exists() else {}
    for s in results:
        old[pathlib.Path(s["file"]).name] = s
    target.write_text(json.dumps(old, indent=1, ensure_ascii=False, default=float))
