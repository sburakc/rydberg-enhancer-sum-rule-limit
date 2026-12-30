#!/usr/bin/env python3
"""Analysis of the outputs of src/fem_symmetric.py (a generalization of enhancer_analysis.py).

For each port:
  pole route   : Z(ω) = Σ_j A_j/(ω − p_j) + B + C(ω − ω_m), j = 1..n (n = 1 or 2; variable projection). ρ_j = π·Im A_j / [π d²/(2 ε0 V_p)].
                 The total area of the pole terms is π·Σ Im A_j (single residues can be complex; the total area is this sum).
  energy route : ξ = V_p ε0 |<E_y>|² / (2 W_dep), W_dep = W_e + W_m − P·Rd/c (meaningful for a single pole).
  band shape   : S(ω) = Re Z·λ²/(π η0 d²) (direction-averaged enhancement, D = 1 level; G²/D without loss). Peak, half-power band,
                 factor Π = S_peak·FBW / [λ_peak³/(2π² V_p)]  (ratio to the single-resonance limit, Eq. (13), D = 1),
                 Eq. (14): smallest S·B(1 + B²/12) / [λ0³/(4π V_p)] for each B and the best B,
                 ∫Re Z dω over the sweep / Bode total.
  receive      : G²(f) of the canonical directions: peak, FBW, ratio to the D = 1 level (D also from the direction file).
Usage: python analysis/symmetric_analysis.py data/symmetric/<name>_sweep.json [--pole 2] [--port 0]
"""
import argparse, json, math, pathlib
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0


def fit_pole_n(w, Z, n=1, start=None):
    """n poles + linear background. Returns p (n), A (n), (B, C), largest residual (relative to |Z|_max), relative rms residual."""
    wm = w.mean(); s = w[-1] - w[0]; u = (w - wm) / s; zs = np.abs(Z).max()

    def lin(q):
        M = np.column_stack([1 / (u - qq) for qq in q] + [np.ones_like(u), u])
        coef, *_ = np.linalg.lstsq(M, Z / zs, rcond=None)
        return coef, M

    def resid(v):
        q = v[:n] + 1j * v[n:]
        coef, M = lin(q)
        r = M @ coef - Z / zs
        return np.concatenate([r.real, r.imag])

    candidates = []
    if start is not None:
        candidates.append(np.array(start, dtype=complex))
    i = int(np.argmax(Z.real)); half = u[Z.real >= Z.real[i] / 2]; half_width = max(half[-1] - half[0], u[1] - u[0]) / 2
    if n == 1:
        candidates.append(np.array([u[i] - 1j * half_width]))
    else:
        for dx in (0.3, 0.6, 1.0, 1.5, 2.5):
            for gg in ((1.0, 1.0), (0.5, 1.5), (1.5, 0.5), (0.3, 1.0), (1.0, 0.3)):
                candidates.append(np.array([u[i] - dx * half_width - 1j * gg[0] * half_width, u[i] + dx * half_width - 1j * gg[1] * half_width]))
    best = None
    for q0 in candidates:
        v0 = np.concatenate([q0.real, q0.imag])
        try:
            sol = least_squares(resid, v0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        except Exception:
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    q = best.x[:n] + 1j * best.x[n:]
    coef, M = lin(q)
    order = np.argsort(q.real)
    p = wm + s * q[order]; A = coef[:n][order] * zs * s
    r = M @ coef - Z / zs
    return p, A, (coef[n] * zs, coef[n + 1] * zs / s), float(np.max(np.abs(r))), float(np.sqrt(np.mean(np.abs(r)**2)))


def half_power(f, y, n_fine=40001):
    """Peak and half-power band of the curve (cubic interpolation; the FIRST crossing of one half on each side of the peak). None if there is none."""
    cs = CubicSpline(f, y); ff = np.linspace(f[0], f[-1], n_fine); yy = cs(ff)
    i = int(np.argmax(yy)); pk = yy[i]
    below = np.where(yy[:i] < pk / 2)[0]; above = np.where(yy[i:] < pk / 2)[0]
    if len(below) == 0 or len(above) == 0 or i in (0, len(ff) - 1):
        return None
    f1, f2 = ff[below[-1]], ff[i + above[0]]
    inner = yy[below[-1] + 1:i + above[0]]
    return {"f_peak": float(ff[i]), "peak": float(pk), "f_lower": float(f1), "f_upper": float(f2), "FBW": float((f2 - f1) / ff[i]),
            "FBW_center": float((f2 - f1) / (0.5 * (f1 + f2))), "in_band_min/peak": float(inner.min() / pk), "ff": ff, "yy": yy}


def in_band_14(f, S, Vp, f_center=None):
    """Eq. (14): G²_min·B(1 + B²/12) <= D λ0³/(4π V_p). S = G²/D. Band center f_mid (if not given, the best center is searched as well).
    Returns the best (ratio, B, center)."""
    cs = CubicSpline(f, S); ff = np.linspace(f[0], f[-1], 4001); yy = cs(ff)
    best = (0.0, None, None)
    centers = [f_center] if f_center else ff[(ff > f[0] + 0.1 * (f[-1] - f[0])) & (ff < f[-1] - 0.1 * (f[-1] - f[0]))][::20]
    for fm in centers:
        halfmax = min(fm - f[0], f[-1] - fm)
        for h in np.linspace(halfmax / 200, halfmax, 200):
            m = yy[(ff >= fm - h) & (ff <= fm + h)]
            if len(m) < 3:
                continue
            B = 2 * h / fm; lam0 = c0 / fm
            ratio = m.min() * B * (1 + B * B / 12) / (lam0**3 / (4 * math.pi * Vp))
            if ratio > best[0]:
                best = (float(ratio), float(B), float(fm))
    return best


def analysis(route, npoles=1, port=None, quiet=False):
    route = pathlib.Path(route); d = json.loads(route.read_text()); P = d["params"]
    nk = d["points"]; f = np.array([n["f_Hz"] for n in nk]); w = 2 * math.pi * f; Rd = P["Rd"]
    out = {"file": route.name, "family": P["family"], "ndof": d["ndof"], "sim": P.get("sim", ""), "ports": []}
    for k, kp in enumerate(d["ports"]):
        if port is not None and k != port:
            continue
        Vp, dd = kp["V_p_m3"], kp["d_m"]; bode = math.pi * dd**2 / (2 * eps0 * Vp)
        Z = np.array([n["transmit"][k]["Z_re"] + 1j * n["transmit"][k]["Z_im"] for n in nk])
        s = {"port": kp["name"], "V_p_mm3": Vp * 1e9, "d_mm": dd * 1e3}
        for n in sorted({1, npoles}):
            if len(f) < 3 * n + 3:
                continue
            p, A, (B, C), residual, rms = fit_pole_n(w, Z, n)
            pole_rows = []
            for pj, Aj in zip(p, A):
                pole_rows.append({"f0_GHz": pj.real / 2 / math.pi / 1e9, "Q": pj.real / (-2 * pj.imag), "rho": math.pi * Aj.imag / bode,
                            "A_phase_deg": math.degrees(math.atan2(Aj.real, Aj.imag)), "sweep_inside": bool(w[0] < pj.real < w[-1])})
            s[f"pole{n}"] = {"poles": pole_rows, "rho_total": float(sum(x["rho"] for x in pole_rows)), "residual_max": residual, "residual_rms": rms}
        k1 = s["pole1"]["poles"][0]; f0 = k1["f0_GHz"] * 1e9; lam0 = c0 / f0
        s.update({"V_p/lam0^3": Vp / lam0**3, "d/lam0": dd / lam0})
        g0 = nk[0]["transmit"][k]
        if "W_e" in g0:
            def xi_at(nn):
                g = nn["transmit"][k]; Wdep = g["W_e"] + g["W_m"] - g["P_port (I=Aport)"] * Rd / c0
                return (Vp * eps0 * g["Ep_coherent"]**2 / (2 * Wdep), Vp * eps0 * g["Ep_coherent"]**2 / (4 * g["W_e"]), 4 * Wdep / (mu0 * g["Hs2_metal"]),
                        g["Ep_coherent"]**2 / g["Ep2_meansq"], g["W_e"] / g["W_m"], 2 * g.get("W_e_glass", 0.0) / Wdep)
            tab = np.array([xi_at(nn) for nn in nk]); deg = [float(np.interp(f0, f, tab[:, j])) for j in range(tab.shape[1])]
            s["energy"] = {"xi (P·Rd/c removed)": deg[0], "xi_raw (4W_e)": deg[1], "Lambda_m": deg[2], "Lambda/lam0": deg[2] / lam0,
                           "uniformity": deg[3], "W_e/W_m": deg[4], "f_g (energy share of the glass)": deg[5]}
        # band shape (direction averaged)
        S = Z.real * (c0 / f)**2 / (math.pi * eta0 * dd**2)
        yg = half_power(f, S)
        if yg is not None:
            lam_t = c0 / yg["f_peak"]; lam_m = c0 / (0.5 * (yg["f_lower"] + yg["f_upper"]))
            b = {kk: vv for kk, vv in yg.items() if kk not in ("ff", "yy")}
            b["factor_13 (lam peak)"] = yg["peak"] * yg["FBW"] / (lam_t**3 / (2 * math.pi**2 * Vp))
            b["factor_13 (lam at the band center)"] = yg["peak"] * yg["FBW_center"] / (lam_m**3 / (2 * math.pi**2 * Vp))
            # weighted by ω² (the weight of the sum rule itself): ω²S at the peak point instead of S_peak, band Δω -> Π' = ω_t² S_t Δω /(π c³/V_p) · ...
            o14 = in_band_14(f, S, Vp)
            b["ratio_14_best"] = o14[0]; b["B_best"] = o14[1]; b["f_center_best_GHz"] = (o14[2] or 0) / 1e9
            o14y = in_band_14(f, S, Vp, 0.5 * (yg["f_lower"] + yg["f_upper"]))
            b["ratio_14 (centered on the half-power band, best B)"] = o14y[0]; b["B (centered on the half-power band)"] = o14y[1]
            s["band_S"] = b
        cs = CubicSpline(w, Z.real)
        s["integral_ReZ_sweep/bode"] = float(cs.integrate(w[0], w[-1]) / bode)
        s["sweep_GHz"] = [float(f[0] / 1e9), float(f[-1] / 1e9), len(f)]
        # receive curves
        if "recv" in nk[0]:
            s["recv"] = {}
            for yn in nk[0]["recv"]:
                g2 = np.array([nn["recv"][yn]["G2"][k] for nn in nk]); e = half_power(f, g2)
                rec = {"G2_f0": float(np.interp(f0, f, g2)), "S_f0": float(np.interp(f0, f, S)), "D_f0 (G²/S, lossless)": float(np.interp(f0, f, g2 / S))}
                rec["D(f) = G²/S"] = [float(x) for x in (g2 / S)]
                if e is not None:
                    lam = c0 / e["f_peak"]
                    rec.update({"f_peak_GHz": e["f_peak"] / 1e9, "G_peak": math.sqrt(e["peak"]), "FBW": e["FBW"], "in_band_min/peak": e["in_band_min/peak"],
                                "G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)": e["peak"] * e["FBW"] / (lam**3 / (2 * math.pi**2 * Vp))})
                    o14 = in_band_14(f, g2, Vp)
                    rec["ratio (14) for G2, D = 1 (best B)"] = o14[0]; rec["B_best"] = o14[1]
                for extra in ("E_center", "E_axis_avg", "E_box_avg"):
                    if extra in nk[0]["recv"][yn]:
                        v = np.array([nn["recv"][yn][extra] for nn in nk]); ee = half_power(f, v**2)
                        rec[extra + "_f0"] = float(np.interp(f0, f, v))
                        if ee is not None:
                            rec[extra + "_peak"] = math.sqrt(ee["peak"]); rec[extra + "_FBW_power"] = ee["FBW"]
                s["recv"][yn] = rec
        out["ports"].append(s)
    return out


def summary_write(o):
    print(f"\n{o['file']}  ({o['family']}, ndof {o['ndof']}, sim '{o['sim']}')")
    for s in o["ports"]:
        for n in (1, 2):
            if f"pole{n}" in s:
                kk = s[f"pole{n}"]
                print(f"  [{s['port']}] {n} pole: " + " | ".join(f"f0 {x['f0_GHz']:.5f} Q {x['Q']:.2f} ρ {x['rho']:.4f} (phase {x['A_phase_deg']:+.1f}°)" for x in kk["poles"])
                      + f"  Σρ {kk['rho_total']:.4f}  residual {kk['residual_max']:.1e}")
        if "energy" in s:
            e = s["energy"]; print(f"      energy: ξ {e['xi (P·Rd/c removed)']:.4f} (raw {e['xi_raw (4W_e)']:.4f})  Λ/λ {e['Lambda/lam0']:.4f}  unif {e['uniformity']:.4f}  f_g {e['f_g (energy share of the glass)']:.4f}")
        if "band_S" in s:
            b = s["band_S"]; print(f"      S: peak {b['peak']:.2f} @ {b['f_peak']/1e9:.5f}  FBW {b['FBW']:.5f}  factor(13) {b['factor_13 (lam peak)']:.4f} / {b['factor_13 (lam at the band center)']:.4f}"
                                     f"  in-band min/peak {b['in_band_min/peak']:.3f}  (14) best {b['ratio_14_best']:.4f} @ B {b['B_best']:.4f}")
        print(f"      ∫ReZ dω (sweep {s['sweep_GHz']}) / Bode = {s['integral_ReZ_sweep/bode']:.4f}   V_p/λ³ {s['V_p/lam0^3']:.3e}")
        for yn, rec in s.get("recv", {}).items():
            extra = "".join(f"  {q} {rec[q]:.3f}" for q in ("E_center_peak", "E_axis_avg_peak", "E_box_avg_peak") if q in rec)
            if "G_peak" in rec:
                print(f"      receive {yn}: G {rec['G_peak']:.3f} FBW {rec['FBW']:.5f} D=1 level {rec['G2FBW/[lam^3/(2pi^2 Vp)] (D = 1 level)']:.4f}  D(f0) {rec['D_f0 (G²/S, lossless)']:.4f}{extra}")
            else:
                print(f"      receive {yn}: half-power points outside the sweep; G(f0) {math.sqrt(rec['G2_f0']):.3f}  D(f0) {rec['D_f0 (G²/S, lossless)']:.4f}{extra}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("files", nargs="+"); ap.add_argument("--pole", type=int, default=1); ap.add_argument("--port", type=int, default=None)
    a = ap.parse_args()
    target = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric" / "analysis.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(target.read_text()) if target.exists() else {}
    for y in a.files:
        o = analysis(y, a.pole, a.port); old[o["file"]] = o; summary_write(o)
    target.write_text(json.dumps(old, indent=1, ensure_ascii=False, default=float))
