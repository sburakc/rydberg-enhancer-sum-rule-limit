#!/usr/bin/env python3
"""Two regimes (mode volume ↔ Chu/efficiency), decomposition of Zhou 2025 and Yang 2024, algebra check of the quantum bound.
Run: python analysis/regimes.py → results/derivation/regime.json
Input numbers: data/published/published_rows_fulltext.json (G, Q, V_p) + electrical sizes read from the papers
  Zhou 2025 (10.1109/TAP.2025.3596373, Conclusion): 0.011λ × 0.008λ × 0.007λ ; Yang 2024 (10.1109/TAP.2024.3385918, Sec. V-C): 0.051λ × 0.054λ × 0.019λ.
Exact (single-mode) decomposition:  G²·FBW / [D λ³/(2π² V_p)] = η_rad · ξ ,  η_rad = Q_L/Q_rad ≤ min(1, Q_L/Q_Chu),  ξ = V_p/V_eff ≤ 1.
Not included: Q_rad and V_eff are not known separately (only their product); a = half diagonal of the bounding box (smallest circumscribed sphere assumed);
the Yang and Zhou measurements are not plane-wave (near-field feed), so G is approximate by definition.
"""
import json, pathlib, numpy as np
OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "derivation"
OUT.mkdir(parents=True, exist_ok=True)
from scipy import optimize
c = 299792458.0; D = 1.5
benchmark = json.load(open(pathlib.Path(__file__).resolve().parent.parent / "data" / "published" / "published_rows_fulltext.json"))["rows"]
def chu(x): return 1/x**3 + 1/x
out = {}
def decompose(name, f, G, Q, Vp_mm3, size_lam):
    lam = c/f*1e3; box = np.prod(size_lam)*lam**3
    a = 0.5*np.sqrt(sum(b*b for b in size_lam))*lam; ka = 2*np.pi*a/lam; Va = 4*np.pi/3*a**3
    body = {"lam_mm": lam, "a_mm (half diagonal)": a, "ka": ka, "Q_Chu": chu(ka), "box_volume_mm3": box, "V_a_mm3 (circumscribed sphere)": Va, "V_p_mm3": Vp_mm3}
    for qname, Qg in (("Q_power = Q", Q), ("Q_power = sqrt3 Q", np.sqrt(3)*Q)):
        A = D*lam**3/(2*np.pi**2*Vp_mm3)                      # (4), L_0 = 0
        ratio = G**2/Qg/A                                        # = η·ξ
        eta_max = min(1.0, Qg/chu(ka))
        Gb = Qg*np.sqrt(D*lam**3/(2*np.pi**2*Vp_mm3*chu(ka))) if Qg < chu(ka) else np.sqrt(Qg*A)
        body[qname] = {"Q_L": Qg, "eta*xi = G2FBW/bound(4)": ratio, "dB": 10*np.log10(ratio), "eta_upper = min(1,Q_L/Q_Chu)": eta_max, "eta_upper_dB": 10*np.log10(eta_max),
                    "remainder (xi * eta/eta_upper) at least": ratio/eta_max, "remaining_dB": 10*np.log10(ratio/eta_max),
                    "V_eff/eta_mm3 = D lam^3/(2 pi^2 G^2 FBW)": D*lam**3/(2*np.pi**2*G**2/Qg), "(V_eff/eta)/box": D*lam**3/(2*np.pi**2*G**2/Qg)/box,
                    "V_eff*(Q_rad/Q_Chu)_mm3 (if Q_L<Q_Chu)": (Vp_mm3/(ratio/eta_max)) if Qg < chu(ka) else None,
                    "G_upper (combined)": Gb, "G/G_upper": G/Gb}
    out[name] = body
z = [s for s in benchmark if s["name"].startswith("Zhou")][0]; y = [s for s in benchmark if s["name"].startswith("Yang")][0]
decompose("Zhou 2025 (15.54 MHz)", z["f_GHz"]*1e9, z["G"], z["Q_power"], z["V_p_mm3"], (0.011, 0.008, 0.007))
decompose("Yang 2024 (250.5 MHz)", y["f_GHz"]*1e9, y["G"], 96.38, y["V_p_mm3"], (0.051, 0.054, 0.019))
# transition: Q_Chu(ka*) = Q  ;  combined factors
out["transition ka* (Q_Chu = Q_loss)"] = {str(Q): optimize.brentq(lambda x: chu(x) - Q, 1e-3, 5) for Q in (30, 100, 300, 1000, 3000, 10000)}
r = np.array([0.01, 0.1, 1.0, 10.0, 100.0])
out["combined factor (r = Q_Chu/Q_loss)"] = {"r": r.tolist(), "general upper: 1/(1+r)": (1/(1+r)).tolist(),
    "TM type (energy sharing): 1/(sqrt(1+r)+sqrt(r))^2": (1/(np.sqrt(1+r)+np.sqrt(r))**2).tolist()}
# numerical check of the TM-type factor: max_ξ ξ(1−ξ)/((1−ξ)+r)
xi = np.linspace(1e-6, 1-1e-6, 2000001)
out["TM factor numeric max / closed form"] = [float((xi*(1-xi)/((1-xi)+rr)).max()*(np.sqrt(1+rr)+np.sqrt(rr))**2) for rr in r]
# ---- quantum bound: algebra check (two routes with arbitrary numbers) ----
hbar = 1.054571817e-34; eps0 = 8.8541878128e-12; eta0 = 376.730313668; kB = 1.380649e-23      # CODATA 2018 (hbar, kB exact; eps0, eta0 derived)
mu = 1.2e-26; n = 3e13; T2 = 4e-7; f0 = 2.3e9; FBW = 7e-3; Dd = 1.5; Vp = 2.1e-7; lam = c/f0
S_atom = hbar/(mu*np.sqrt(n*Vp*T2)); Gmax = np.sqrt(Dd*lam**3/(2*np.pi**2*Vp*FBW)); S1 = S_atom/Gmax
S2 = (hbar/mu)*np.sqrt(2*np.pi**2*FBW/(n*T2*Dd*lam**3))
kT1 = S1**2*Dd*lam**2/(8*np.pi*eta0); kT2 = np.pi*eps0*hbar**2*(FBW*f0)/(4*mu**2*n*T2)
C = 2*np.pi*f0*mu**2*n*T2/(2*np.pi*hbar*eps0*FBW*f0)
out["quantum algebra check (arbitrary numbers)"] = {"S_min ratio of the two routes": S1/S2, "k_B T_N ratio of the two routes": kT1/kT2,
    "k_B T_N / (hbar w / (8 C))": kT2/(hbar*2*np.pi*f0/(8*C)), "C (collective cooperativity, definition: w mu^2 n T2/(2 pi hbar eps0 df))": C, "chi'' = n mu^2 T2/(eps0 hbar)": n*mu**2*T2/(eps0*hbar)}
json.dump(out, open(OUT / "regime.json", "w"), indent=1, ensure_ascii=False, default=float)
print(json.dumps(out, indent=1, ensure_ascii=False, default=float))
