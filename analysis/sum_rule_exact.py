#!/usr/bin/env python3
# Closure check of the sum rule (Eq. 12): sphere (L0 = 1/3) and TEM line with touching glass (L0 = 0).
# Written independently of the derivation code; the article quotes these closures in Sec. III A and Appendix A.
"""Two exact checks of the sum rule (Eq. 12), independent of the derivation code.
A) Uniform current inside a sphere in free space (derived by hand): R(k) = (eta0 k^2 d^2/6pi) [3 j1(kb)/(kb)]^2
   -> N = ∫R dw / [pi d^2/(2 eps0 Vp)] must be 1 - L0 = 2/3 (L0 = 1/3).
B) Parallel-plate TEM line (plate spacing g, width w, no fringe): V_p is a vacuum section of length l touching the two PEC plates;
   on both sides glass-filled sections TOUCHING V_p (eps_r, length t; non-dispersive or Lorentz dispersive + lossy),
   then an infinite empty line or, on one side, a short circuit (DC path). Telegrapher equations in closed form:
   Z = (1/(jwC_inf)) [1 - Yout*sinc(th)/(Yout*cos(th) + j*Y0*sin(th))] (symmetric);  C_inf = eps0*w*l/g = eps0*Vp/g^2.
   Prediction: N = ∫_0^∞ Re Z dw / (pi/(2 C_inf)) = 1 (L0 = 0; the line is not open at DC), independent of the glass.
   The asymmetric case (glass + short circuit on one side, infinite line on the other) is solved as a 2x2 system.
Numerical integral: up to a finite W + 1/W extrapolation for the tail (Richardson)."""
import json, math
import numpy as np
from scipy import integrate, special
out = {}
# ---------- A ----------
f = lambda x: (3*special.spherical_jn(1, x))**2      # k^2 [3 j1/(kb)]^2 -> (1/b^2) * 9 j1(x)^2 ; N = (4/pi)... below
# ∫R dw = c eta0 d^2/(6 pi b^3) ∫ 9 j1^2 dx ; Bode = pi d^2/(2 eps0 Vp) = 3 d^2/(8 eps0 b^3)  -> N = (4/(9 pi)) ∫ 9 j1^2 dx
X = 4000.0
val, _ = integrate.quad(f, 0, X, limit=20000)
tail = 9*0.5/X                                      # j1^2 ~ cos^2/x^2, mean 1/(2x^2) -> ∫_X^∞ = 1/(2X)
out["A_sphere_empty_space"] = {"N (X=4000, no tail)": 4/(9*math.pi)*val, "N (with tail)": 4/(9*math.pi)*(val+tail), "prediction 1-L0": 2/3}

# ---------- B ----------
def Z_sim(wn, er_fun, tl):
    """Symmetric: V_p (length 1, empty), glass on both sides (length tl, er_fun(wn)), then an infinite empty line. Units: l = 1, c = 1, Y0 = 1, C_inf = 1."""
    th = wn/2
    er = er_fun(wn); n = np.sqrt(er+0j); Yg = n
    tg = np.tan(n*wn*tl)
    Yout = Yg*(1 + 1j*Yg*tg)/(Yg + 1j*tg)
    sinc = np.sinc(th/np.pi)
    return (1/(1j*wn))*(1 - Yout*sinc/(Yout*np.cos(th) + 1j*np.sin(th)))

def Z_asym(wn, er_fun, tl, s):
    """Asymmetric: on the left glass (tl) + short circuit (at the end of the glass, s = 0) or glass + empty line s + short circuit; on the right an infinite empty line."""
    th = wn/2; er = er_fun(wn); n = np.sqrt(er+0j); Yg = n
    # left: admittance seen from the short circuit (empty line s), then glass tl
    YL = 1/(1j*np.tan(wn*s)) if s > 0 else np.inf
    tg = np.tan(n*wn*tl)
    Yl = Yg/(1j*tg) if not np.isfinite(np.abs(YL)).all() else Yg*(YL + 1j*Yg*tg)/(Yg + 1j*YL*tg)
    Yr = 1.0
    # source region: v = vp + a cos(kx) + b sin(kx), i = -j(a sin - b cos)  (Y0 = 1), vp = I/(j w C_inf) = 1/(j wn)
    vp = 1/(1j*wn); cth, sth = np.cos(th), np.sin(th)
    # x = +1/2: i = Yr v ; x = -1/2: -i = Yl v  (outgoing current)
    # i(x) = -j(a sin(kx) - b cos(kx))
    A11 = -1j*sth - Yr*cth; A12 = 1j*cth - Yr*sth; B1 = Yr*vp
    A21 = -1j*sth - Yl*cth; A22 = -1j*cth + Yl*sth; B2 = Yl*vp
    det = A11*A22 - A12*A21
    a = (B1*A22 - A12*B2)/det
    return vp + a*np.sinc(th/np.pi)      # the mean of the sin term is zero

def N_calc(Zf, W=3000.0, npt=1500001):
    """∫ Re Z dw (0..W), Simpson on a dense grid; 1/W extrapolation of the tail."""
    w = np.linspace(1e-6, W, npt)
    I1 = integrate.simpson(Zf(w).real, x=w)
    h = npt//2
    I2 = integrate.simpson(Zf(w[:h+1]).real, x=w[:h+1])
    # I(W) = I_inf - c/W  -> I_inf = 2 I(W) - I(W/2)
    return I1/(math.pi/2), (2*I1 - I2)/(math.pi/2)

const = lambda er: (lambda wn: er + 0*wn)
lorentz = lambda es, w0, gam: (lambda wn: 1 + (es-1)*w0**2/(w0**2 - wn**2 + 1j*gam*wn))   # e^{jwt}: Im eps < 0 (lossy)
B = {}
B["no glass (infinite line)"] = N_calc(lambda w: Z_sim(w, const(1.0), 0.0))
B["touching glass er=4.6, t=0.25 l (nondispersive)"] = N_calc(lambda w: Z_sim(w, const(4.6), 0.25))
B["touching glass er=20, t=0.5 l (nondispersive)"] = N_calc(lambda w: Z_sim(w, const(20.0), 0.5))
B["touching Lorentz glass (static 4.6, w0=40, gam=2), t=0.25 l"] = N_calc(lambda w: Z_sim(w, lorentz(4.6, 40.0, 2.0), 0.25))
B["touching glass 0.25 l + short circuit on one side; infinite line on the other side"] = N_calc(lambda w: Z_asym(w, const(4.6), 0.25, 0.0))
B["glass 0.25 l on one side + empty line 0.6 l + short circuit"] = N_calc(lambda w: Z_asym(w, const(4.6), 0.25, 0.6))
out["B_TEM_line (N raw, N with tail); prediction 1"] = {k: [float(v[0]), float(v[1])] for k, v in B.items()}
import pathlib
(pathlib.Path(__file__).resolve().parent.parent / "results").mkdir(exist_ok=True)
json.dump(out, open(pathlib.Path(__file__).resolve().parent.parent / "results" / "sum_rule_exact.json", "w"), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))
