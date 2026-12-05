# -*- coding: utf-8 -*-
"""quick_test.py — a short check of the bound and of the sum rule against the stored data (about one second on a laptop).

1. Bound (Eq. 13 of the article, single Lorentzian), its in-band form (Eq. 14) and the second-order Butterworth form, written here
   again in closed form:
       single Lorentzian      G² FBW               <= D λ³ / (2π² V_p)
       in-band minimum        G²_min B (1 + B²/12) <= D λ³ / (4π V_p)                     (B = 1/Q)
       2nd-order Butterworth  G² B                 <= (4/π) sin(π/4) D λ³ / (4π V_p)
   For every published design of data/benchmark.json the share of the bound, 100 G² FBW / bound (%), is recomputed from the stored
   inputs (f, G, Q range, V_p, D, line shape) and compared with the stored value.
2. Sum rule (Eq. 12), closed-form ports (Appendix A): N = ∫ Re Z dω / [π d² / (2 ε0 V_p)] must equal 1 − L0.
     sphere with a uniform current in free space (L0 = 1/3):  N = (4 / 9π) ∫_0^∞ 9 j1(x)² dx                       -> 2/3
     parallel-plate TEM line, V_p touching both plates (L0 = 0), no glass and touching glass (ε_r = 4.6, t = 0.25 l)  -> 1
   The integrals are recomputed and compared with the prediction (tolerance 1e-6, as quoted in the article) and with
   data/sum_rule_exact.json.

    python quick_test.py

Exit code 0 (PASS) if every recomputed value agrees with the stored one within a relative 1e-9 and every closure is within 1e-6.
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy import integrate, special

HERE = os.path.dirname(os.path.abspath(__file__))
C0 = 299792458.0
TOL_STORED = 1e-9
TOL_CLOSURE = 1e-6


def bound_share(r):
    """100 G² FBW / bound (%) for the two ends of the Q range of one benchmark row."""
    lam3 = (C0 / r["f_Hz"] * 1e3) ** 3                       # mm³, V_p is stored in mm³
    D, Vp, G = r["D"], r["V_p_mm3"], r["G"]
    out = []
    for Q in r["Q_power_range"]:
        B = 1.0 / Q
        if r["shape"].startswith("in-band minimum"):
            out.append(100 * G**2 * B * (1 + B**2 / 12) / (D * lam3 / (4 * math.pi * Vp)))
        elif r["shape"].startswith("2nd-order Butterworth"):
            out.append(100 * G**2 * B / ((4 / math.pi) * math.sin(math.pi / 4) * D * lam3 / (4 * math.pi * Vp)))
        else:
            out.append(100 * G**2 * B / (D * lam3 / (2 * math.pi**2 * Vp)))
    return [min(out), max(out)]


def n_sphere(X=4000.0):
    val, _ = integrate.quad(lambda x: (3 * special.spherical_jn(1, x)) ** 2, 0, X, limit=20000)
    return 4 / (9 * math.pi) * (val + 9 * 0.5 / X)          # tail: j1² ~ cos²(x)/x², mean 1/(2x²)


def z_tem(wn, er, tl):
    """Port impedance of the TEM line (units l = c = Y0 = C_inf = 1): V_p of length 1, glass of length tl on both sides, then an
    infinite empty line."""
    th = wn / 2
    n = np.sqrt(er + 0j)
    tg = np.tan(n * wn * tl)
    yout = n * (1 + 1j * n * tg) / (n + 1j * tg)
    sinc = np.sinc(th / np.pi)
    return (1 / (1j * wn)) * (1 - yout * sinc / (yout * np.cos(th) + 1j * np.sin(th)))


def n_tem(er, tl, W=3000.0, npt=1500001):
    w = np.linspace(1e-6, W, npt)
    I1 = integrate.simpson(z_tem(w, er, tl).real, x=w)
    h = npt // 2
    I2 = integrate.simpson(z_tem(w[:h + 1], er, tl).real, x=w[:h + 1])
    return (2 * I1 - I2) / (math.pi / 2)                    # Richardson: I(W) = I_inf - c/W


def main():
    t0 = time.time()
    worst_stored, worst_closure = 0.0, 0.0
    bench = json.load(open(os.path.join(HERE, "data", "benchmark.json"), encoding="utf-8"))["rows"]
    print("1. Share of the bound (%%), %d published designs: recomputed / stored" % len(bench))
    for r in bench:
        new, old = bound_share(r), r["ratio_%_range"]
        d = max(abs(a / b - 1) for a, b in zip(new, old))
        worst_stored = max(worst_stored, d)
        print("   %-58s %10.4g ... %-10.4g  stored %10.4g ... %-10.4g  rel. diff %.1e" % (r["design"][:58], new[0], new[1], old[0], old[1], d))
    stored = json.load(open(os.path.join(HERE, "data", "sum_rule_exact.json"), encoding="utf-8"))
    tem = stored["B_TEM_line (N raw, N with tail); prediction 1"]
    cases = [("sphere, free space (L0 = 1/3)", n_sphere, 2 / 3, stored["A_sphere_empty_space"]["N (with tail)"]),
             ("TEM line, no glass (L0 = 0)", lambda: n_tem(1.0, 0.0), 1.0, tem["no glass (infinite line)"][1]),
             ("TEM line, touching glass er = 4.6, t = 0.25 l (L0 = 0)", lambda: n_tem(4.6, 0.25), 1.0,
              tem["touching glass er=4.6, t=0.25 l (nondispersive)"][1])]
    print()
    print("2. Sum rule, closed-form ports: N = integral / [pi d^2 / (2 eps0 V_p)]")
    for name, fun, pred, old in cases:
        N = fun()
        dc, ds = abs(N - pred), abs(N / old - 1)
        worst_closure, worst_stored = max(worst_closure, dc), max(worst_stored, ds)
        print("   %-55s N = %.9f  prediction %.9f  |N - prediction| %.1e  stored %.9f  rel. diff %.1e" % (name, N, pred, dc, old, ds))
    ok = worst_stored < TOL_STORED and worst_closure < TOL_CLOSURE
    print()
    print("largest relative difference from the stored values: %.1e (tolerance %.0e)" % (worst_stored, TOL_STORED))
    print("largest closure error of the sum rule: %.1e (tolerance %.0e)" % (worst_closure, TOL_CLOSURE))
    print("%s  [%.1f s]" % ("PASS" if ok else "FAIL", time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
