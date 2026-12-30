#!/usr/bin/env python3
"""quick_test.py: a short check of the main results of the article against the stored data (numpy and scipy only, a few seconds).

1. Limit, Eqs. (13) and (14): the share of the limit is recomputed for the 14 published results of Table IV from f, G, Q, V_p and D.
       single resonance   G^2 FBW               <= D lambda^3 / (2 pi^2 V_p)         (FBW = 1/Q)
       in-band minimum    G^2_min B (1 + B^2/12) <= D lambda^3 / (4 pi V_p)          (B = 1/Q)
2. Sum rule, Eqs. (9) and (12): for two ports with a closed form the integral of Re Z, divided by pi d^2/(2 eps0 V_p), must equal 1 - L0.
       sphere with a uniform current in free space (L0 = 1/3)            -> 2/3
       parallel-plate line whose probe section touches both plates (L0 = 0), without glass and with touching glass  -> 1
3. Floor of the readout noise, Eq. (20): T_fl/B = pi eps0 S0^2 V_b / (2 k_B) for the receivers of Table I (S0 rms, V_b = pi w0^2 L).
4. Example of Sec. V G: T_a of Eq. (21), loss term and sum of Eq. (23), best band of Eq. (24).
5. Static factor L0 of a Gaussian beam: far from metal, between two plates (gap 4 w0), in the slot of the block with glass plates.

    python quick_test.py

PASS (exit code 0): every value agrees with the stored one within a relative 1e-9, rounds to the value printed in the article, and the
two closed-form ports close within 1e-6.
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy import integrate, special
from scipy.linalg import solve_banded

HERE = os.path.dirname(os.path.abspath(__file__))
C0, KB, EPS0 = 299792458.0, 1.380649e-23, 8.8541878188e-12
fails = []
worst = 0.0


def load(name):
    return json.load(open(os.path.join(HERE, "data", *name.split("/")), encoding="utf-8"))


def digits(x, n):
    """x with n significant digits, as a number"""
    return float(f"{x:.{n - 1}e}")


def check(name, value, stored=None, printed=None, n=2, unit=""):
    """Compare with the stored value (relative 1e-9) and with the value printed in the article (n significant digits)."""
    global worst
    ok, text = True, "   %-58s %12.6g %-6s" % (name, value, unit)
    if stored is not None:
        r = abs(value / stored - 1)
        worst = max(worst, r)
        ok &= r < 1e-9
        text += "  stored: rel. diff %.1e" % r
    if printed is not None:
        ok &= digits(value, n) == printed
        text += "  article: %g" % printed
    if not ok:
        fails.append(name)
        text += "  <-- DIFFERENT"
    print(text)


# ---------------------------------------------------------------- 1. limit
def share(f, G, Q, Vp_mm3, D, in_band):
    """100 x (gain-bandwidth product) / limit"""
    lam3 = (C0 / f * 1e3) ** 3
    B = 1.0 / Q
    if in_band:
        return 100 * G**2 * B * (1 + B**2 / 12) / (D * lam3 / (4 * math.pi * Vp_mm3))
    return 100 * G**2 * B / (D * lam3 / (2 * math.pi**2 * Vp_mm3))


def published_rows():
    rows = {r["design"]: r for r in load("benchmark.json")["rows"]}
    cell = load("symmetric/holloway_summary.json")["bare_cell F = E_cell/E_incident"]["1.3070 GHz"]["axis"]   # field in the bare glass cell
    # design in data/benchmark.json, printed share (%), inputs replaced in the article (see Table VI and Sec. VI)
    table = [("Holloway SRR (HFSS)", (20,), {"Q_power_range": [135, 135]}),
             ("Holloway SRR (measured)", (18,), {"G": 100 * cell, "Q_power_range": [32 * math.sqrt(3)] * 2}),
             ("Sandidge waveguide cavity 10.2 GHz (HFSS)", (45,), {}), ("Wu PPR (FEM)", (23,), {}), ("Wu TSR (FEM)", (13,), {}),
             ("Wang Size 3 (measured)", (7.8,), {}), ("Wang Size 4 (measured)", (2.9, 3.5), {}),
             ("Wu FP cavity (simulated, with cell)", (44,), {"G": None}),                     # G = measured ratio of the sensitivities
             ("Gao cascaded cavity (measured)", (0.76,), {}), ("Yang PETR (measured)", (0.38, 0.66), {}),
             ("Nan RAFEF1 (measured)", (20,), {}), ("Mao spiral (simulated, Fig. 3c)", (0.023, 0.040), {}),
             ("Zhou square spiral (measured)", (3.4e-6, 5.9e-6), {}), ("Wan MSRR (measured)", (7.2e-4,), {})]
    stored = load("numbers_3.json")["benchmark"]["rows"]
    print("1. Share of the limit (%%), Table IV, %d results" % len(table))
    for i, ((key, printed, new), s) in enumerate(zip(table, stored), 1):
        r = dict(next(v for k, v in rows.items() if k.startswith(key)))
        r.update(new)
        G = r["S0/S"] if r["G"] is None else r["G"]
        v = sorted(share(r["f_Hz"], G, Q, r["V_p_mm3"], r["D"], r["shape"].startswith("in-band")) for Q in r["Q_power_range"])
        for q, t, p in zip(v, (s["lo"], s["hi"]), printed):
            check("%d. %s" % (i, key), q, t, p)
        if max(v) >= 100:
            fails.append(key + " above the limit")


# ---------------------------------------------------------------- 2. sum rule
def n_sphere(X=4000.0):
    val, _ = integrate.quad(lambda x: (3 * special.spherical_jn(1, x)) ** 2, 0, X, limit=20000)
    return 4 / (9 * math.pi) * (val + 9 * 0.5 / X)          # tail: j1^2 ~ cos^2(x)/x^2, mean 1/(2x^2)


def z_tem(wn, er, tl):
    """Port impedance of the plate line (units l = c = Y0 = C_inf = 1): V_p of length 1, glass of length tl on both sides, then an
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


def sum_rule():
    s = load("sum_rule_exact.json")
    tem = s["B_TEM_line (N raw, N with tail); prediction 1"]
    print("\n2. Sum rule: normalized integral of Re Z, prediction 1 - L0")
    for name, N, pred, old in (("sphere in free space (L0 = 1/3)", n_sphere(), 2 / 3, s["A_sphere_empty_space"]["N (with tail)"]),
                               ("plate line, no glass (L0 = 0)", n_tem(1.0, 0.0), 1.0, tem["no glass (infinite line)"][1]),
                               ("plate line, touching glass (L0 = 0)", n_tem(4.6, 0.25), 1.0, tem["touching glass er=4.6, t=0.25 l (nondispersive)"][1])):
        check(name, N, old)
        print("      N = %.9f, prediction %.9f, difference %.1e" % (N, pred, abs(N - pred)))
        if abs(N - pred) > 1e-6:
            fails.append(name + " closure")


# ---------------------------------------------------------------- 3. floor of the readout noise
def floor(S0_amplitude, Vb_mm3, B_MHz=1.0):
    """T_fl (K) of Eq. (20) with L0 = 0; the reported sensitivities are field amplitudes, S0 of the article is the rms value"""
    return math.pi * EPS0 * (S0_amplitude**2 / 2) * Vb_mm3 * 1e-9 * B_MHz * 1e6 / (2 * KB)


def noise_floor():
    cell = load("symmetric/holloway_summary.json")["bare_cell F = E_cell/E_incident"]["1.3070 GHz"]["axis"]
    old = {r["name"]: r["Tfl_K_MHz"] for r in load("numbers_3.json")["noise"]}
    print("\n3. Floor of the readout noise per MHz of band (Table I)")
    check("split ring (550 uV/m/rtHz, w0 = 0.2548 mm, L = 12 mm)", floor(550e-6 * cell, math.pi * 0.2548**2 * 12), old["Split ring"], 230, unit="K/MHz")
    check("waveguide cavity (23 uV/m/rtHz, w0 = 0.5 mm, L = 20 mm)", floor(23e-6, math.pi * 0.5**2 * 20), old["Waveguide cavity"], 4.19, 3, "K/MHz")
    check("bare cell (5.5 uV/m/rtHz, w0 = 0.85 mm, L = 50 mm)", floor(5.5e-6, math.pi * 0.85**2 * 50), old["Superheterodyne cell"], 1.73, 3, "K/MHz")


# ---------------------------------------------------------------- 4. example of Sec. V G
def example():
    run = load("symmetric/loss_summary.json")["cases"]["with glass plates (ε_r 4.6)"]["direct"]["dcu"]     # copper and glass loss
    beam = load("beam_field.json")[-1]["beam"]["0.5 mm"]                                                  # field over the beam / over the vapor
    old = load("numbers_3.json")["example"]
    B = run["f0_GHz"] * 1e3 / run["Q_L"]                                                                  # half-power band (MHz)
    eta = run["eta = Q_L/Q_0"]                                                                            # radiation efficiency
    V_eta = 1.2 * 24 * 60 / run["share = rho_0·eta"] / beam["ratio"] ** 2                                 # V_eff/eta_rad for the beam (mm^3)
    Vb = beam["Vb_mm3"]
    Ta = floor(2e-6, Vb, B) * V_eta / Vb                                                                  # Eq. (21), S0 = 2 uV/m/rtHz (amplitude)
    loss = 2 * (1 - eta) / eta * 290                                                                      # Eq. (23), kappa = 2, T_0 = 290 K
    Bi, tau = B * (1 - eta), floor(2e-6, Vb) * V_eta * eta / Vb
    Bopt = Bi * (1 + math.sqrt(1 + 2 * 290 / (tau * Bi)))                                                 # Eq. (24)
    print("\n4. Copper block with glass plates, beam of 1 mm diameter, S0 = 2 uV/m/rtHz (Sec. V G)")
    check("half-power band", B, old["B_MHz"], 19, unit="MHz")
    check("V_eff/(eta_rad V_b)", V_eta / Vb, old["ratio"], 46)
    check("readout temperature", Ta, old["Ta_beam_good"], 82, unit="K")
    check("loss term", loss, old["thermal"], 110, unit="K")
    check("sum", Ta + loss, old["present"], 190, unit="K")
    check("best band", Bopt, old["B_opt"], 25, unit="MHz")


# ---------------------------------------------------------------- 5. static factor of a Gaussian beam
def beam_L0(gap, w0, glass=0.0, er=4.6, ny=2001, nk=240):
    """L0 = int nu d(phi)/dy / int nu^2 with nu = exp(-2(x^2 + y^2)/w0^2) between two plates at y = -gap/2, gap/2 (lengths in mm):
    Gauss-Legendre in k_x, finite differences in y; optional glass layers on both plates."""
    y = np.linspace(-gap / 2, gap / 2, ny)
    h = y[1] - y[0]
    ym = (y[1:] + y[:-1]) / 2
    eps = np.where(np.abs(ym) > gap / 2 - glass, er, 1.0) if glass else np.ones(ny - 1)
    Y = np.exp(-2 * ym**2 / w0**2)
    k, wk = np.polynomial.legendre.leggauss(nk)
    K = 9 / w0
    k, wk = (k + 1) * K / 2, wk * K / 2
    X2 = np.exp(-(k * w0) ** 2 / 4)
    en, total = (eps[1:] + eps[:-1]) / 2, 0.0
    M = np.zeros((3, ny - 2))
    M[0, 1:] = M[2, :-1] = -eps[1:-1] / h**2
    for q, W, x2 in zip(k, wk, X2):
        M[1] = (eps[1:] + eps[:-1]) / h**2 + en * q * q
        phi = np.r_[0, solve_banded((1, 1), M, -(Y[1:] - Y[:-1]) / h), 0]
        total += W * x2 * np.sum(Y * np.diff(phi))
    return total / (np.sum(wk * X2) * np.sum(Y * Y) * h)


def static_factor():
    old = load("beam_depolarization.json")
    print("\n5. Static factor L0 of the beam, w0 = 0.5 mm")
    for name, key, printed, n, arg in (("metal far from the beam (gap 60 w0; theory 1/2)", "far wall (g = 60 w0)", 0.5, 3, dict(gap=30.0, w0=0.5, ny=12001)),
                                    ("plates at a distance of 4 w0", "PEC plate g = 4 w0", None, 3, dict(gap=2.0, w0=0.5)),
                                    ("slot of the block, glass 0.4 mm on both faces", "slot of the block, glass 0.4 mm", 0.29, 2, dict(gap=2.0, w0=0.5, glass=0.4))):
        check(name, beam_L0(**arg), old[key]["fourier"], printed, n)


if __name__ == "__main__":
    t0 = time.time()
    published_rows()
    sum_rule()
    noise_floor()
    example()
    static_factor()
    print("\nlargest relative difference from the stored values: %.1e" % worst)
    for x in fails:
        print("DIFFERENT:", x)
    print("%s  [%.1f s]" % ("FAIL" if fails else "PASS", time.time() - t0))
    sys.exit(1 if fails else 0)
