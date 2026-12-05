#!/usr/bin/env python3
"""Counterexample tests of the bound (cheap, semi-analytic / exact solutions).
Run: python analysis/counterexample_tests.py
results/derivation/counterexample_tests.json is updated after each test.

Measured quantity (in all tests): N = [∫_0^∞ ω² S dω]·V_p/(2π²c³)  (S: direction-averaged, summed over two polarizations |<E·u>_Vp|²/|E_i|²)
or its equivalent N = [∫ Re Z dω]/(π d²/(2 ε0 V_p)).  Prediction: N = 1/ε_inf(V_p) − L_0  (lossless), smaller with loss.

T1  lossy circuit (LC with a series loss resistance): total resistance identity, radiated-share inequality, single mode G²FBW = η·bound
T2  concentric sphere (Mie, exact): (a) vacuum core + a non-dispersive glass shell TOUCHING it, (b) the same, detached shell,
    (c) V_p filled with dielectric (non-dispersive ε_r), (d) Lorentz dispersive lossy shell (γ sweep)
T3  sphere TOUCHING a PEC plane (image theory, exact): vertical and horizontal polarization
T4  parallel-plate (TEM) line, V_p touches both plates, short-circuit wall at distance s (s = 0 included): exact 1-D solution
T5  n-th order Butterworth: peak×band / single-Lorentzian bound = n·sin(π/2n)
T6  NO all-frequency rule for the mean-square (incoherent) average: empty-space counterexample
Not included: real cell/resonator geometry (full-wave FEM in the main model), superdirective structure (argument only), V_p other than a sphere.
"""
import json, pathlib, numpy as np
OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "derivation"
OUT.mkdir(parents=True, exist_ok=True)
from scipy import special, integrate
out = {}
def save():
    json.dump(out, open(OUT / "counterexample_tests.json", "w"), indent=1, ensure_ascii=False, default=float)

# ---------------- T1: lossy circuit ----------------
# port = terminals of C_p; parallel to C_p: series (L, R_r, R_k). Z = (1/sC) || (sL + R). Share of Re Z going to R_r is R_r/(R_r+R_k).
Cp = 1e-12; f0 = 1e9; w0 = 2*np.pi*f0; L = 1/(w0**2*Cp)
res = []
for Rr, Rk in [(2.0, 0.0), (2.0, 2.0), (0.5, 4.5), (2.0, 18.0)]:
    R = Rr + Rk
    ReZ = lambda w: np.real(1/(1j*w*Cp + 1/(1j*w*L + R)))
    I = 0.0
    edge = np.concatenate(([0], np.linspace(0.02, 8, 4000)*w0))
    for a, b in zip(edge[:-1], edge[1:]): I += integrate.quad(ReZ, a, b, limit=200)[0]
    I += integrate.quad(ReZ, edge[-1], np.inf, limit=400)[0]
    w = np.linspace(0.8, 1.2, 800001)*w0; rz = ReZ(w)*Rr/R          # radiation resistance
    pk = rz.max(); half = w[rz >= pk/2]; FBW = (half[-1]-half[0])/w[rz.argmax()]
    # single-mode bound (L_0 = 0): R_rad,peak·FBW ≤ (2/π)·(π/(2Cp))/w0 = 1/(w0 Cp)
    res.append({"R_r": Rr, "R_loss": Rk, "eta": Rr/R, "Q_L": 1/(w0*R*Cp),
                "int ReZ / [pi/(2Cp)]": I/(np.pi/(2*Cp)), "int R_rad / [pi/(2Cp)]": I*Rr/R/(np.pi/(2*Cp)),
                "R_rad_peak*FBW*w0*Cp (= G2FBW/bound)": pk*FBW*w0*Cp})
out["T1_lossy_circuit"] = res; save(); print("T1", res)

# ---------------- T2: concentric sphere ----------------
def jn(z):  return special.spherical_jn(1, z)
def yn(z):  return special.spherical_yn(1, z)
def djn(z): return special.spherical_jn(1, z, derivative=True)
def dyn(z): return special.spherical_yn(1, z, derivative=True)
def psi(z):  return z*jn(z)
def dpsi(z): return jn(z) + z*djn(z)
def chi(z):  return z*yn(z)
def dchi(z): return yn(z) + z*dyn(z)
def xi(z):   return z*(jn(z) + 1j*yn(z))          # e^{-iωt} convention (Bohren–Huffman), outgoing wave
def dxi(z):  return (jn(z) + 1j*yn(z)) + z*(djn(z) + 1j*dyn(z))

def A1_layer(x1, x2, m1, m2):
    """Inner coefficient A1 of TM1 (E(0) = A1·E_i). Regions: core (m1, r<r1), shell (m2, r1<r<r2), outer vacuum.
    x1 = k r1, x2 = k r2 (arrays). Boundary conditions: E_tangential ∝ [Aζ'(mx)+Bζ'(mx)]/m, H_tangential ∝ Aζ(mx)+Bζ(mx).
    Basis in the shell: ξ⁽¹⁾(z) = −e^{iz}(1+i/z), ξ⁽²⁾(z) = −e^{−iz}(1−i/z) (closed form, n = 1); the exponentials are scaled so that a lossy
    shell gives no overflow and no linear dependence: A2' = A2 e^{i m2 x1}, B2' = B2 e^{−i m2 x2}."""
    n = len(x1); M = np.zeros((n, 4, 4), complex); b = np.zeros((n, 4), complex)
    z1 = m2*x1; z2 = m2*x2; g = np.exp(1j*(z2 - z1))                      # |g| ≤ 1 (Im m2 ≥ 0)
    f1 = lambda z: -(1 + 1j/z);  df1 = lambda z: -(1j - 1/z - 1j/z**2)     # ξ⁽¹⁾ = e^{iz} f1,  ξ⁽¹⁾' = e^{iz} df1
    f2 = lambda z: -(1 - 1j/z);  df2 = lambda z: -(-1j - 1/z + 1j/z**2)    # ξ⁽²⁾ = e^{−iz} f2, ξ⁽²⁾' = e^{−iz} df2
    # unknowns: A1, A2', B2', a   (outside: ψ(x) − a ξ(x))
    M[:, 0, 0] = dpsi(m1*x1)/m1; M[:, 0, 1] = -df1(z1)/m2;   M[:, 0, 2] = -g*df2(z1)/m2
    M[:, 1, 0] = psi(m1*x1);     M[:, 1, 1] = -f1(z1);       M[:, 1, 2] = -g*f2(z1)
    M[:, 2, 1] = g*df1(z2)/m2;   M[:, 2, 2] = df2(z2)/m2;    M[:, 2, 3] = dxi(x2);  b[:, 2] = dpsi(x2)
    M[:, 3, 1] = g*f1(z2);       M[:, 3, 2] = f2(z2);        M[:, 3, 3] = xi(x2);   b[:, 3] = psi(x2)
    return np.linalg.solve(M, b[:, :, None])[:, 0, 0]

def L0_layer(b, r1, r2, e1, e2):
    """Static: dipole p'' = 1 at the centre (in the core medium), response field R. L_0 = (1/(3 e1))(1 − R b³/p'')."""
    # region 1: p''/r² − R r ; shell: A r + B/r² ; outside: C/r²
    M = np.array([[-r1, -r1, -1/r1**2, 0], [-e1, -e2, 2*e2/r1**3, 0], [0, r2, 1/r2**2, -1/r2**2], [0, e2, -2*e2/r2**3, 2/r2**3]], float)
    rhs = np.array([-1/r1**2, 2*e1/r1**3, 0, 0], float)
    R = np.linalg.solve(M, rhs)[0]
    return (1 - R*b**3)/(3*e1)

def N_sphere(b, r1, r2, eps1, eps2, X=4000.0, dx=None):
    """N = (2/(3π)) ∫ x² S dx, x = k b, S = (2/3)|A1|²|3 j1(m1 x)/(m1 x)|². Simpson + 1/X tail extrapolation (X and X/2)."""
    def I_to(Xm):
        mmax = max(abs(np.sqrt(eps1(Xm) if callable(eps1) else eps1)), abs(np.sqrt(eps2(Xm) if callable(eps2) else eps2)), 1.0)
        h = (dx or 0.02)/(mmax*max(r2/b, 1.0)); n = int(Xm/h); n += n % 2
        x = np.linspace(1e-6, Xm, n+1)
        e1 = eps1(x) if callable(eps1) else eps1*np.ones_like(x); e2 = eps2(x) if callable(eps2) else eps2*np.ones_like(x)
        m1 = np.sqrt(e1.astype(complex)); m2 = np.sqrt(e2.astype(complex))
        A1 = A1_layer(x*r1/b, x*r2/b, m1, m2)
        F = 3*jn(m1*x)/(m1*x)
        f = x**2*(2/3)*np.abs(A1*F)**2
        return (2/(3*np.pi))*integrate.simpson(f, x=x)
    I1 = I_to(X/2); I2 = I_to(X)
    return {"N(X/2)": I1, "N(X)": I2, "N_outer": 2*I2 - I1}

t2 = []
# check: empty space (eps = 1): 2/3
r = N_sphere(1.0, 1.0, 1.5, 1.0, 1.0, X=2000); t2.append({"case": "empty space (check)", **r, "pred": 2/3})
# (a) vacuum core (= V_p) + touching glass shell eps_r = 4.6, r2 = 1.25 b
for er, r1, r2, name in [(4.6, 1.0, 1.25, "(a) glass shell V_p-TOUCHING, eps=4.6, r2=1.25b"),
                       (4.6, 1.0, 2.0,  "(a) glass shell touching, eps=4.6, r2=2b"),
                       (20.0, 1.0, 1.5, "(a) high-eps shell touching, eps=20, r2=1.5b"),
                       (4.6, 1.5, 1.8,  "(b) glass shell detached, r1=1.5b, r2=1.8b")]:
    r = N_sphere(1.0, r1, r2, 1.0, er, X=3000); L0 = L0_layer(1.0, r1, r2, 1.0, er)
    t2.append({"case": name, **r, "L_0": L0, "prediction 1-L_0": 1 - L0, "N_outer/pred": r["N_outer"]/(1 - L0)})
    out["T2_concentric_sphere"] = t2; save(); print("T2", t2[-1])
# (c) V_p filled with dielectric: core eps1 (r1 = b), no shell (eps2 = 1)
for er in (2.0, 4.6):
    r = N_sphere(1.0, 1.0, 1.2, er, 1.0, X=3000); L0 = L0_layer(1.0, 1.0, 1.2, er, 1.0)
    t2.append({"case": f"(c) V_p dielectric-filled eps={er}", **r, "L_0": L0, "closed form L_0 = 1/(eps+2)": 1/(er+2),
               "prediction 1/eps - L_0": 1/er - L0, "N_outer/pred": r["N_outer"]/(1/er - L0), "N_outer (compared with the vacuum bound 1)": r["N_outer"]})
    out["T2_concentric_sphere"] = t2; save(); print("T2", t2[-1])
# (d) Lorentz dispersive lossy shell: eps(x) = 1 + 3.6 xT²/(xT² − x² − i g x), x = k b; static eps = 4.6
for g in (0.02, 0.5, 3.0):
    xT = 6.0
    e2 = lambda x, g=g: 1 + 3.6*xT**2/(xT**2 - x**2 - 1j*g*x)
    r = N_sphere(1.0, 1.0, 1.25, 1.0, e2, X=3000); L0 = L0_layer(1.0, 1.0, 1.25, 1.0, 4.6)
    t2.append({"case": f"(d) Lorentz shell (static 4.6, xT=6), gamma={g}", **r, "L_0(static)": L0, "upper bound 1-L_0": 1 - L0,
               "N_outer/(1-L_0)": r["N_outer"]/(1 - L0)})
    out["T2_concentric_sphere"] = t2; save(); print("T2", t2[-1])

# ---------------- T3: sphere touching a PEC plane ----------------
def N_pec(hb, kind, X=4000.0):
    def I_to(Xm):
        n = int(Xm/(0.02/max(hb, 1))); n += n % 2
        x = np.linspace(1e-4, Xm, n+1); u = 2*x*hb
        if kind == "vertical":  M = 3*(np.sin(u)/u**3 - np.cos(u)/u**2)
        else:               M = -1.5*(np.sin(u)/u + np.cos(u)/u**2 - np.sin(u)/u**3)
        return (4/np.pi)*integrate.simpson(jn(x)**2*(1 + M), x=x)
    I1 = I_to(X/2); I2 = I_to(X); return I1, I2, 2*I2 - I1
t3 = []
for hb in (1.0, 1.5, 5.0):
    for kind, pred in (("vertical", 2/3 + 1/(12*hb**3)), ("horizontal", 2/3 + 1/(24*hb**3))):
        I1, I2, Id = N_pec(hb, kind)
        t3.append({"h/b": hb, "polarization": kind, "N(X/2)": I1, "N(X)": I2, "N_outer": Id, "prediction 1-L_0": pred, "N_outer/pred": Id/pred})
out["T3_pec_plane_touching_sphere"] = t3; save(); print("T3", t3)

# ---------------- T4: parallel-plate TEM line, short-circuit wall ----------------
# Re Z = Zc sinc²(kl/2) sin²(k(s + l/2));  N = (2 l/π) ∫ sinc²(kl/2) sin²(k(s+l/2)) dk   (prediction 1, L_0 = 0)
t4 = []
for sl in (0.0, 0.3, 2.0):
    def I_to(Xm):
        n = int(Xm/(0.01/max(1+2*sl, 1))); n += n % 2
        q = np.linspace(1e-6, Xm, n+1)              # q = k l
        return (2/np.pi)*integrate.simpson((np.sin(q/2)/(q/2))**2*np.sin(q*(sl+0.5))**2, x=q)
    I1 = I_to(2000.0); I2 = I_to(4000.0)
    t4.append({"s/l": sl, "N(X/2)": I1, "N(X)": I2, "N_outer": 2*I2 - I1, "pred": 1.0})
# without short circuit (infinite line on both sides): Re Z = (Zc/2) sinc²
q = np.linspace(1e-6, 4000, 800001); I2 = (2/np.pi)*integrate.simpson(0.5*(np.sin(q/2)/(q/2))**2, x=q)
q = np.linspace(1e-6, 2000, 400001); I1 = (2/np.pi)*integrate.simpson(0.5*(np.sin(q/2)/(q/2))**2, x=q)
t4.append({"s/l": "none (infinite line on both sides)", "N(X/2)": I1, "N(X)": I2, "N_outer": 2*I2 - I1, "pred": 1.0})
out["T4_parallel_plate_TEM"] = t4; save(); print("T4", t4)

# ---------------- T5: Butterworth ----------------
t5 = []
for n in (1, 2, 3, 5, 50):
    I = integrate.quad(lambda x: 1/(1 + x**(2*n)), 0, np.inf)[0]      # low-pass |H|²; half-power band [0,1]
    # after the band-pass transformation peak×(half-power band) = 2·1 ; area = 2·I  → peak×band/area = 1/I ; single Lorentzian: 2/π
    t5.append({"n": n, "field/(peak*band)": I, "closed form (π/2n)/sin(π/2n)": (np.pi/(2*n))/np.sin(np.pi/(2*n)),
               "peak*band / single-Lorentzian bound = (π/2)/area": (np.pi/2)/I, "closed form n sin(π/2n)": n*np.sin(np.pi/(2*n))})
out["T5_butterworth"] = t5; save(); print("T5", t5)

# ---------------- T6: no all-frequency rule for the mean-square average ----------------
# empty space, no structure: S_sq = 2/3 (all frequencies). Band [0, k2]: N_sq = (2/(3π))∫_0^{x2} x²(2/3)dx = 4 x2³/(27π)
x2 = (27*np.pi/4)**(1/3)
out["T6_meansq_mean"] = {"S_sq (free space)": 2/3, "N_sq(x2) = 4 x2^3/(27 pi)": "x2 = k2·b",
    "x2 = k2 b where N_sq = 1": x2, "corresponding diameter 2b/lambda": x2/np.pi,
    "comment": "even without a structure the ω²-weighted integral of the mean-square average grows without limit; the all-frequency rule holds only for the coherent average"}
save(); print("T6", out["T6_meansq_mean"])
