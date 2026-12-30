#!/usr/bin/env python3
"""Coupled-mode model of two resonators. Only resonator 1 contains the probe volume; both of them radiate.

Time factor e^{jωt}. a = (a1, a2). x = ω − ω_ref.
  M(x) = j(x·I − H) + Γ,   H = [[δ1, κ],[κ, δ2]],   Γ = [[γ1, γ12],[γ12, γ2]],  |γ12| <= sqrt(γ1 γ2)   (Γ >= 0: radiation)
  Port impedance Z11(x) = (1/C1)·[M⁻¹]11,  1/C1 = ρ1/C_∞  (ρ1: share of the sum rule used by the probe resonator alone).
  Direction-averaged enhancement S = G²/D ∝ Re Z11 (lossless; Eq. (11) of the article).
  Re [M⁻¹]11 = N/|det|²,  N = γ1 (x2 + κ γ12/γ1)² + (γ1 γ2 − γ12²)(γ2 + κ²/γ1),  x2 = x − δ2.
Tests:
  T1  Butterworth condition: γ1 = 0, δ1 = δ2, γ2 = √2 κ -> Re[M⁻¹]11 = γ2 κ²/(x⁴ + κ⁴); peak × half-power band = 2√2 (single Lorentzian: 2).
  T2  Sum rule: ∫ Re[M⁻¹]11 dx = π for any parameters (numerical integral with an analytic tail correction).
  T3  Scan of γ1 ≠ 0 and γ12 ≠ 0: largest peak × band factor and ratio to Eq. (14) among the responses with a single peak (no ripple).
  T4  Direction-dependent response: G²(x; direction) ∝ |[M⁻¹]11 φ1 + [M⁻¹]12 φ2|²; example with two channels (shared + private), in-band change of D(x).
  T5  Inverse problem: (a1 = δ1 + jγ1, a2 = δ2 + jγ2, κ, γ12) from the two poles and the zero of Z11 (applied to the FEM fit).
Output: results/symmetric/coupled_modes.json
"""
import json, math, pathlib
import numpy as np
from scipy.optimize import minimize

FOLDER = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric"
FOLDER.mkdir(parents=True, exist_ok=True)


def Minv(x, d1, d2, kap, g1, g2, g12):
    """[M⁻¹]11 and [M⁻¹]12 (array x)."""
    m11 = 1j * (x - d1) + g1; m22 = 1j * (x - d2) + g2; m12 = -1j * kap + g12
    det = m11 * m22 - m12 * m12
    return m22 / det, -m12 / det


def shape(d1, d2, kap, g1, g2, g12, n=200001, L=60.0):
    x = np.linspace(-L, L, n) * max(kap, g1, g2, 1e-9)
    r = Minv(x, d1, d2, kap, g1, g2, g12)[0].real
    return x, r


def criterion(x, r):
    """peak, half-power band (outermost first crossings), in-band minimum / peak, factor = peak·band/2 (single Lorentzian = 1), ratio to Eq. (14)."""
    if not np.all(np.isfinite(r)):
        return None
    i = int(np.argmax(r)); pk = r[i]
    below = np.where(r[:i] < pk / 2)[0]; above = np.where(r[i:] < pk / 2)[0]
    if len(below) == 0 or len(above) == 0 or (i - below[-1]) < 8 or above[0] < 8:     # dark mode (very narrow line): not enough samples, skip
        return None
    a, b = below[-1], i + above[0]
    xa = np.interp(pk / 2, [r[a], r[a + 1]], [x[a], x[a + 1]]); xb = np.interp(pk / 2, [r[b], r[b - 1]], [x[b], x[b - 1]])
    inner = r[a + 1:b]
    # number of local maxima (ripple check)
    peaks = int(np.sum((inner[1:-1] > inner[:-2]) & (inner[1:-1] >= inner[2:]) & (inner[1:-1] > 0.5 * pk)))
    # Eq. (14): min·B / π for the best B (the area is relative to π)
    en = 0.0
    dx = x[1] - x[0]; xm = 0.5 * (xa + xb)
    for h in np.linspace(0.05, 1.5, 59) * (xb - xa) / 2:
        m = r[(x >= xm - h) & (x <= xm + h)]
        if m.size:
            en = max(en, m.min() * 2 * h / math.pi)
    return {"peak": float(pk), "band": float(xb - xa), "factor": float(pk * (xb - xa) / 2), "inner_min/peak": float(inner.min() / pk), "peak_count": peaks, "ratio14": float(en)}


def area(d1, d2, kap, g1, g2, g12):
    """∫ Re[M⁻¹]11 dx, tail: Re[M⁻¹]11 -> γ1/x² + O(x⁻³) (|x| -> ∞)."""
    sc = max(kap, g1, g2, abs(d1), abs(d2)); L = 4000.0 * sc; n = 4000001
    x = np.linspace(-L, L, n); r = Minv(x, d1, d2, kap, g1, g2, g12)[0].real
    I = np.trapezoid(r, x) if hasattr(np, "trapezoid") else np.trapz(r, x)
    # tail: [M⁻¹]11 = 1/(j(x − δ1) + γ1 − m12²/m22) ≈ 1/(jx) (1 + (jδ1 − γ1 + ...)/ (jx)) -> Re ≈ γ1_eff/x²; fitted numerically at the end points
    c = r[-1] * x[-1]**2; c2 = r[0] * x[0]**2
    return float(I + c / L + c2 / L)


def inv(p1, p2, z):
    """Poles p1, p2 and zero z of Z11 (e^{jωt}: in the x plane, Im > 0 is decay) -> a1, a2, κ, γ12."""
    a2 = z; a1 = p1 + p2 - a2
    q = np.sqrt(a1 * a2 - p1 * p2 + 0j)               # κ + jγ12 (the sign is free: κ > 0 is chosen)
    if q.real < 0:
        q = -q
    return a1, a2, q.real, q.imag


out = {}
# ---------------- T1
kap = 1.0; x, r = shape(0, 0, kap, 0.0, math.sqrt(2) * kap, 0.0)
o = criterion(x, r); main = math.sqrt(2) * kap**3 / (x**4 + kap**4)
out["T1_butterworth"] = {"factor (single Lorentzian = 1)": o["factor"], "expected": math.sqrt(2), "band/kappa": o["band"] / kap, "max difference from analytic": float(np.max(np.abs(r - main))),
                         "ratio14 (theory 0.5130)": o["ratio14"], "single Lorentzian ratio14 (theory 0.3183)": criterion(*shape(0, 0, 1e-9, 1.0, 1.0, 0.0))["ratio14"]}
print("T1", out["T1_butterworth"])

# ---------------- T2
rng = np.random.default_rng(13); T2 = []
for _ in range(12):
    kap = 10**rng.uniform(-1, 1); g1 = 10**rng.uniform(-2, 0.5); g2 = 10**rng.uniform(-1, 1); c = rng.uniform(-1, 1)
    d1, d2 = rng.uniform(-2, 2, 2)
    A = area(d1, d2, kap, g1, g2, c * math.sqrt(g1 * g2)); T2.append({"kappa": kap, "g1": g1, "g2": g2, "c": c, "d1": d1, "d2": d2, "area/pi": A / math.pi})
out["T2_sum_rule"] = {"examples": T2, "max |area/pi − 1|": float(max(abs(t["area/pi"] - 1) for t in T2))}
print("T2 max dev", out["T2_sum_rule"]["max |area/pi − 1|"])

# ---------------- T3: scan of γ1/κ and c; best single-peak factor over (γ2/κ, δ2/κ)
def best(g1k, c, ripple=True, target="ratio14"):
    en = None
    for g2k in np.linspace(0.6, 2.4, 37):
        for dk in np.linspace(-1.2, 1.2, 49):
            g1 = g1k; g2 = g2k; g12 = c * math.sqrt(g1 * g2)
            x, r = shape(0.0, dk, 1.0, g1, g2, g12, n=8001, L=12.0)
            o = criterion(x, r)
            if o is None:
                continue
            if not ripple and (o["peak_count"] > 1 or o["inner_min/peak"] < 0.5):
                continue
            if en is None or o[target] > en[0][target]:
                en = (o, g2k, dk)
    o, g2k, dk = en
    # fine tuning
    def f(v):
        x, r = shape(0.0, v[1], 1.0, g1k, v[0], c * math.sqrt(g1k * max(v[0], 1e-9)), n=20001, L=12.0); oo = criterion(x, r)
        if oo is None or (not ripple and oo["peak_count"] > 1):
            return 0.0
        return -oo[target]
    s = minimize(f, [g2k, dk], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-7})
    x, r = shape(0.0, s.x[1], 1.0, g1k, s.x[0], c * math.sqrt(g1k * s.x[0]), n=40001, L=12.0); oo = criterion(x, r)
    return {"g1/kappa": g1k, "c": c, "g2/kappa": float(s.x[0]), "delta2/kappa": float(s.x[1]), "factor": oo["factor"], "band/kappa": oo["band"], "ratio14": oo["ratio14"],
            "inner_min/peak": oo["inner_min/peak"], "peak_count": oo["peak_count"]}

T3 = []
for g1k in (0.0, 0.1, 0.2, 0.3):
    for c in ((0.0,) if g1k == 0 else (-1.0, 0.0, 1.0)):
        e = best(g1k, c); T3.append(e)
        print(f"T3 g1/k {g1k:.2f} c {c:+.1f}: g2/k {e['g2/kappa']:.3f} d2/k {e['delta2/kappa']:+.3f} factor {e['factor']:.4f} band/k {e['band/kappa']:.3f} (14) {e['ratio14']:.4f}", flush=True)
out["T3_sweep"] = T3
# effect of γ1 at the fixed Butterworth setting (γ2 = √2 κ, δ = 0), without retuning
T3b = []
for g1k in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3):
    for c in (-1.0, 0.0, 1.0):
        x, r = shape(0.0, 0.0, 1.0, g1k, math.sqrt(2), c * math.sqrt(g1k * math.sqrt(2)), n=40001, L=12.0); o = criterion(x, r)
        T3b.append({"g1/kappa": g1k, "c": c, "factor": o["factor"], "ratio14": o["ratio14"], "peak_count": o["peak_count"], "inner_min/peak": o["inner_min/peak"]})
        print(f"T3b (Butterworth point, not retuned) g1/k {g1k:.2f} c {c:+.1f}: factor {o['factor']:.4f} (14) {o['ratio14']:.4f}", flush=True)
out["T3b_untuned"] = T3b

# ---------------- T4: direction-dependent response. Channel 0 is shared (both resonators radiate), channel 1 belongs to resonator 1 only.
# φ_i(direction) = Σ_c d_ic g_c(direction). Γ = D^T D. Example: γ1 = 0.15κ; share of the common channel c² (γ12 = c sqrt(γ1γ2)).
T4 = []
kap = 1.0; g2 = math.sqrt(2); g1 = 0.15
x = np.linspace(-4, 4, 4001)
for c in (1.0, 0.5, 0.0, -1.0):
    g12 = c * math.sqrt(g1 * g2)
    m11, m12 = Minv(x, 0, 0, kap, g1, g2, g12)
    S = m11.real                                       # direction average ∝ Re Z11
    # direction A: largest direction of the shared channel, the private channel is zero: φ1 = c·sqrt(2γ1), φ2 = sqrt(2γ2)
    GA = np.abs(m11 * c * math.sqrt(2 * g1) + m12 * math.sqrt(2 * g2))**2
    # direction B: private channel only (φ2 = 0): φ1 = sqrt(1 − c²)·sqrt(2γ1)
    GB = np.abs(m11 * math.sqrt(max(1 - c * c, 0)) * math.sqrt(2 * g1))**2
    oS = criterion(x, S); band = (x > -oS["band"] / 2) & (x < oS["band"] / 2)
    DA = GA / S; oA = criterion(x, GA); D0 = float(np.interp(0.0, x, DA))
    T4.append({"c": c, "S factor": oS["factor"], "S ratio14": oS["ratio14"], "direction A: G² factor / D(0)": None if oA is None else oA["factor"] / D0,
               "direction A: G² ratio14 / D(0)": None if oA is None else oA["ratio14"] / D0,
               "direction A: D in-band min/max": float(DA[band].min() / DA[band].max()), "direction A: G² peak shift/kappa": float(x[np.argmax(GA)] - x[np.argmax(S)])})
out["T4_dir"] = T4
print("T4", T4)

# ---------------- T5: self test of the inverse problem
d1, d2, kap, g1, g2, g12 = 0.13, -0.21, 0.9, 0.11, 1.3, 0.25
# poles: (x − a1)(x − a2) = (κ + jγ12)²
a1, a2 = d1 + 1j * g1, d2 + 1j * g2; q2 = (kap + 1j * g12)**2
disc = np.sqrt((a1 - a2)**2 / 4 + q2); p1, p2 = (a1 + a2) / 2 + disc, (a1 + a2) / 2 - disc
b = inv(p1, p2, a2)
out["T5_inv"] = {"inputs": [d1, g1, d2, g2, kap, g12], "found": [b[0].real, b[0].imag, b[1].real, b[1].imag, b[2], b[3]]}
print("T5", out["T5_inv"])
(FOLDER / "coupled_modes.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
