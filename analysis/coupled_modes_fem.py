#!/usr/bin/env python3
"""Coupled-mode parameters from an FEM sweep of the pair or dipole family (port 0 = probe slot).
Z11(ω) is fitted with two poles + a linear background (symmetric_analysis.fit_pole_n). The FEM uses e^{-iωt}, the coupled-mode code e^{jωt}: the conjugate is taken.
Poles p1, p2 and the zero z of Z11 -> a1 = δ1 + jγ1 (probe), a2 = δ2 + jγ2 (bright), κ, γ12 (coupled_modes.inv).
The zero is found in two ways: (i) from the pole terms only, z = (A1 p2 + A2 p1)/(A1 + A2); (ii) zero of the fit with the background (Newton).
Output row: f1, Q1, f2, Q2, κ/ω0, γ2/κ (target 1.414), (f2 − f1)/(κ/2π) (target 0), γ1/κ, c = γ12/sqrt(γ1γ2).
Usage: python analysis/coupled_modes_fem.py data/symmetric/<name>_sweep.json [...]"""
import json, math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from symmetric_analysis import fit_pole_n, analysis, summary_write


def cmt_extract(route, port=0):
    d = json.loads(pathlib.Path(route).read_text()); nk = d["points"]
    f = np.array([n["f_Hz"] for n in nk]); w = 2 * math.pi * f
    Z = np.array([n["transmit"][port]["Z_re"] + 1j * n["transmit"][port]["Z_im"] for n in nk])
    p, A, (B, C), residual, rms = fit_pole_n(w, Z, 2)
    wm = w.mean()
    z1 = (A[0] * p[1] + A[1] * p[0]) / (A[0] + A[1])
    # zero with the background: Newton
    def Zf(x): return A[0] / (x - p[0]) + A[1] / (x - p[1]) + B + C * (x - wm)
    z2 = z1
    for _ in range(50):
        h = 1e-6 * abs(z2); dz = (Zf(z2 + h) - Zf(z2 - h)) / (2 * h); z2 = z2 - Zf(z2) / dz
    out = {"file": pathlib.Path(route).name, "residual_max": residual, "poles_GHz_Q": [[pp.real / 2 / math.pi / 1e9, pp.real / (-2 * pp.imag)] for pp in p]}
    for name, z in (("pole_terms", z1), ("with_background", z2)):
        P1, P2, Zc = np.conj(p[0]), np.conj(p[1]), np.conj(z)            # e^{jωt} plane: Im > 0 is decay
        a2 = Zc; a1 = P1 + P2 - a2
        q = np.sqrt(a1 * a2 - P1 * P2 + 0j)
        if q.real < 0: q = -q
        kap, g12 = q.real, q.imag; w0 = 0.5 * (a1.real + a2.real)
        g1, g2 = a1.imag, a2.imag
        out[name] = {"f1_GHz": a1.real / 2 / math.pi / 1e9, "Q1": a1.real / (2 * g1) if g1 != 0 else float("inf"), "f2_GHz": a2.real / 2 / math.pi / 1e9, "Q2": a2.real / (2 * g2),
                   "kappa/w0": kap / w0, "g2/kappa (target 1.414)": g2 / kap, "(f2-f1)/(kappa/2pi) (target 0)": (a2.real - a1.real) / kap, "g1/kappa": g1 / kap,
                   "g12/kappa": g12 / kap, "c = g12/sqrt(g1 g2)": g12 / math.sqrt(g1 * g2) if g1 * g2 > 0 else float("nan"),
                   "_a1": [a1.real, a1.imag], "_a2": [a2.real, a2.imag], "_kappa": kap, "_g12": g12}
    return out


if __name__ == "__main__":
    target = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric" / "coupled_modes_fem.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    old = json.loads(target.read_text()) if target.exists() else {}
    for y in sys.argv[1:]:
        o = cmt_extract(y); old[o["file"]] = o
        summary_write(analysis(y, 2, 0))
        for name in ("pole_terms", "with_background"):
            c = o[name]
            print(f"   CMT [{name}]: f1 {c['f1_GHz']:.4f} Q1 {c['Q1']:.1f} | f2 {c['f2_GHz']:.4f} Q2 {c['Q2']:.2f} | κ/ω0 {c['kappa/w0']:.4f} | γ2/κ {c['g2/kappa (target 1.414)']:.3f} (1.414) | Δf/κ {c['(f2-f1)/(kappa/2pi) (target 0)']:+.3f} | γ1/κ {c['g1/kappa']:.3f} | c {c['c = g12/sqrt(g1 g2)']:+.3f}")
    target.write_text(json.dumps(old, indent=1, ensure_ascii=False, default=float))
