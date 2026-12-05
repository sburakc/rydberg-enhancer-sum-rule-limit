#!/usr/bin/env python3
"""Atomic quantities of the benchmark designs (ARC, Alkali Rydberg Calculator).

Run:  python analysis/arc_quantum.py   (needs the ARC package)
Tool: ARC-Alkali-Rydberg-Calculator 3.10.2 (PyPI wheel), reference Šibalić et al., CPC 220 (2017) 319, 10.1016/j.cpc.2017.06.015.
What is computed
  0) Check: the numbers given by ARC against the values reported (also with ARC) in the published papers:
       - Yang TAP 2024: Cs 70S1/2, α(2π·250.5 MHz) = 591.5 MHz·cm²/V²                 [source: yang2024 p. 6, "With the ARC package..."]
       - Mao TAP 2024: Cs 64D5/2 mj = 1/2, α = 5558.57 MHz·cm²/V²                       [source: mao2024 p. 2, Sec. II-A]
       - Wu TAP 2025: Cs 44D5/2 → 45P3/2 resonance 8.57 GHz                             [source: wu2025 abstract and Sec. II]
  1) Resonant (Autler–Townes) readout, Wu 2025: dipole matrix element d (mj = 1/2 → 1/2, π), Ω/2π = d·E/h (Hz / (V/m)),
     splitting observed in the coupling-laser scan Δ_AT = (λc/λp)·Ω/2π (the same relation as Wu Eq. 1).
  2) Off-resonant (AC Stark, heterodyne) readout, Wang 2026 / Yang 2024 / Zhou 2025 / Mao 2024: dynamic polarizability α(f)
     (scalar + tensor, mj = 1/2), shift δ = −½·α·E²; heterodyne small-signal slope dδ/dE_sig = α·E_LO.
  3) Common: Rydberg state lifetime (0 K and 300 K black body), Cs vapour density (300 K).
Unit: ARC SI polarizability Hz·m²/V² → ×1e-2 = MHz·cm²/V². Definition δ = −½αE² (ARC documentation, arXiv:2007.12016).
Not included: hyperfine structure, Doppler average, EIT line shape.
Output: results/arc_quantum.json
"""
import json, pathlib, math
import numpy as np
import arc
from arc import Caesium
from arc.calculations_atom_single import DynamicPolarizability

C = 299792458.0; h = 6.62607015e-34; e = 1.602176634e-19; a0 = 5.29177210903e-11
ea0 = e * a0
cs = Caesium()
out = {"arc_version": getattr(arc, "__version__", "3.10.2"), "atom": "Cs-133"}
LP, LC = 852.35e-9, 509.4e-9          # probe (D2) and coupling wavelengths (852 nm / 509–510 nm in the papers) [source]

def alfa(n, l, j, f_Hz, mj=0.5, nmin=None, nmax=None):
    """Dynamic polarizability (MHz cm²/V²), scalar + tensor for mj (quantization axis = RF polarization)."""
    dp = DynamicPolarizability(cs, n, l, j)
    dp.defineBasis(nmin or max(n - 15, 6), nmax or n + 25)
    a_0, a_1, a_2, a_c, a_p, near = dp.getPolarizability(C / f_Hz, units="SI", mj=mj)
    if j > 0.5:
        a_mj = a_0 + a_2 * (3 * mj**2 - j * (j + 1)) / (j * (2 * j - 1))
    else:
        a_mj = a_0
    return {"alfa0_MHzcm2V2": a_0 * 1e-2, "alfa2_MHzcm2V2": a_2 * 1e-2, "alfa_mj_MHzcm2V2": a_mj * 1e-2,
            "en_near_case": str(near)}

# ---------- 0) check ----------
validation = {}
r = alfa(70, 0, 0.5, 250.5e6)
validation["Yang 70S1/2 @250.5 MHz"] = {"ARC": r["alfa_mj_MHzcm2V2"], "paper": 591.5,
                                 "ratio": r["alfa_mj_MHzcm2V2"] / 591.5, "detail": r}
for f in (10.223e6, 9.81e6, 1.0e3):
    r = alfa(64, 2, 2.5, f)
    validation[f"Mao 64D5/2 mj=1/2 @{f/1e6:.4g} MHz"] = {"ARC": r["alfa_mj_MHzcm2V2"], "paper": 5558.57,
                                                 "ratio": r["alfa_mj_MHzcm2V2"] / 5558.57, "detail": r}
f_wu = cs.getTransitionFrequency(44, 2, 2.5, 45, 1, 1.5)
validation["Wu 44D5/2->45P3/2 frequency"] = {"ARC_GHz": abs(f_wu) / 1e9, "paper_GHz": 8.57, "diff_MHz": (abs(f_wu) - 8.57e9) / 1e6}
out["validation"] = validation

# ---------- 1) resonant AT: Wu 2025 ----------
R = cs.getRadialMatrixElement(44, 2, 2.5, 45, 1, 1.5)
res = {"radial_matrix_element_ea0": R}
for mj in (0.5, 1.5):
    d = abs(cs.getDipoleMatrixElement(44, 2, 2.5, mj, 45, 1, 1.5, mj, 0))
    res[f"d (mj={mj}->{mj}, pi)_ea0"] = d
    res[f"Omega/2pi per V/m (mj={mj})_MHz"] = d * ea0 / h / 1e6
d12 = abs(cs.getDipoleMatrixElement(44, 2, 2.5, 0.5, 45, 1, 1.5, 0.5, 0))
res["Delta_AT (coupling sweep) per V/m, mj=1/2_MHz"] = (LC / LP) * d12 * ea0 / h / 1e6
# Wu Eq. (1): |E| = 2π ħ Δ_AT λp / (µ λc); 12.5 MHz splitting → the paper gives 0.0655 V/m [source: wu2025 Sec. IV-B]
E_impl = h * 12.5e6 * (LP / LC) / (d12 * ea0)
res["Wu 12.5 MHz AT -> E (with ARC d)_V/m"] = E_impl
res["Wu 12.5 MHz AT -> E of the paper_V/m"] = 0.0655
res["E of the paper: required d_ea0"] = h * 12.5e6 * (LP / LC) / (0.0655 * ea0)
out["resonant_Wu2025"] = res

# ---------- 2) off-resonant (AC Stark) ----------
designs = [("Wang 2026 Size 4", 44, 2, 2.5, 2.05e9), ("Wang 2026 Size 3", 44, 2, 2.5, 3.0e9),
       ("Yang 2024 PETR", 70, 0, 0.5, 250.5e6), ("Zhou 2025 helix", 72, 2, 2.5, 15.54e6),
       ("Mao 2024 helix", 64, 2, 2.5, 9.81e6)]
ac = {}
for name, n, l, j, f in designs:
    r = alfa(n, l, j, f)
    r["f_MHz"] = f / 1e6
    r["case"] = f"{n}{'SPDF'[l]}{int(2*j)}/2"
    r["shift at 1 V/m_Hz"] = 0.5 * r["alfa_mj_MHzcm2V2"] * 1e6 * (1.0 / 100) ** 2   # E = 1 V/m = 0.01 V/cm
    ac[name] = r
# Yang: E_LO = 12.25 V/m (seen by the atoms) [source] → heterodyne slope α·E_LO (Hz / (V/m))
a_y = ac["Yang 2024 PETR"]["alfa_mj_MHzcm2V2"] * 1e6 * 1e-4       # Hz m²/V²
ac["Yang 2024 PETR"]["heterodyne_slope alpha*E_LO (E_LO=12.25 V/m)_Hz_per_Vm"] = a_y * 12.25
ac["Yang 2024 PETR"]["equivalent_dipole alpha*E_LO*h_ea0"] = a_y * 12.25 * h / ea0
out["off_resonance"] = ac

# ---------- 3) lifetime and density ----------
om = {}
for name, n, l, j in [("44D5/2", 44, 2, 2.5), ("45P3/2", 45, 1, 1.5), ("64D5/2", 64, 2, 2.5), ("70S1/2", 70, 0, 0.5), ("72D5/2", 72, 2, 2.5)]:
    t0 = cs.getStateLifetime(n, l, j, temperature=0)
    t3 = cs.getStateLifetime(n, l, j, temperature=300, includeLevelsUpTo=n + 40)
    om[name] = {"lifetime_0K_exponent": t0 * 1e6, "lifetime_300K_exponent": t3 * 1e6, "dogal_width_300K_kHz": 1 / (2 * math.pi * t3) / 1e3}
out["lifetimes"] = om
out["Cs_vapor_density_300K_m-3"] = cs.getNumberDensity(300.0)
out["Cs_vapor_density_293K_m-3"] = cs.getNumberDensity(293.15)

p = pathlib.Path(__file__).resolve().parent.parent / "results" / "arc_quantum.json"
p.parent.mkdir(exist_ok=True)
p.write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float))
print(json.dumps(out, ensure_ascii=False, indent=1, default=float))
