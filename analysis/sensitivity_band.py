#!/usr/bin/env python3
"""Sensitivity–band law and comparison of the published sensitivity gains with the bound.

Law (single Lorentzian, L0 = 0; Eq. (13) + S = S0/G):
  G² ≤ N_V / FBW,  N_V = D λ³/(2π² V_p)                                  (bound constant, dimensionless)
  with the resonator band B = f0·FBW:  G²_max(B) = D c³/(2π² V_p f0² B),   S_min(B) = S0·sqrt(2π² V_p B/(D λ² c))
  i.e. S_min²/B = S0²·2π² V_p/(D λ² c)  (floor of sensitivity squared / bandwidth).
  Largest USEFUL enhancement: B = B_a (atomic instantaneous bandwidth)  →  G_max(B_a).  Valid for B_a ≪ f0.
  Line-shape independent (flat band) equivalent, Eq. (14): G²_min ≤ D c³/(4π V_p f0² B)/(1 + (B/f0)²/12).
Universal plotting variable: x = (V_p/λ³)·FBW  →  G ≤ sqrt(D/(2π² x)).

Input: the rows below; every number is read from the source (bibkey, PDF page). The Q and V_p values agree with data/benchmark.json
(checked by the same row names). "homog": S0 and S on the same cell / same readout, plane-wave feed, V_p documented, band from the G² curve.
Output: results/enhancer/sensitivity_band.json, sensitivity_band_table.md
"""
import json, math, pathlib

c0 = 299792458.0
K = pathlib.Path(__file__).resolve().parent.parent
OUT = K / "results/enhancer"
OUT.mkdir(parents=True, exist_ok=True)
D = 1.5

# Atomic instantaneous bandwidth B_a [source]
BA = [
    {"B_a_Hz": 0.46e6, "source": "talashila2026 (arXiv:2611.41889) PDF p. 16: measured 3 dB band ≈ 460 kHz (photodetector 700 kHz)"},
    {"B_a_Hz": 3.62e6, "source": "gao2026awpl PDF p. 3: 'atomic instantaneous bandwidth is 3.62 MHz in this work'"},
    {"B_a_Hz": 8e6, "source": "manchaiah2026 (arXiv:2509.20632) PDF p. 1, 5, 8: optical homodyne, ≈ 8 MHz; < 20 µV/m/√Hz up to 8 MHz"},
    {"B_a_Hz": 10e6, "source": "tang2026 (arXiv:2511.19867) PDF p. 1, 12: double-sideband −3 dB band exceeds 10 MHz"},
    {"B_a_Hz": 54.6e6, "source": "babusenan2026 PDF p. 13 (citing [53]): multi-dressed-state superheterodyne 54.6 MHz (secondary source)"},
]
BA_GENERAL = "babusenan2026 PDF p. 13: instantaneous band in thermal vapour cells 'typically on the order of a few megahertz (≈1–10 MHz)'"

# Designs that report a sensitivity. S in V/m/√Hz. Q range = power-Q range of benchmark.json (else a note).
ROWS = [
    {"name": "Split ring (Holloway 2022)", "benchmark": "Holloway SRR (measured)", "f": 1.309e9, "Vp_mm3": 1444.32, "Q": [55.42562584220407, 55.42562584220407],
     "S0": 550e-6, "S": 5.5e-6, "source": "holloway2022 PDF p. 4 (550 and 5.5 µV/m/√Hz, 1 s average); p. 2–3 horn antenna",
     "homog": True, "note": "horn antenna feed; V_p between the plates; Q = √3 × 32 (converted from the field curve)"},
    {"name": "Waveguide cavity (Sandidge 2024)", "benchmark": None, "f": 10.2246e9, "Vp_mm3": 1570.8, "Q": [87.7, 495.0],
     "S0": 23e-6, "S": 1.58e-6, "source": "sandidge2024 PDF p. 8–9 (NEF0 ≈ 23, NEF ≈ 1.58 µV/m/√Hz, G = as if connected to a 3/2 antenna); Q: p. 6 (Qi 174, Qc 176) … p. 9 (Qi ≈ 700; Qc 1690 theory)",
     "homog": False, "note": "port-fed, computed for an ideal D = 3/2 antenna; Q_L of the sensitivity measurement not reported (range 88–495)"},
    {"name": "Fabry-Perot cavity (Wu 2025)", "benchmark": "Wu FP cavity (simulated, with cell)", "f": 8.57e9, "Vp_mm3": 5000.0, "Q": [435.0, 435.0],
     "S0": 56e-9 * 100, "S": 5e-9 * 100, "source": "wu2025fp PDF s. 8 (56 → 5 nV/cm/√Hz, 21 dB)",
     "homog": False, "note": "directivity of the cavity not reported (D = 1.5 assumption weak)"},
    {"name": "Cascaded cavity (Gao 2026)", "benchmark": "Gao cascaded cavity (measured) — in-band minimum", "f": 2.906e9, "Vp_mm3": 24.54369260617026, "Q": [2.8945e9 / 227.03e6] * 2,
     "S0": 45.45e-6 * 100, "S": 1.47e-6 * 100, "source": "gao2026awpl PDF p. 4 (45.45 → 1.47 µV/cm/√Hz, 2.906 GHz, 29.8 dB); p. 3 horn antenna; band 2.781–3.008 GHz",
     "homog": False, "inband": True, "note": "3rd-order cavity: in-band form (Eq. 14), compared from above with the peak gain; directivity not reported"},
    {"name": "PCB tunable (Yang 2024)", "benchmark": "Yang PETR (measured)", "f": 250.5e6, "Vp_mm3": 26389.378290154263, "Q": [96.38, 166.93505623445304],
     "S0": 97.44e-6 * 100, "S": 1.73e-6 * 100, "source": "yang2024 PDF s. 1, 7 (97.44 → 1.73 µV/cm/√Hz)",
     "homog": False, "note": "parallel-plate waveguide feed (not a plane wave)"},
    {"name": "Square spiral (Zhou 2025)", "benchmark": "Zhou square spiral (measured)", "f": 15.54e6, "Vp_mm3": 1.5707963267948966, "Q": [778.0, 1347.5355282885894],
     "S0": 10.39e-6 * 100, "S": 2.60e-9 * 100, "source": "zhou2025 PDF s. 1, 4 (10.39 µV/cm/√Hz → 2.60 nV/cm/√Hz)",
     "homog": False, "note": "whip antenna feed (not a plane wave)"},
    {"name": "Multilayer split ring (Wan 2026)", "benchmark": "Wan MSRR (measured)", "f": 20.51e6, "Vp_mm3": 1570.7963267948965, "Q": [820.4, 820.4],
     "S0": 27.46e-6 * 100, "S": 29.09e-9 * 100, "source": "wan2026 PDF s. 1, 4 (27.46 µV/cm/√Hz → 29.09 nV/cm/√Hz)",
     "homog": False, "note": "monopole antenna feed (not a plane wave)"},
]


def calc(r):
    lam = c0 / r["f"]; Vp = r["Vp_mm3"] * 1e-9
    NV = D * lam**3 / (2 * math.pi**2 * Vp)
    G = r["S0"] / r["S"]
    o = dict(r); o.update({"lam_m": lam, "Vp/lam3": Vp / lam**3, "N_V": NV, "G_measured (S0/S)": G, "G_dB": 20 * math.log10(G)})
    FBW = [1 / q for q in r["Q"]]
    if r.get("inband"):
        B = FBW[0]; bound = [D * lam**3 / (4 * math.pi * Vp) / (B * (1 + B * B / 12))] * 2
    else:
        bound = [NV / fb for fb in FBW]
    o["G_allowed"] = [math.sqrt(s) for s in bound]
    o["ratio (G²FBW/bound)"] = [G * G / s for s in bound]
    o["margin_dB (20 log G_allowed/G)"] = [20 * math.log10(math.sqrt(s) / G) for s in bound]
    o["S_min_V/m/rtHz"] = [r["S0"] / math.sqrt(s) for s in bound]
    o["res_band_Hz"] = [r["f"] * fb for fb in FBW]
    o["x = (Vp/lam3)·FBW"] = [Vp / lam**3 * fb for fb in FBW]
    # matched band: B = B_a (if B_a ≪ f0)
    o["matched"] = []
    for b in BA:
        Ba = b["B_a_Hz"]
        if Ba > 0.1 * r["f"]:
            o["matched"].append({"B_a_Hz": Ba, "valid": False}); continue
        Gm = math.sqrt(NV * r["f"] / Ba)
        o["matched"].append({"B_a_Hz": Ba, "valid": True, "G_max": Gm, "G_max_dB": 20 * math.log10(Gm), "S_min": r["S0"] / Gm,
                          "res_band/B_a": [x / Ba for x in o["res_band_Hz"]]})
    return o


if __name__ == "__main__":
    # consistency with benchmark.json (Q, V_p)
    kj = {s["design"]: s for s in json.loads((K / "data/benchmark.json").read_text())["rows"]}
    for r in ROWS:
        if r["benchmark"]:
            s = kj[r["benchmark"]]
            assert abs(s["V_p_mm3"] - r["Vp_mm3"]) / r["Vp_mm3"] < 1e-6, r["name"]
            if not r.get("inband"):
                assert all(abs(a - b) / b < 2e-3 for a, b in zip(sorted(s["Q_power_range"]), sorted(r["Q"]))), (r["name"], s["Q_power_range"])
            if "S0_bare" in s:   # benchmark.json in V/cm, here V/m
                assert abs(s["S0_bare"] * 100 - r["S0"]) / r["S0"] < 1e-3 and abs(s["S_enhancer"] * 100 - r["S"]) / r["S"] < 1e-3, r["name"]
    out = {"D": D, "B_a": BA, "B_a_general": BA_GENERAL, "rows": [calc(r) for r in ROWS]}
    # law: unit / limit check (numerical): G²_max·(V_p f0² B)/(D c³/(2π²)) = 1
    for o in out["rows"]:
        for e in o["matched"]:
            if e["valid"]:
                t = e["G_max"]**2 * (o["Vp_mm3"] * 1e-9) * o["f"]**2 * e["B_a_Hz"] / (D * c0**3 / (2 * math.pi**2))
                assert abs(t - 1) < 1e-12
    # example values of the law: V_p = (λ/10)³, B_a = 10 MHz
    out["example"] = [{"f_GHz": f / 1e9, "Vp/lam3": v, "B_a_MHz": Ba / 1e6, "G_max": math.sqrt(D * f / (2 * math.pi**2 * v * Ba)),
                     "G_max_dB": 10 * math.log10(D * f / (2 * math.pi**2 * v * Ba))}
                    for f in (1e9, 10e9) for v in (1e-4, 1e-3, 1e-2) for Ba in (1e6, 10e6)]
    (OUT / "sensitivity_band.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    def ar(v, shp="{:.3g}"):
        a, b = min(v), max(v)
        return shp.format(a) if abs(a - b) < 1e-9 * abs(b) else shp.format(a) + "–" + shp.format(b)
    md = ["| Design | f₀ (GHz) | V_p/λ³ | Q | S₀ → S (µV/m/√Hz) | Measured gain S₀/S | Allowed gain (same band) | % of bound | Margin (dB) | S_min (µV/m/√Hz) | Res. band (MHz) | G_max at B_a = 10 MHz | Homog. |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for o in out["rows"]:
        e10 = [e for e in o["matched"] if e["B_a_Hz"] == 10e6][0]
        md.append(f"| {o['name']} | {o['f']/1e9:.4g} | {o['Vp/lam3']:.2e} | {ar(o['Q'])} | {o['S0']*1e6:.4g} → {o['S']*1e6:.4g} | {o['G_measured (S0/S)']:.4g} | {ar(o['G_allowed'])} | "
                  f"{ar([100*x for x in o['ratio (G²FBW/bound)']], '{:.2g}')} | {ar(o['margin_dB (20 log G_allowed/G)'], '{:.1f}')} | {ar([1e6*x for x in o['S_min_V/m/rtHz']])} | "
                  f"{ar([x/1e6 for x in o['res_band_Hz']])} | {('%.3g' % e10['G_max']) if e10['valid'] else 'B_a ≪ f₀ fails'} | {'yes' if o['homog'] else 'no:' + o['note']} |")
    (OUT / "sensitivity_band_table.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
    for o in out["example"]:
        print(o)
