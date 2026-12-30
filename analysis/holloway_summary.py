#!/usr/bin/env python3
"""Summary for the split ring of Holloway 2022: published curve (digitized) against the FEM model; shares of rows 1 and 2 of Table IV with different definitions.
Input: data/symmetric/analysis.json (symmetric_analysis.py), hol_*_dir.json, holloway2022_fig2a.json, hol_only_cell_sweep.json.
Definition of the share (Eq. (13) of the article): G²·FBW / [D λ³/(2π² V_p)]. Output: results/symmetric/holloway_summary.json and a printed table."""
import json, math, pathlib
K = pathlib.Path(__file__).resolve().parent.parent / "data" / "symmetric"
R_OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric"; R_OUT.mkdir(parents=True, exist_ok=True)
c0 = 299792458.0
A = json.load(open(K / "analysis.json")); S2 = json.load(open(K / "holloway2022_fig2a.json"))
def bound(f_Hz, Vp_mm3, D): lam = c0 / f_Hz * 1e3; return D * lam**3 / (2 * math.pi**2 * Vp_mm3)
VK = 12 * 12 * 10.03; out = {"V_box_mm3": VK}
# --- published rows (digitized curve + inset)
num, mea = S2["Numerical (black)"], S2["Measured (red)"]
src = {}
for name, G, Q, f in (("row 1 with G 130 and Q √3·135 = 233.8", 130.0, math.sqrt(3) * 135, 1.307e9), ("row 1 with G 130 and Q 135", 130.0, 135.0, 1.307e9),
                    ("row 1 digitized (G, Q_0.707)", num["G = E_peak/0.2"], num["f0/width_0.707 (Q_power)"], num["f_peak_GHz"] * 1e9),
                    ("row 2 with G 100 and Q √3·32 = 55.4", 100.0, math.sqrt(3) * 32, 1.309e9),
                    ("row 2 digitized (G, Q_0.707)", mea["G = E_peak/0.2"], mea["f0/width_0.707 (Q_power)"], mea["f_peak_GHz"] * 1e9)):
    src[name] = {"G": G, "Q": Q, "G/Q": G / Q, "share_% (V 1444, D 1.5)": 100 * G * G / Q / bound(f, VK, 1.5), "share_% (V vapor 607.7, D 1.5)": 100 * G * G / Q / bound(f, 607.69, 1.5)}
out["source"] = src
# --- FEM
fem = {}
for name in ("hol_empty", "hol_cell", "hol_cell_fine", "hol_cell_tand", "hol_cell_cu", "hol_empty_fine"):
    if name + "_sweep.json" not in A: continue
    s = A[name + "_sweep.json"]["ports"][0]; k = s["pole1"]["poles"][0]; f0 = k["f0_GHz"] * 1e9; Vp = s["V_p_mm3"]
    direction = None
    for y in (name, name.replace("_tand", "").replace("_cu", "")):
        p = K / f"{y}_dir.json"
        if p.exists(): direction = json.load(open(p))["freqs"][0]; break
    o = {"f0_GHz": k["f0_GHz"], "Q": k["Q"], "rho_pole (V_p port)": k["rho"], "xi_energy": s["energy"]["xi (P·Rd/c removed)"], "V_p_mm3": Vp, "f_g": s["energy"]["f_g (energy share of the glass)"],
         "Lambda_mm": s["energy"]["Lambda_m"] * 1e3, "ndof": A[name + "_sweep.json"]["ndof"]}
    if direction: o["reciprocity"] = direction["ratio_recv_transmit"][0]; o["D"] = {q: v[0] for q, v in direction["D_canonical"].items()}
    for yn, a in s.get("recv", {}).items():
        if "G_peak" not in a: continue
        FBW = a["FBW"]; ft = a["f_peak_GHz"] * 1e9
        r = {"G_port_avg": a["G_peak"], "G_center": a.get("E_center_peak"), "G_axis": a.get("E_axis_avg_peak"), "G_box_avg": a.get("E_box_avg_peak"), "FBW": FBW, "Q_curve": 1 / FBW,
             "G_port/Q": a["G_peak"] * FBW, "G_axis/Q": a.get("E_axis_avg_peak", float("nan")) * FBW,
             "share_% (V_p port, D 1.5)": 100 * a["G_peak"]**2 * FBW / bound(ft, Vp, 1.5)}
        if direction: r["share_% (V_p port, actual D)"] = 100 * a["G_peak"]**2 * FBW / bound(ft, Vp, direction["D_canonical"][yn][0])
        if a.get("E_box_avg_peak"):
            r["share_% (V 1444, G box average, D 1.5)"] = 100 * a["E_box_avg_peak"]**2 * FBW / bound(ft, VK, 1.5)
            r["share_% (V 1444, G center, D 1.5)"] = 100 * a["E_center_peak"]**2 * FBW / bound(ft, VK, 1.5)
            r["share_% (V 1444, G axis, D 1.5)"] = 100 * a["E_axis_avg_peak"]**2 * FBW / bound(ft, VK, 1.5)
        o["receive " + yn] = r
    fem[name] = o
out["fem"] = fem
# --- factor of the bare cell and conversion of the measured row to a plane wave
yh = json.load(open(K / "hol_only_cell_sweep.json"))["points"]
F = {f"{n['f_Hz']/1e9:.4f} GHz": {"vapor_avg": math.sqrt(n["recv"]["+x"]["G2"][0]), "center": n["recv"]["+x"]["E_center"], "axis": n["recv"]["+x"]["E_axis_avg"]} for n in yh}
out["bare_cell F = E_cell/E_incident"] = F
Fe = yh[0]["recv"]["+x"]["E_axis_avg"]; Gm = mea["G = E_peak/0.2"]; Qm = mea["f0/width_0.707 (Q_power)"]
out["meas_to_plane_wave"] = {"F_axis": Fe, "G_meas·F (digitized)": Gm * Fe, "G 100·F": 100 * Fe, "share_% (G 100·F, Q 55.4, V 1444, D 1.5)": 100 * (100 * Fe)**2 / (math.sqrt(3) * 32) / bound(1.309e9, VK, 1.5),
                               "share_% (digitized G·F, Q_0.707, V 1444, D 1.5)": 100 * (Gm * Fe)**2 / Qm / bound(1.309e9, VK, 1.5), "(G·F)/Q": Gm * Fe / Qm}
json.dump(out, open(R_OUT / "holloway_summary.json", "w"), indent=1, ensure_ascii=False)
print("SOURCE"); [print(f"  {k:55s} G {v['G']:7.2f} Q {v['Q']:7.2f} G/Q {v['G/Q']:.3f} share(V1444) {v['share_% (V 1444, D 1.5)']:.2f} %  share(vapor) {v['share_% (V vapor 607.7, D 1.5)']:.2f} %") for k, v in src.items()]
print("FEM")
for name, o in fem.items():
    print(f"  {name:14s} ndof {o['ndof']} f0 {o['f0_GHz']:.5f} Q {o['Q']:.2f} ρ {o['rho_pole (V_p port)']:.4f} ξ {o['xi_energy']:.4f} V_p {o['V_p_mm3']:.1f} f_g {o['f_g']:.4f} Λ {o['Lambda_mm']:.3f} mm recip {o.get('reciprocity', float('nan')):.5f}")
    for yn in ("+x", "-x"):
        r = o.get("receive " + yn)
        if r: print(f"      {yn}: G port {r['G_port_avg']:.2f} center {r['G_center']:.2f} axis {r['G_axis']:.2f} box {r['G_box_avg']:.2f} | Q_curve {r['Q_curve']:.2f} G_port/Q {r['G_port/Q']:.4f} G_axis/Q {r['G_axis/Q']:.4f} | share: port D1.5 {r['share_% (V_p port, D 1.5)']:.2f} %, port actual D {r.get('share_% (V_p port, actual D)', float('nan')):.2f} %, V1444 box {r.get('share_% (V 1444, G box average, D 1.5)', float('nan')):.2f} %, center {r.get('share_% (V 1444, G center, D 1.5)', float('nan')):.2f} %, axis {r.get('share_% (V 1444, G axis, D 1.5)', float('nan')):.2f} %")
print("BARE CELL", F); print("MEASUREMENT -> plane wave", out["meas_to_plane_wave"])
