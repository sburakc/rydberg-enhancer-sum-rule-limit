#!/usr/bin/env python3
"""Produces the numbers of the design, sensitivity and Appendix A parts of the article (numbers_2.tex) and Tables I, III, IV and V from the json files (no number is typed by hand).

Inputs (data/, outputs of the analysis scripts):
  enhancer/analysis.json        analysis/enhancer_analysis.py (design, mesh levels, trend, runs with glass)
  enhancer/g2_summary.json      analysis/enhancer_summary.py (copper, fringe fit, plate family)
  enhancer/k4*_sweep.json, k4glass*_dc.json, k4_mesh2_pml_dc.json   src/fem_enhancer.py
  enhancer/sensitivity_band.json   analysis/sensitivity_band.py
  enhancer/appendix_a.json         analysis/appendix_a.py
  benchmark.json, fem/g2_coarse_dense_sweep.json, fem/analysis.json
Output (numbers/out/):
  numbers_2.tex, table_design.tex, table_definitions.tex, table_sensitivity.tex, table_appendix_a.tex
Usage: python numbers/make_numbers_2.py            (writes the files)
          generate() returns {file name: content}.
numbers_1.tex (numbers/make_numbers_1.py) is separate; the article reads both.
"""
import json, math, pathlib

K = pathlib.Path(__file__).resolve().parent.parent
S = K / "data/enhancer"
c0 = 299792458.0; mu0 = 4e-7 * math.pi; SIGMA_CU = 5.8e7
NUMBER_WORDS = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve",
             13: "thirteen", 14: "fourteen", 15: "fifteen"}


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def sb(x, d):
    """fixed decimals"""
    return f"{x:.{d}f}"


def an(x, n=3):
    """n significant digits; LaTeX scientific notation if needed"""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    if -3 <= e <= 4:
        return f"{x:.{max(n - 1 - e, 0)}f}"
    return f"{x / 10**e:.{n - 1}f}\\times10^{{{e}}}"


def sci(x, n=2):
    """n significant digits, always scientific notation (used in math mode)"""
    e = math.floor(math.log10(abs(x)))
    return f"{x / 10**e:.{n - 1}f}\\times10^{{{e}}}"


def receiver_band(B, Ba):
    """Full −3 dB width of the product of two Lorentzian power responses (widths B and B_a): (1 + Br²/B²)(1 + Br²/Ba²) = 2, numerical root by bisection."""
    lo, hi = 0.0, min(B, Ba)
    for _ in range(200):
        x = 0.5 * (lo + hi)
        if (1 + x * x / B**2) * (1 + x * x / Ba**2) < 2:
            lo = x
        else:
            hi = x
    return 0.5 * (lo + hi)


def generate():
    m = {}                                   # macro name -> value (order kept)
    A = read(S / "analysis.json"); O = read(S / "g2_summary.json")
    SEL = "k4_mesh2_pml_sweep.json"
    s = A[SEL]["choices"][0]; P = read(S / SEL)["params"]
    lam = s["lam0_mm"] * 1e-3
    # ---- IV: geometry (in units of λ0; from the run parameters)
    g, Lg, t, Rb, tw = (P[k] / lam for k in ("g", "Lg", "t", "Rb", "tw"))
    X = 2 * (Lg / 2 + 2 * Rb + tw); Y = 2 * (Rb + tw)
    m["desG"] = sb(g, 3); m["desGinv"] = str(round(1 / g)); m["desLg"] = sb(Lg, 3); m["desT"] = sb(t, 3); m["desRb"] = sb(Rb, 3)
    m["desWall"] = sb(tw, 3); m["desX"] = sb(X, 3); m["desY"] = sb(Y, 3); m["desVp"] = f"{s['V_p/lam0^3'] * 1e3:.2f}\\times10^{{-3}}"
    m["desLamMm"] = sb(s["lam0_mm"], 0); m["desNdof"] = str(round(A[SEL]["ndof"] / 1e3))
    # ---- IV: three routes
    ez = s["curve"]["+z"]; ex = s["curve"]["+x"]
    m["desQ"] = sb(s["Q"], 1); m["desFBW"] = sb(100 * ez["FBW"], 2); m["desD"] = sb(ez["D (receive pattern)"], 2)
    G = math.sqrt(ez["G2_peak"]); m["desGain"] = sb(G, 1); m["desGainDb"] = sb(20 * math.log10(G), 1)
    rho = s["rho_pole"]; xi = s["xi_energy (P·Rd/c removed)"]
    m["desRho"] = sb(rho, 3); m["desCurve"] = sb(ez["share_curve"], 3); m["desXi"] = sb(xi, 3)
    m["desRouteDiff"] = sb(100 * abs(ez["share_curve"] / rho - 1), 1); m["desUnif"] = sb(s["uniformity |<E>|^2/<|E|^2>"], 2)
    m["desPct"] = str(round(100 * rho)); m["desRemDb"] = sb(-10 * math.log10(rho), 1)
    m["desDside"] = sb(ex["D (receive pattern)"], 3); m["desCurveSide"] = sb(ex["share_curve"], 3); m["desDmax"] = sb(s["D_max (sampled directions)"], 2)
    # ---- IV: checks (mesh levels, PML, reciprocity)
    MESHES = ["k4_2h_Rb3.0_Lg24_t60_sweep.json", "k4_mesh2_sweep.json", "k4_mesh3_sweep.json"]
    rr = [A[a]["choices"][0]["rho_pole"] for a in MESHES]
    m["desNdofOne"] = str(round(A[MESHES[0]]["ndof"] / 1e3)); m["desNdofThree"] = str(round(A[MESHES[2]]["ndof"] / 1e3))
    m["desMeshDiff"] = sb(100 * (max(rr) - min(rr)) / rr[-1], 1)
    dir_ = read(S / "k4_mesh2_pml_dir.json"); m["desDirCount"] = str(len(dir_["dirs"]))
    m["desRecip"] = sb(s["reciprocity S_receive/S_transmit"], 4)
    m["desRecipOld"] = sb(A[MESHES[2]]["choices"][0]["reciprocity S_receive/S_transmit"], 3)
    m["desPmlDiff"] = sb(100 * abs(rho / A[MESHES[1]]["choices"][0]["rho_pole"] - 1), 2)
    empty = {k: o for k, o in A.items() if not k.startswith("k4glass")}
    m["desPairCount"] = str(sum(len(o["choices"]) for o in empty.values()))
    m["desMax"] = sb(max(x["rho_pole"] for o in empty.values() for x in o["choices"]), 3)
    # ---- IV: copper (perturbation; δ at the λ0 of the run)
    Lam = s["Lambda_m (Q_loss = Lambda/delta)"]; w0 = 2 * math.pi * s["f0_GHz"] * 1e9
    delta = math.sqrt(2 / (w0 * mu0 * SIGMA_CU)); Qk = Lam / delta; eta = 1 / (1 + s["Q"] / Qk)
    m["desLambda"] = sb(s["Lambda/lam0"], 4); m["desQCu"] = str(int(round(Qk, -1))); m["desEtaCu"] = sb(eta, 3); m["desRhoCu"] = sb(eta * rho, 3)
    # ---- IV: fringe (fit) and trend
    sy = O["fringe_law"]; m["fringeA"] = sb(sy["a (g/Lg)"], 2); m["fringeB"] = sb(sy["b (g/t)"], 2); m["fringeNwords"] = NUMBER_WORDS[sy["n"]]
    m["fringeRes"] = sb(sy["en_large_residual"], 3)
    eg = sorted([(A[k]["choices"][0]["g/lam0"], A[k]["choices"][0]["rho_pole"], k) for k in A
                 if "_Lg20_t60" in k and A[k]["family"] == "keyhole"])
    m["egGLo"] = sb(eg[0][0], 3); m["egRhoLo"] = sb(eg[0][1], 3); m["egGHi"] = sb(eg[-1][0], 3); m["egRhoHi"] = sb(eg[-1][1], 3)
    m["egEtaLo"] = sb(next(v["eta_Cu"] for v in O["keyhole"] if v["file"] == eg[0][2]), 2)
    plates = [v for v in O["plate"] if v["file"].startswith("b2f_")]; best = max(plates, key=lambda v: v["rho"])
    dl = [float(x) for x in best["slices"].split(",")]
    m["plateRho"] = sb(best["rho"], 3); m["plateSlices"] = str(round(100 * (1 - dl[best["k"]])))
    # ---- IV: glass (pre-registered predictions)
    er = None; glass = {}
    HAVEGLASS = all(f"{name}_sweep.json" in A and (S / f"{name}_dc.json").exists() for name in ("k4glass1", "k4glass2"))
    for name, et in ((("k4glass1", "A"), ("k4glass2", "B")) if HAVEGLASS else ()):
        o = A[f"{name}_sweep.json"]["choices"][0]; pp = read(S / f"{name}_sweep.json"); dc = read(S / f"{name}_dc.json"); par = pp["params"]
        er = par["er"]; tg = par["glass"]; dv = par["g"] - 2 * tg
        L0f = 1 / (1 + er * dv / (2 * tg)); L0 = dc["L0"]
        e = o["curve"]["+z"]
        glass[et] = dict(o=o, L0=L0, L0f=L0f, e=e, ndof=A[f"{name}_sweep.json"]["ndof"], fo=o["f0_GHz"] / s["f0_GHz"], tgg=tg / par["g"])
        m[f"glassRho{et}"] = sb(o["rho_pole"], 3); m[f"glassCurve{et}"] = sb(e["share_curve"], 3)
        m[f"glassXi{et}"] = sb(o["xi_energy (P·Rd/c removed)"], 3); m[f"glassRatio{et}"] = sb(o["rho_pole"] / (1 - L0), 2)
        m[f"glassQ{et}"] = str(round(o["Q"])); m[f"glassD{et}"] = sb(e["D (receive pattern)"], 2)
        m[f"glassRecip{et}"] = sb(o["reciprocity S_receive/S_transmit"], 4); m[f"glassFshift{et}"] = str(round(100 * (1 - glass[et]["fo"])))
        # electric energy share in the holes: sweep point nearest to f0
        nk = min(pp["points"], key=lambda n: abs(n["f_Hz"] - o["f0_GHz"] * 1e9))
        glass[et]["hole"] = nk["transmit"][0]["W_e_hole"] / nk["transmit"][0]["W_e"]
        # glass loss (perturbation): f_g = electric energy share in the glass = 2 W_e,glass / W_dep,
        # W_dep = W_e + W_m − P·Rd/c (the energy of the radiated wave in the computational sphere is removed; the same correction as ξ of the analysis).
        # 1/Q_d = f_g tanδ, η_d = 1/(1 + f_g tanδ Q). Check: Q = ω W_dep / P agrees with the Q of the pole fit within 1 %.
        gn = nk["transmit"][0]; Wdep = gn["W_e"] + gn["W_m"] - gn["P_port (I=Aport)"] * par["Rd"] / c0
        fg = 2 * gn["W_e_glass"] / Wdep; wc = 2 * math.pi * o["f0_GHz"] * 1e9
        assert abs(wc * Wdep / gn["P_port (I=Aport)"] / o["Q"] - 1) < 0.01, (name, wc * Wdep / gn["P_port (I=Aport)"], o["Q"])
        assert abs(fg / (gn["W_e_glass"] / gn["W_e"]) - 1) < 0.03          # difference from the raw share < 3 %
        QkC = o["Lambda_m (Q_loss = Lambda/delta)"] / math.sqrt(2 / (wc * mu0 * SIGMA_CU))
        ETA_D = 0.99
        m[f"glassFg{et}"] = sb(fg, 2); m[f"glassTan{et}"] = sci((1 / ETA_D - 1) / (fg * o["Q"])); m[f"glassTanCu{et}"] = sci(1 / (fg * QkC))
        m["glassEtaTarget"] = sb(ETA_D, 2)
    if HAVEGLASS:
        m["glassEr"] = sb(er, 1); m["glassTg"] = sb(glass["A"]["tgg"], 1); m["glassWallShare"] = str(round(200 * glass["A"]["tgg"]))
        m["glassLzero"] = sb(glass["A"]["L0f"], 3); m["glassLzeroFem"] = sb(glass["A"]["L0"], 3); m["glassCeiling"] = sb(1 - glass["A"]["L0"], 3)
        pcts = sorted(round(100 * glass[e]["o"]["rho_pole"]) for e in "AB"); m["glassPctLo"] = str(pcts[0]); m["glassPctHi"] = str(pcts[1])
        m["glassHoleShare"] = sb(100 * glass["A"]["hole"], 1)
        MESHG = "k4glass1_mesh_sweep.json"
        if MESHG in A:
            oa = A[MESHG]["choices"][0]; ra = glass["A"]["o"]["rho_pole"]
            m["glassNdofMesh"] = str(round(A[MESHG]["ndof"] / 1e3)); m["glassMeshDiff"] = sb(100 * abs(oa["rho_pole"] / ra - 1), 2)
        else:
            m["glassNdofMesh"] = "\\textbf{??}"; m["glassMeshDiff"] = "\\textbf{??}"
    else:                                    # before the runs with glass are finished: placeholder
        for k_ in ("glassQA glassDA glassQB glassDB glassRhoA glassCurveA glassXiA glassRatioA glassRecipA glassFshiftA glassRhoB glassCurveB glassXiB glassRatioB glassRecipB glassFshiftB glassEr glassTg "
                   "glassWallShare glassLzero glassLzeroFem glassCeiling glassPctLo glassPctHi glassHoleShare glassNdofMesh glassMeshDiff "
                   "glassFgA glassFgB glassTanA glassTanB glassTanCuA glassTanCuB glassEtaTarget").split():
            m[k_] = "\\textbf{??}"
    dcb = read(S / "k4_mesh2_pml_dc.json")
    # ---- III: split-ring sizes (in units of λ0) and Appendix A summaries
    pf = read(K / "data/fem/g2_coarse_dense_sweep.json")["params"]
    lf = c0 / (read(K / "data/benchmark.json")["fem"]["g2_coarse_dense_sweep.json"]["f0_GHz"] * 1e9)
    for name, k_ in (("srRi", "Ri"), ("srRo", "Ro"), ("srT", "t"), ("srG", "g"), ("srRd", "Rd"), ("srRp", "Rp")):
        m[name] = sb(pf[k_] / lf, 3 if pf[k_] / lf < 0.2 else 2)
    E = read(S / "appendix_a.json")
    m["appASphere"] = sb(E["A_sphere"]["N_final (with tail)"], 6); m["appATem"] = sb(E["B_TEM_glass"]["N_final (Richardson)"], 6)
    m["appATemLorentz"] = sb(E["C_TEM_Lorentz_glass"]["N_final (Richardson)"], 6)
    half = [E[k]["length/lambda @ %50,%90,%99"] for k in ("A_sphere", "B_TEM_glass", "C_TEM_Lorentz_glass")]
    m["appAHalfLo"] = sb(min(y[0] for y in half), 2); m["appAHalfHi"] = sb(max(y[0] for y in half), 2)
    m["appANinetyLo"] = sb(min(y[1] for y in half), 1); m["appANinetyHi"] = sb(max(y[1] for y in half), 1)
    m["appAEr"] = "4.6"; m["appAGlassLen"] = "0.25"       # constants of analysis/appendix_a.py (checked by assert below)
    source = (K / "analysis/appendix_a.py").read_text(); assert "4.6" in source and "0.25" in source
    extra = [r for r in E["table"] if r["no"] not in ("A", "B")]
    m["appATestWords"] = NUMBER_WORDS[len({r["no"] for r in extra})]
    lossless = [abs(r["calc/pred"] - 1) for r in E["table"] if r["calc/pred"] is not None and "Lossy" not in r["test"]]
    exponent = math.ceil(math.log10(max(lossless))); m["appATolerance"] = f"$10^{{{exponent}}}$"
    rms = next(r for r in E["table"] if r["no"] == "9"); m["appARmsDiam"] = sb(rms["calc"] / math.pi, 2)
    # ---- V: numbers of new sentences
    bench = read(K / "data/benchmark.json")["rows"]
    wang = [x for r in bench if r["design"].startswith("Wang") for x in r["ratio_%_range"]]
    m["wangRatioLo"] = an(min(wang), 2); m["wangRatioHi"] = an(max(wang), 2)
    opp = [max(r["ratio_%_range"]) for r in bench if r["design"].startswith(("Holloway", "Sandidge waveguide cavity 10", "Wu PPR", "Wu TSR", "Wang"))]
    m["desFactor"] = sb(100 * rho / max(opp), 1)
    m["holSimG"] = an(next(r["G"] for r in bench if r["design"] == "Holloway SRR (HFSS)"), 3)
    # ---- VI: law and sensitivity
    Dj = read(S / "sensitivity_band.json")
    examples = {(o["f_GHz"], o["Vp/lam3"], o["B_a_MHz"]): o["G_max"] for o in Dj["example"]}
    m["lawBa"] = "10"; m["lawGone"] = str(round(examples[(1.0, 0.001, 10.0)])); m["lawGten"] = str(round(examples[(10.0, 0.001, 10.0)]))
    ba = {b["source"].split()[0]: b["B_a_Hz"] / 1e6 for b in Dj["B_a"]}
    # ---- VI: receiver band (product of two Lorentzians). The closed form is checked with a numerical root.
    for r_ in (0.05, 0.2, 0.5, 0.6436, 0.8, 0.95, 0.999):
        Breq = math.sqrt((1 + r_ * r_) / (1 - r_ * r_))                 # B/B_r; B_a = B_r/r
        assert abs(receiver_band(Breq, 1 / r_) - 1) < 1e-12, r_
    matched = math.sqrt(math.sqrt(2) - 1); assert abs(receiver_band(1.0, 1.0) - matched) < 1e-12
    assert abs(math.sqrt((1 - matched**2) / (1 + matched**2)) - matched) < 1e-12     # in the matched design the product G²·B_r has the same fraction
    m["matchedRatio"] = sb(matched, 3); m["matchedBrTen"] = sb(matched * float(m["lawBa"]), 1)
    ry = 0.5; m["halfBfactor"] = sb(math.sqrt((1 + ry**2) / (1 - ry**2)), 2)
    m["halfDb"] = sb(-5 * math.log10((1 - ry**2) / (1 + ry**2)), 1)
    m["baTalashila"] = sb(ba["talashila2026"], 2); m["baGao"] = sb(ba["gao2026awpl"], 2); m["baManchaiah"] = sb(ba["manchaiah2026"], 0)
    m["baTang"] = sb(ba["tang2026"], 0); m["baLo"] = m["baTalashila"]; m["baHi"] = m["baTang"]
    m["baSideBandDb"] = sb(10 * math.log10(2) / 2, 1)
    R = {r["name"].split(" (")[0]: r for r in Dj["rows"]}
    ghz = [x / 1e6 for r in Dj["rows"] if r["f"] > 1e9 and r["benchmark"] is not None for x in r["res_band_Hz"]]
    hf = [x / 1e3 for r in Dj["rows"] if r["f"] < 1e8 for x in r["res_band_Hz"]]
    m["resGhzLo"] = str(round(min(ghz))); m["resGhzHi"] = str(round(max(ghz))); m["resHfLo"] = str(round(min(hf))); m["resHfHi"] = str(round(max(hf)))
    h = R["Split ring"]
    m["holGain"] = str(round(h["G_measured (S0/S)"])); m["holAllowed"] = str(round(h["G_allowed"][0]))
    m["holRatio"] = str(round(100 * h["ratio (G²FBW/bound)"][0])); m["holShare"] = sb(h["margin_dB (20 log G_allowed/G)"][0], 1)
    m["holSmin"] = sb(h["S_min_V/m/rtHz"][0] * 1e6, 1); m["holS"] = sb(h["S"] * 1e6, 1); m["holBand"] = sb(h["res_band_Hz"][0] / 1e6, 1)
    e10 = next(e for e in h["matched"] if abs(e["B_a_Hz"] - 10e6) < 1)
    m["holGmaxTen"] = str(round(e10["G_max"])); m["holSminTen"] = sb(e10["S_min"] * 1e6, 1)
    m["holBandShare"] = sb(20 * math.log10(e10["G_max"] / h["G_allowed"][0]), 1)
    sa = next(r for r in Dj["rows"] if r["name"].startswith("Waveguide cavity"))
    m["sandGain"] = sb(sa["G_measured (S0/S)"], 1); m["sandQmin"] = str(math.ceil(sa["G_measured (S0/S)"] ** 2 / sa["N_V"]))
    table_sens = [r for r in Dj["rows"] if not r["name"].startswith("Waveguide cavity")]
    m["sensGaoNo"] = str(1 + next(i for i, r in enumerate(table_sens) if r["name"].startswith("Cascaded")))
    m["butterDb"] = sb(10 * math.log10(math.pi / 2), 2)      # II-D: Butterworth n → ∞, π/2
    m["geoFig"] = "fig1_geometry.pdf"      # geometry figure version: d1 or d2

    output = {"numbers_2.tex": "%% Generated by numbers/make_numbers_2.py; do not edit by hand.\n"
             + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in m.items())}

    # ---- Table: design check
    def row(name, ndof, fo, Q, L0, r, e, x, ks):
        return f"{name} & ${round(ndof / 1e3)}$ & ${sb(fo, 4)}$ & ${sb(Q, 1)}$ & {L0} & ${sb(r, 4)}$ & ${sb(e, 4)}$ & ${sb(x, 4)}$ & ${sb(ks, 4)}$ \\\\"
    body = []
    for i, a in enumerate(MESHES):
        o = A[a]["choices"][0]
        body.append(row(f"Vacuum, mesh level {i + 1}$^\\dagger$", A[a]["ndof"], o["f0_GHz"] / s["f0_GHz"], o["Q"], "--", o["rho_pole"],
                         o["curve"]["+z"]["share_curve"], o["xi_energy (P·Rd/c removed)"], o["reciprocity S_receive/S_transmit"]))
    body.append(row("Vacuum, mesh level 2 (selected)", A[SEL]["ndof"], 1.0, s["Q"], f"${sb(dcb['L0'], 4)}$", rho, ez["share_curve"], xi,
                     s["reciprocity S_receive/S_transmit"]))
    for et, name in ((("A", "Glass plates on the slot faces"), ("B", "Closed glass cell in the slot")) if HAVEGLASS else ()):
        c = glass[et]; o = c["o"]
        body.append(row(name, c["ndof"], c["fo"], o["Q"], f"${sb(c['L0'], 4)}$", o["rho_pole"], c["e"]["share_curve"],
                         o["xi_energy (P·Rd/c removed)"], o["reciprocity S_receive/S_transmit"]))
    if HAVEGLASS and "k4glass1_mesh_sweep.json" in A:
        oa = A["k4glass1_mesh_sweep.json"]["choices"][0]
        body.insert(5, f"Glass plates, finer mesh & ${round(A['k4glass1_mesh_sweep.json']['ndof'] / 1e3)}$ & ${sb(oa['f0_GHz'] / s['f0_GHz'], 4)}$ & "
                      f"${sb(oa['Q'], 1)}$ & -- & ${sb(oa['rho_pole'], 4)}$ & -- & ${sb(oa['xi_energy (P·Rd/c removed)'], 4)}$ & -- \\\\")
    output["table_design.tex"] = "\n".join(body) + "\n"

    # ---- Table: row definitions (text; numbers from benchmark.json). Same order as table_margin.tex.
    def vp(name):
        return an(next(r["V_p_mm3"] for r in bench if r["design"].startswith(name)), 3)
    wuD = [next(r["D"] for r in bench if r["design"].startswith(a)) for a in ("Wu PPR", "Wu TSR")]
    tan = [
        ("1", "Simulated field in the gap over the incident field", "Volume between the plates", "Plane wave, $D=1.5$"),
        ("2", "Field measured by the atoms over the incident field", "Volume between the plates", "Horn antenna, $D=1.5$"),
        ("3", "Simulated field, referred to an ideal antenna with a gain of 3/2", "Cell", "Waveguide port, $D=1.5$"),
        ("4", "Simulated peak field at the open end times $2/\\pi$", "Gap volume, assumed", f"Plane wave, $D={sb(wuD[0], 2)}$"),
        ("5", "Simulated peak field at the open end times $2/\\pi$", "Gap volume, assumed", f"Plane wave, $D={sb(wuD[1], 2)}$"),
        ("6, 7", "Measured gain, smallest value in the half-power band", "Cell", "Plane wave, $D=1.5$"),
        ("8", "Measured ratio of the sensitivities, $S_0/S$", "Cell", "Antenna, $D$ unreported"),
        ("9", "Measured gain, smallest value in the half-power band", "Cell", "Horn antenna and waveguide aperture, $D$ unreported"),
        ("10", "Measured enhancement", "Cell", "Parallel-plate waveguide"),
        ("11", "Measured enhancement", "Smallest volume that encloses the feed", "Plane wave, $D=1.5$"),
        ("12", "Simulated enhancement, read from the published curve", "Cell", "Plane wave, $D=1.5$"),
        ("13", "Measured enhancement", "Optical interaction region", "Whip antenna"),
        ("14", "Measured ratio of the sensitivities, $S_0/S$", "Cell", "Monopole antenna"),
    ]
    output["table_definitions.tex"] = "\n".join(f"{a} & {b} & {c} & {d} \\\\" for a, b, c, d in tan) + "\n"

    # ---- Table: sensitivity (no Sandidge row)
    def ar(lo, hi, f):
        a, b = f(lo), f(hi)
        if a == b:
            return a
        if "times" in a and "times" in b and a.split("\\times")[1] == b.split("\\times")[1]:      # common exponent: (a–b)×10^e
            return f"({a.split(chr(92) + 'times')[0]}\\text{{--}}{b.split(chr(92) + 'times')[0]})\\times{a.split(chr(92) + 'times')[1]}"
        return f"{a}\\text{{--}}{b}"
    CITE = {"Split ring": "holloway2022", "Fabry-Perot cavity": "wu2025fp", "Cascaded cavity": "gao2026awpl", "PCB tunable": "yang2024",
            "Square spiral": "zhou2025", "Multilayer split ring": "wan2026"}
    body = []
    for i, r in enumerate(table_sens):
        name = r["name"].split(" (")[0]; names = name.replace("Fabry-Perot", "Fabry--P\\'erot")
        gi = sorted(r["G_allowed"]); examples_ = sorted(100 * x for x in r["ratio (G²FBW/bound)"]); sm = sorted(x * 1e6 for x in r["S_min_V/m/rtHz"])
        bn = sorted(x / 1e6 for x in r["res_band_Hz"])
        # in-band row (Gao): the allowed gain bounds the in-band MINIMUM gain; the measured S0/S is a single-frequency value → no ratio and no S_min
        ratio_h = "--" if r.get("inband") else f"${ar(examples_[0], examples_[1], lambda x: an(x, 2))}$"
        smin_h = "--" if r.get("inband") else f"${ar(sm[0], sm[1], lambda x: an(x, 2))}$"
        body.append(f"{i + 1}.\\ {names}~\\cite{{{CITE[name]}}} & ${an(r['f'] / 1e9, 3)}$ & ${an(r['S0'] * 1e6, 3)}\\to{an(r['S'] * 1e6, 3)}$ & "
                   f"${an(r['G_measured (S0/S)'], 3)}$ & ${ar(gi[0], gi[1], lambda x: an(x, 3))}$ & {ratio_h} & "
                   f"{smin_h} & ${ar(bn[0], bn[1], lambda x: an(x, 3))}$ \\\\")
    output["table_sensitivity.tex"] = "\n".join(body) + "\n"

    # ---- Table: Appendix A tests
    CONV = {"Eq. (13)": "\\eqref{eq:bound}", "Eqs. (12), (14) hold": "\\eqref{eq:sum} and \\eqref{eq:band} hold", "eps_r": "$\\varepsilon_r$",
           "eps ": "$\\varepsilon_r$ ", "eta = ": "$\\eta_{\\mathrm{rad}}=$ ", "= eta": "$=\\eta_{\\mathrm{rad}}$", "gamma": "$\\gamma$",
           "V_p": "$V_p$", "L0": "$L_0$", "r2 = ": "$r_2=$ ", " b": " $b$", "k b": "$kb$", "1/eps": "$1/\\varepsilon_r$", " x ": " $\\times$ ",
           "n = ": "$n=$ "}

    def conv(x):
        x = x.replace("k b = ", "$kb=$ ").replace("1/eps", "$1/\\varepsilon_r$")
        for a in ("Eq. (13)", "Eqs. (12), (14) hold", "eps_r", "eps ", "eta = ", "= eta", "gamma", "V_p", "L0", "r2 = ", " x ", "n = "):
            x = x.replace(a, CONV[a])
        return x.replace("1.25 b", "$1.25b$").replace("1.5 b", "$1.5b$").replace("bound tightens", "limit tightens")
    body = []
    for r in E["table"]:
        pred_txt = "--" if r["pred"] is None else f"${sb(r['pred'], 6)}$"
        body.append(f"{r['no']} & {conv(r['test'])} & {pred_txt} & ${sb(r['calc'], 6)}$ & {conv(r['verdict'])} \\\\")
    output["table_appendix_a.tex"] = "\n".join(body) + "\n"
    return output, m


if __name__ == "__main__":
    output, m = generate()
    for name, inner in output.items():
        (K / "numbers" / "out").mkdir(parents=True, exist_ok=True)
        (K / "numbers" / "out" / name).write_text(inner)
    print(f"written: {', '.join(output)} ({len(m)} macros)")
