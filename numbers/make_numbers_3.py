#!/usr/bin/env python3
"""Produces the numbers of the noise-temperature, loss, example and two-resonator parts of the article (numbers_3.tex) and the final Tables I, II, III, IV and VI (no number is typed by hand).
Run after make_numbers_1.py and make_numbers_2.py.
Input: data/benchmark.json, numbers/out/table_margin.json, data/symmetric/{holloway_summary,two_resonator_summary,loss_summary}.json, data/{beam_field,beam_depolarization,noise_and_band_checks,run_count}.json
Values read in the literature are given in the code with the page of the source.
Output: numbers/out/numbers_3.tex, numbers_3.json, table1_noise.tex, table2_design.tex, table3_loss.tex, table4_benchmark.tex, table6_definitions.tex"""
import json, math, pathlib, re
H = pathlib.Path(__file__).resolve().parent; T = H/'out'; K = H.parent
R = K/'data/symmetric'
e0, kB, c, eta0, h = 8.8541878188e-12, 1.380649e-23, 299792458.0, 376.7303134118051, 6.62607015e-34
m = {}; V = {}
def an(x, n=3):
    e = math.floor(math.log10(abs(x)) + 1e-12)
    if -3 <= e <= 3: return f"{x:.{max(n-1-e,0)}f}"
    return f"{x/10**e:.{n-1}f}\\times10^{{{e}}}"
pct_text = lambda x: f"{x:.0f}" if x >= 10 else an(x, 2)
# ---- benchmark rows: only rows 1 and 2 change
hol = json.loads((R/'holloway_summary.json').read_text())
Fc = hol['bare_cell F = E_cell/E_incident']['1.3070 GHz']['axis']                    # field on the axis of the glass cell / incident field
share = lambda G, Q, f, Vmm, D=1.5: G**2/Q/(D*(c/f*1e3)**3/(2*math.pi**2*Vmm))
p1 = share(130, 135, 1.307e9, 1444.32); G2 = 100*Fc; Q2 = math.sqrt(3)*32; p2 = share(G2, Q2, 1.309e9, 1444.32)
db = lambda p: -10*math.log10(p)
m['holSimQ'] = '135'; m['holSimShare'] = pct_text(100*p1); m['holMeasG'] = f"{G2:.0f}"; m['holMeasQ'] = f"{Q2:.0f}"; m['holMeasShare'] = pct_text(100*p2)
m['holCell'] = f"{Fc:.2f}"; fe = hol['fem']['hol_cell']
m['holFemShare'] = f"{fe['receive +x']['share_% (V 1444, G box average, D 1.5)']:.0f}"
m['holFemQ'] = f"{fe['Q']:.0f}"; m['holFemG'] = f"{fe['receive +x']['G_center']:.0f}"
m['holFemCu'] = f"{hol['fem']['hol_cell_cu']['receive +x']['share_% (V 1444, G box average, D 1.5)']:.0f}"
L = (T/'base/table_margin.tex').read_text().splitlines()
assert '$130$ & $234$' in L[0] and '$100$ & $55.4$' in L[1]
L[0] = f"1.\\ Split ring~\\cite{{holloway2022}} & S & $1.31$ & $130$ & $135$ & $1444$ & L & ${pct_text(100*p1)}$ & $+{db(p1):.1f}$ \\\\"
L[1] = f"2.\\ Split ring~\\cite{{holloway2022}} & M & $1.31$ & ${G2:.1f}$ & ${Q2:.1f}$ & $1444$ & L & ${pct_text(100*p2)}$ & $+{db(p2):.1f}$ \\\\"
(T/'table4_benchmark.tex').write_text('\n'.join(L)+'\n')
TN = (T/'base/table_definitions.tex').read_text().splitlines()
assert TN[1].startswith('2 &')
TN[1] = f"2 & Field in the cell with the ring over that without it, times the computed factor ${Fc:.2f}$ of the bare cell & Volume between the plates & Horn antenna, $D=1.5$ \\\\"
(T/'table6_definitions.tex').write_text('\n'.join(TN)+'\n')
tp = json.loads((K/'data/table_margin.json').read_text()); s = tp['rows']
s[0].update(lo=100*p1, hi=100*p1); s[1].update(lo=100*p2, hi=100*p2); V['benchmark'] = tp
kk = [x for x in s if x['group'] == 'K']
m['ghzRatioLoY'] = pct_text(min(x['lo'] for x in kk)); m['ghzRatioHiY'] = pct_text(max(x['hi'] for x in kk))
m['ghzDbLoY'] = f"{db(max(x['hi'] for x in kk)/100):.1f}"; m['ghzDbHiY'] = f"{db(min(x['lo'] for x in kk)/100):.0f}"
# ---- noise temperature
Tfl = lambda S0g, Vmm, B: math.pi*e0*(S0g**2/2)*Vmm*1e-9*B/(2*kB)                        # S0g: amplitude (V/m/rtHz)
Ta = lambda Sg, f, D=1.5: (Sg**2/2)*D*(c/f)**2/(4*math.pi*eta0*kB)
two = lambda x: f"{float(f'{x:.2g}'):.0f}" if x >= 10 else an(x, 2)
G2FBW = {('holloway2022', 'M'): G2**2/Q2, ('sandidge2024', 'S'): 23.8**2/(1/(1/2657+1/1690))}
Va = lambda GG, f, D=1.5: D*(c/f*1e3)**3/(2*math.pi**2*GG)                                # V_eff/eta_rad (mm^3); GG = G^2 FBW
CELL = [ # name, bib, f, S0 (amplitude; field at the atoms), measured T_a (K), G^2 FBW, V_b = pi w^2 L (mm^3)
 ('Split ring', 'holloway2022', 1.309e9, 550e-6*Fc, Ta(5.5e-6, 1.309e9), G2FBW['holloway2022', 'M'], math.pi*.2548**2*12),
 ('Waveguide cavity', 'sandidge2024', 10.22e9, 23e-6, 23983., G2FBW['sandidge2024', 'S'], math.pi*.5**2*20),          # p. 2064: NET 23983 K; G averaged along the beam, p. 5, Fig. 5
 ('Superheterodyne cell', 'jing2020', 6.94e9, 5.5e-6, None, None, math.pi*.85**2*50)]   # atoms only; 1/e^2 beam diameter 1.70 mm, cell 5 cm (arXiv:1902.11063, pp. 4, 7-9)
G = []; V['noise'] = []; d = lambda x, n=2: f"${an(x, n)}$" if x else '--'
for name, bib, f, S0, ta, GG, Vb in CELL:
    t = Tfl(S0, Vb, 1e6); va = Va(GG, f) if GG else None; ratio = va/Vb if GG else None; te = t*ratio if GG else None
    V['noise'].append(dict(name=name, bib=bib, f=f, S0=S0, S0_rms=S0/math.sqrt(2), V_b=Vb, Tfl_K_MHz=t, B290_MHz=290/t, V_a=va, ratio=ratio, Ta_K_MHz=te, B290_enh_MHz=290/te if te else None, Ta=ta))
    G.append(f"{name}~\\cite{{{bib}}} & ${an(f/1e9)}$ & ${an(S0/math.sqrt(2)*1e6)}$ & {d(Vb, 3)} & {d(t, 3)} & {d(290/t)} & {'$'+two(ratio)+'$' if ratio else '--'} & {d(te)} & {d(290/te if te else None)} & {d(ta)} \\\\")
(T/'table1_noise.tex').write_text('\n'.join(G)+'\n')
ho, sa, ji = V['noise']
m['jiTfl'] = an(ji['Tfl_K_MHz'], 2); m['jiBroom'] = two(ji['B290_MHz'])
m['saTfl'] = an(sa['Tfl_K_MHz'], 2); m['saBroom'] = two(sa['B290_MHz']); m['saBhundred'] = two(100/sa['Tfl_K_MHz']); m['saRatio'] = two(sa['ratio']); m['hoRatio'] = two(ho['ratio'])
m['saEnh'] = two(sa['Ta_K_MHz']); m['saEnhBroom'] = an(sa['B290_enh_MHz'], 2); m['hfkTen'] = an(h*10e9/kB, 2)
m['saTa'] = '23983'; m['saVal'] = an(sa['V_a']/(c/10.22e9*1e3)**3, 2)
# lowest T_sys - kappa T_b with loss = 2 tau B_opt (kappa = 2, T0 = 290 K); tau: beam volume or V_eff of the cavity itself
eta = (1/1690)/(1/2657+1/1690); Veff = sa['V_a']*eta; V['lowest_with_loss'] = {}
def Tm(tau, Qi, ka=2, T0=290):
    Bi = 10.22e3/Qi; Bo = Bi*(1+math.sqrt(1+ka*T0/(tau*Bi))); return 2*tau*Bo, Bo
for et, Qi in (('Sim', 2657), ('Meas', 700)):
    x, y = Tm(sa['Tfl_K_MHz'], Qi), Tm(sa['Tfl_K_MHz']*Veff/sa['V_b'], Qi)
    m['tm'+et+'Beam'] = two(x[0]); m['tm'+et+'Bopt'] = two(x[1]); m['tm'+et+'Cavity'] = two(y[0]); V['lowest_with_loss'][et] = dict(Qi=Qi, beam=x, cavity=y, readout=4*sa['Tfl_K_MHz']*10.22e3/Qi)
m['saVeffRatio'] = two(Veff/sa['V_b'])
# ---- loss
ky = json.loads((R/'loss_summary.json').read_text())['cases']; row = []
for et, name, mk in (('vacuum', 'Vacuum', 'A'), ('with glass plates (ε_r 4.6)', 'Glass plates', 'B'), (None, 'Closed glass cell', 'C')):
    k = et or next(x for x in ky if 'closed' in x and '4.6' in x); d = ky[k]; dg = d['direct']; P = 'share = rho_0·eta'
    last = dg.get('dcu', dg['cu'])
    m['loss'+mk] = f"{last[P]:.2f}"; m['lossPct'+mk] = f"{100*last[P]:.0f}"
    row.append(f"{name} & ${d['lossless']['rho']:.3f}$ & ${dg['cu'][P]:.3f}$ & " + (f"${dg['d'][P]:.3f}$" if 'd' in dg else '--') + f" & ${last[P]:.3f}$ & ${last['Q_L']:.0f}$ \\\\")
    V.setdefault('loss', {})[name] = {'lossless': d['lossless']['rho'], 'cu': dg['cu'][P], 'both': last[P]}
(T/'table3_loss.tex').write_text('\n'.join(row)+'\n')
# ---- worked example: copper block with glass plates (loss_summary dcu: f0, Q_L, eta); beam radius 0.5 mm, 60 mm along the hole axis
bl = json.loads((R/'loss_summary.json').read_text())['cases']['with glass plates (ε_r 4.6)']['direct']['dcu']; fb = bl['f0_GHz']; lam = c/fb/1e6; Bb = fb*1e3/bl['Q_L']; et = bl['eta = Q_L/Q_0']
ia = json.loads((K/'data/beam_field.json').read_text())[-1]['beam']['0.5 mm']; field = ia['ratio']    # beam average / vapor average, fine mesh (analysis/beam_field.py)
Vvapor = 1.2*24*60; vaB = Vvapor/bl['share = rho_0·eta']; vaI = vaB/field**2; vb = ia['Vb_mm3']; tb = Tfl(23e-6, vb, 1e6); o = V['example'] = dict(f_GHz=fb, lam_mm=lam, B_MHz=Bb, eta=et, V_vapor=Vvapor, V_a=vaB, field=field, V_a_beam=vaI, V_b=vb, ratio=vaI/vb,
  Ta_beam=tb*vaI/vb*Bb, Ta_sheet=tb*vaB/Vvapor*Bb, Ta_beam_good=tb*vaI/vb*Bb*(2/23)**2, thermal=2*(1-et)/et*290, power=Vvapor/vb, Va_lam3=vaI/lam**3, cavity_block=sa['V_a']/(c/10.22e9*1e3)**3/(vaI/lam**3))
Bi_ = Bb*(1-et); tau_ = tb*(2/23)**2*vaI*et/vb; o['B_opt'] = Bi_*(1+math.sqrt(1+2*290/(tau_*Bi_))); o['minimum'] = 2*tau_*o['B_opt']; o['present'] = o['Ta_beam_good']+o['thermal']   # Eq. (24): good atoms, kappa = 2, T_0 = 290 K
m['exF'] = f"{fb:.2f}"; m['exB'] = f"{Bb:.0f}"; m['exRatio'] = two(o['ratio']); m['exTaBeam'] = an(o['Ta_beam'], 2); m['exTaSheet'] = two(o['Ta_sheet']); m['exTaGood'] = two(o['Ta_beam_good']); m['exThermal'] = two(o['thermal'])
m['exRatioSheet'] = an(vaB/Vvapor, 2); m['exPower'] = two(o['power']); m['exFactor'] = two(o['cavity_block']); m['exField'] = f"{field:.2f}"; m['exVcm'] = f"{vaI/1e3:.1f}"; m['saVcm'] = f"{sa['V_a']/1e3:.1f}"
m['exTaEdge'] = two(2*o['Ta_beam_good']); m['exBopt'] = f"{o['B_opt']:.0f}"; m['exFactorSheet'] = two(o['Ta_beam']/o['Ta_sheet']); m['exFactorAtom'] = two((23/2)**2)
# ---- static factor L_0 of the beam (analysis/beam_depolarization.py), thresholds and receiver band
il = json.loads((K/'data/beam_depolarization.json').read_text()); yL = il['slot of the block, glass 0.4 mm']['fem']
for et_, Qi in (('Sim', 2657), ('Meas', 700)):
    x = Tm(2*sa['Tfl_K_MHz'], Qi); m['tm'+et_+'Half'] = two(x[0]); V['lowest_with_loss'][et_]['beam_L0_half'] = x
m['tmSimHalfB'] = two(V['lowest_with_loss']['Sim']['beam_L0_half'][1]); m['exLzero'] = f"{yL:.2f}"; m['exRatioLower'] = f"{1/(1-yL):.1f}"
o['threshold_beam'] = 23*math.sqrt((290-o['thermal'])/o['Ta_beam']); o['threshold_sheet'] = 23*math.sqrt((290-o['thermal'])/o['Ta_sheet'])
m['exThreshold'] = f"{o['threshold_beam']:.1f}"; m['exThresholdSheet'] = f"{o['threshold_sheet']:.0f}"; m['exTotal'] = two(o['present'])
u_ = 1/Bb**2; q_ = 1/10.**2; o['B_r_10'] = math.sqrt((-(u_+q_)+math.sqrt((u_+q_)**2+4*u_*q_))/(2*u_*q_)); m['exBr'] = f"{o['B_r_10']:.1f}"      # Eq. (27), B_a = 10 MHz
m['exEqual'] = f"{2*math.sqrt(o['thermal']/o['Ta_beam_good']):.1f}"
TT = [x for x in (T/'base/table_design.tex').read_text().splitlines() if 'dagger' not in x]; assert len(TT) == 4 and '(selected)' in TT[0]      # the rows of the first PML setting leave the table; the text gives their result
(T/'table2_design.tex').write_text('\n'.join(TT).replace('Vacuum, mesh level 2 (selected)', 'Vacuum')+'\n')
cs = json.loads((K/'data/run_count.json').read_text())['summary']; m['runCount'] = f"{cs['freq']}"; m['runMax'] = f"{cs['max_ndof']/1e3:.0f}"; m['runMin'] = f"{cs['min_ndof']/1e3:.0f}"; m['runStructures'] = f"{cs['structure']}"
m['saBand'] = two(290/sa['Tfl_K_MHz']*math.pi/2); m['saBi'] = f"{10220/2657:.1f}"
# ---- two resonators (g4)
def in_band():
    """Ratio to Eq. (14): best band, width and center are free."""
    import numpy as np; from scipy.interpolate import PchipInterpolator as P
    d = json.loads((R/'s_mesh3_sweep.json').read_text()); n = sorted(d['points'], key=lambda x: x['f_Hz']); q = d['ports'][0]
    f = np.array([a['f_Hz'] for a in n]); g = np.linspace(f[0], f[-1], 40001)
    y = P(f, [a['transmit'][0]['Z_re'] for a in n])(g)/(eta0*math.pi)*(c/g/q['d_m'])**2; en = 0
    for m0 in np.linspace(3.0e9, 3.25e9, 126):
        for b in np.linspace(.03, .13, 101):
            en = max(en, y[abs(g-m0) <= b*m0/2].min()*b*(1+b*b/12)*4*math.pi*q['V_p_m3']*(m0/c)**3)
    return en
se = json.loads((R/'two_resonator_summary.json').read_text())['mesh']; a1, a2, a3 = (se[k] for k in ('mesh 1 (sweep)', 'mesh 2', 'mesh 3'))
lm = c/((a3['f_lower_GHz']+a3['f_upper_GHz'])/2*1e9)*1e3
m['twoGk'] = f"{a3['cmt']['g2/kappa (target 1.414)']:.2f}"; m['twoKappa'] = f"{100*a3['cmt']['kappa/w0']:.1f}"; m['twoGone'] = f"{a3['cmt']['g1/kappa']:.2f}"
m['twoFBW'] = f"{100*a3['FBW (relative to the band center)']:.1f}"; m['twoFactorLo'] = f"{a3['factor_13 (lam peak)']:.2f}"; m['twoFactorHi'] = f"{a3['factor_13 (lam at the band center)']:.2f}"
m['twoBand'] = f"{100*in_band():.0f}"; m['blockBand'] = f"{100*.5*float(re.search(r'desCurve}}{{([0-9.]+)'.replace('{{','{').replace('}}','}'), (T/'numbers_1.tex').read_text()+(T/'numbers_2.tex').read_text()).group(1))*2/math.pi:.0f}"; m['twoSig'] = f"{a3['Sigma_rho']:.2f}"; m['twoNdof'] = f"{a3['ndof']/1e3:.0f}"; m['twoNdofOne'] = f"{a1['ndof']/1e3:.0f}"
m['tkiFlat'] = f"{json.loads((K/'data/noise_and_band_checks.json').read_text())['in_band']['1.414']:.2f}"; m['singleBand'] = f"{100/math.pi:.0f}"
m['twoMesh'] = f"{100*abs(a1['factor_13 (lam at the band center)']/a3['factor_13 (lam at the band center)']-1):.1f}"
for name, x in (('La', 22), ('Hd', 2.5), ('Wa', 2)): m['two'+name] = f"{x/lm:.3f}"
V['two'] = {k: {q: v for q, v in x.items() if not isinstance(v, (dict, list))} for k, x in se.items()}
# ---- bands of the enhancers themselves (benchmark table, f/Q; both ends of a range of Q), volume of the beam in the block, T_a of the cavity in its own band, factor of the FP row
bt_ = []
for l_ in (T/'table4_benchmark.tex').read_text().splitlines():
    h_ = l_.split('&')
    if len(h_) > 5: q_ = [float(x) for x in re.findall(r'[0-9.]+', h_[4].replace('--', ' '))]; f_ = float(h_[2].strip().strip('$')); bt_ += [(f_, 1e3*f_/x) for x in q_]      # (GHz, MHz)
g_ = [b for f_, b in bt_ if f_ > 1]; hf_ = [1e3*b for f_, b in bt_ if f_ < .03]; assert len(g_) == 10 and len(hf_) == 5, (len(g_), len(hf_))
m['bandGhzLo'] = f"{min(g_):.0f}"; m['bandGhzHi'] = f"{max(g_)/1e3:.1f}"; m['bandHfLo'] = f"{min(hf_):.0f}"; m['bandHfHi'] = f"{max(hf_):.0f}"
bk_ = 10220*(1/2657+1/1690); m['exVb'] = f"{vb:.0f}"; m['saBownband'] = f"{bk_:.1f}"; m['saTownband'] = two(sa['Ta_K_MHz']*bk_)
g2_ = json.loads((K/'data/enhancer/g2_summary.json').read_text())['fringe_fit']; f3_ = json.loads((K/'data/enhancer/kg8_2h_Rb6.8_Lg20_t60_g8_sweep.json').read_text())['params']
m['fringeWideFit'] = f"{g2_['a (g/Lg)']*f3_['g']/f3_['Lg']+g2_['b (g/t)']*f3_['g']/f3_['t']:.2f}"; m['fringeWideShare'] = f"{1-float(re.search(r'egRhoHi}.([0-9.]+)', (T/'numbers_2.tex').read_text()).group(1)):.2f}"      # widest slot (g = 8 mm)
fp_ = next(r for r in V['benchmark']['rows'] if r['name'].startswith('Fabry')); m['wuFPalt'] = f"{fp_['lo']*.28**2:.1f}"
# ---- typesetting of Tables V and IV: spaces inside the formulas, thousands separator
extra_ = (T/'table5_closure.tex').read_text()
for a_, b_ in ((r'$r_2=$ $', r'$r_2='), (r'$\varepsilon_r$ 4.6', r'$\varepsilon_r=4.6$'), (r'$\varepsilon_r$ 20', r'$\varepsilon_r=20$'), (r'$\varepsilon_r$ 2 ', r'$\varepsilon_r=2$ '), (r'$\eta_{\mathrm{rad}}=$ ', r'$\eta_{\mathrm{rad}}=$\,'), (r'$\gamma$ = ', r'$\gamma=$\,'),
               (r'over \eqref{eq:bound}', r'over Eq.~\eqref{eq:bound}'), (r'form; \eqref{eq:sum} and \eqref{eq:band} hold', r'form, Eqs.~\eqref{eq:sum} and~\eqref{eq:band} hold'), ('non-dispersive', 'nondispersive'), (r'$L_0$ = ', r'$L_0=$\,'), (r'$n=$ ', r'$n=$\,'), (r'$kb=$ ', r'$kb=$\,')): extra_ = extra_.replace(a_, b_)
extra_ = re.sub(r'(?<!Eq\.~)Eq\.~Eq\.~', 'Eq.~', extra_); (T/'table5_closure.tex').write_text(extra_)
py_ = (T/'table4_benchmark.tex').read_text(); (T/'table4_benchmark.tex').write_text(re.sub(r'\$(\d{2})(\d{3})\$', r'$\1\\,\2$', py_))
old = set(re.findall(r'\\newcommand\{\\(\w+)\}', (T/'numbers_1.tex').read_text()+(T/'numbers_2.tex').read_text()))
assert not old & set(m), old & set(m)
assert all(re.fullmatch('[A-Za-z]+', k) for k in m)
(T/'numbers_3.tex').write_text('%% Generated by numbers/make_numbers_3.py; do not edit by hand.\n'+''.join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in m.items()))
V['macro'] = m; (T/'numbers_3.json').write_text(json.dumps(V, indent=1, ensure_ascii=False))
print('\n'.join(f'{k} = {v}' for k, v in m.items())); print('\n'.join(G)); print('\n'.join(row)); print('\n'.join(L[:2]))
