#!/usr/bin/env python3
"""Independent check of the numbers of the article: the values of numbers/out/numbers_3.tex are recomputed by a route independent of make_numbers_3.py
(direct integrals, other source files). Run after the three make_numbers scripts. Output: numbers/out/check_numbers.json; prints DIFFERENCES n."""
import json, math, pathlib, re, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; T = H/'out'; K = H.parent; F = K/'data/symmetric'
diff = []
M = {}
for f in ('numbers_1', 'numbers_2', 'numbers_3'):
    M.update(re.findall(r'\\newcommand\{\\(\w+)\}\{(.*)\}', (T/f'{f}.tex').read_text()))
S = []
def equal(name, text, calc, tol):
    v = float(re.sub(r'\\times10\^\{(-?\d+)\}', r'e\1', str(text))); passed = abs(v-calc) <= tol*abs(calc); S.append(dict(name=name, text=v, calc=round(calc, 6), ok=bool(passed)))
    if not passed: diff.append(f'{name}: text {v} computed {calc:.5g}')
kB, e0, c, eta = 1.380649e-23, 8.8541878188e-12, 299792458.0, 376.730313
# --- floor: a single Lorentzian G^2 curve fills the sum rule, T_a is read at the peak (the closed form is not used)
def floor_T(S0gen, V, f0, Bw, D=1.5):
    f = np.linspace(-1, 1, 2000001)*2000*Bw; L = 1/(1+(2*f/Bw)**2)                 # half-power width Bw
    area = np.trapezoid(L, f)*(1+0) + 2*(Bw/2)**2/(2000*Bw)*1.0                    # the tail is added
    # int w^2 G^2/D dw <= 2 pi^2 c^3 / V ; narrow band: w0^2 G^2/D * 2 pi * area
    G2 = 2*math.pi**2*c**3/V*D/((2*math.pi*f0)**2*2*math.pi*area)
    Srms = S0gen/math.sqrt(2)/math.sqrt(G2); return Srms**2*D*(c/f0)**2/(4*math.pi*eta)/kB
hol = json.load(open(F/'holloway_summary.json')); Fc = hol['bare_cell F = E_cell/E_incident']['1.3070 GHz']['axis']
# floor with the beam volume and distance to the floor; the ratio comes from the share in the table_margin row converted with V_p/V_b (make_numbers_3 uses G and FBW)
vb = math.pi*.25*20; sa = floor_T(23e-6, vb*1e-9, 10.22e9, 1e6); ji = floor_T(5.5e-6, math.pi*.85**2*50e-9, 6.94e9, 1e6); vh = math.pi*.2548**2*12; ho = floor_T(550e-6*Fc, vh*1e-9, 1.309e9, 1e6)
equal('Sandidge T_fl/MHz', M['saTfl'], sa, .01); equal('Jing T_fl/MHz', M['jiTfl'], ji, .02); equal('Jing 290 K', M['jiBroom'], 290/ji, .02); equal('Sandidge 290 K', M['saBroom'], 290/sa, .01); equal('Sandidge 100 K', M['saBhundred'], 100/sa, .02)
PP = json.loads((K/'data/table_margin.json').read_text())['rows']; os_ = 1570.8/vb/(PP[2]['lo']/100); G2_ = 100*Fc; oh_ = 1444.32/vh/(G2_**2/(math.sqrt(3)*32)/(1.5*(299.792458/1.309)**3/(2*math.pi**2*1444.32)))
equal('ratio Sandidge', M['saRatio'], os_, .02); equal('ratio Holloway', M['hoRatio'], oh_, .02); equal('Sandidge K/MHz', M['saEnh'], sa*os_, .01); equal('Sandidge 290 K enhancer', M['saEnhBroom'], 290/(sa*os_), .01)
def min_(tau, Qi):   # numerical minimization, eta = 1 - B_i/B
    Bi = 10220./Qi; return min((tau*b*b+2*290*Bi)/(b-Bi) for b in (Bi*(1+10**(-3+6*k/60000)) for k in range(60001)))
and_ = os_*(1/1690)/(1/2657+1/1690)
for et, Qi in (('Sim', 2657), ('Meas', 700)): equal('T_min beam '+et, M['tm'+et+'Beam'], min_(sa, Qi), .02); equal('T_min cavity '+et, M['tm'+et+'Cavity'], min_(sa*and_, Qi), .02)
# worked example: from G and Q_L (make_numbers_3 uses the share)
bl = json.loads((F/'loss_summary.json').read_text())['cases']['with glass plates (ε_r 4.6)']; dc = bl['direct']['dcu']; f0 = dc['f0_GHz']; lm = 299.792458/f0
va = bl['lossless']['D_f0']*lm**3*dc['Q_L']/(2*math.pi**2*dc['G']**2); vbb = math.pi*.25*60; tb = floor_T(23e-6, vbb*1e-9, f0*1e9, 1e6); Bb = 1e3*f0/dc['Q_L']; e_ = dc['eta = Q_L/Q_0']
ib = json.loads((K/'data/beam_field.json').read_text()); al = ib[0]['beam']['0.5 mm']['ratio']; va_ = va/al**2; vbb = ib[0]['beam']['0.5 mm']['Vb_mm3']; tb = floor_T(23e-6, vbb*1e-9, f0*1e9, 1e6)   # coarse mesh; beam average
equal('beam field, two meshes', ib[0]['beam']['0.5 mm']['ratio'], ib[1]['beam']['0.5 mm']['ratio'], .001); equal('beam field', M['exField'], al, .005)
equal('block ratio', M['exRatio'], va_/vbb, .03); equal('block band', M['exB'], Bb, .03); equal('block T_a 23', M['exTaBeam'].replace(r'\times10^{4}','e4'), tb*va_/vbb*Bb, .04); equal('block T_a 2', M['exTaGood'], tb*va_/vbb*Bb*4/529, .04); equal('block T_a edge', M['exTaEdge'], 2*tb*va_/vbb*Bb*4/529, .04)
en_ = min(((tb*4/529*va_*e_/vbb*b*b+580*Bb*(1-e_))/(b-Bb*(1-e_)), b) for b in np.linspace(Bb*(1-e_)*1.01, 80, 200001)); equal('block B_opt', M['exBopt'], en_[1], .03); equal('block best / present', 1, en_[0]/(tb*va_/vbb*Bb*4/529+580*(1/e_-1)), .06)
equal('block V_eff cm3', M['exVcm'], va_/1e3, .03); equal('cavity V_eff cm3', M['saVcm'], os_*vb/1e3, .02); equal('light-sheet factor', M['exFactorSheet'], va_/(va/1728)/vbb, .04); equal('atom factor', M['exFactorAtom'], 529/4, .02); equal('Sandidge band limit', M['saBand'], 290/sa*math.pi/2, .02); equal('Sandidge B_i', M['saBi'], 10220/2657, .02)
equal('block thermal', M['exThermal'], 580*(1/e_-1), .02); equal('block sheet ratio', M['exRatioSheet'], va/1728, .03); equal('block sheet T_a', M['exTaSheet'], tb*va/1728*Bb, .04); equal('power', M['exPower'], 1728/vbb, .02)
equal('block/cavity volume', M['exFactor'], os_*vb/(299.792458/10.22)**3/(va_/lm**3), .03); equal('hf/kB 10 GHz', M['hfkTen'], 6.62607015e-34*1e10/kB, .01)
Ta = lambda Sg, f: (Sg/math.sqrt(2))**2*1.5*(c/f)**2/(4*math.pi*eta)/kB
# --- L_0 of the beam (closed form and image series), thresholds, total, receiver band, run count
il = json.loads((K/'data/beam_depolarization.json').read_text())
equal('L_0 far wall (theory 1/2)', .5, il['far wall (g = 60 w0)']['fem'], .002)
def l0_image(g, w0, n=4000, m=400):   # between PEC plates: Fourier series in y, closed form in x; phi_y = sum of cos(n pi y/g) -> L_0 = 1 - (share of n = 0) - ...
    k = np.arange(0, m); y = (np.arange(n)+.5)/n*g-g/2; Y = np.exp(-2*y*y/w0**2); dy = g/n; a = np.array([np.sum(Y*np.cos(q*math.pi*(y+g/2)/g))*dy for q in k])*np.sqrt(np.where(k == 0, 1, 2)/g)
    q = np.linspace(-9/w0, 9/w0, 20001); X2 = np.exp(-(q*w0)**2/4); dq = q[1]-q[0]; ky = k*math.pi/g                                  # cosine expansion of Y; share ky^2/(ky^2+q^2)
    return sum(a[j]**2*np.sum(X2*ky[j]**2/(ky[j]**2+q*q))*dq for j in range(1, m))/(np.sum(a*a)*np.sum(X2)*dq)
equal('L_0 PEC plate g = 4 w0', il['PEC plate g = 4 w0']['fem'], l0_image(2., .5), .001); equal('L_0 slot of the block (two routes)', M['exLzero'], il['slot of the block, glass 0.4 mm']['fourier'], .01); equal('ratio lower bound', M['exRatioLower'], 1/(1-il['slot of the block, glass 0.4 mm']['fourier']), .01)
for et, Qi in (('Sim', 2657), ('Meas', 700)): equal('T_min L0 = 1/2 '+et, M['tm'+et+'Half'], min_(2*sa, Qi), .02)
Bg = np.linspace(4, 120, 400001); Bi_ = 10220/2657; equal('B_opt L0 = 1/2', M['tmSimHalfB'], Bg[np.argmin((2*sa*Bg**2+580*Bi_)/(Bg-Bi_))], .02)
ka_ = 580*(1/e_-1); Ti_ = tb*va_/vbb*Bb*4/529; Tt_ = tb*va/1728*Bb; equal('block total', M['exTotal'], Ti_+ka_, .03); equal('threshold beam', M['exThreshold'], 2*math.sqrt((290-ka_)/Ti_), .02); equal('threshold sheet', M['exThresholdSheet'], 23*math.sqrt((290-ka_)/Tt_), .03); equal('equal share', M['exEqual'], 2*math.sqrt(ka_/Ti_), .03)
x_ = np.linspace(0, 20, 2000001); equal('receiver band B_a = 10', M['exBr'], x_[np.argmin(np.abs((1+(x_/Bb)**2)*(1+(x_/10)**2)-2))], .01)
cs = json.loads((K/'data/run_count.json').read_text()); equal('frequency solutions', M['runCount'], sum(s['freq'] for s in cs['row']), 0); equal('structure', M['runStructures'], len({s['structure'] for s in cs['row']}), 0); equal('most unknowns', M['runMax'], max(s['ndof'] for s in cs['row'])/1e3, .002); equal('fewest unknowns', M['runMin'], min(s['ndof'] for s in cs['row'])/1e3, .01)
# --- bands of the enhancers from the raw input (f of the benchmark rows, benchmark.json instead of the Q of the table), beam volume from the clipped Gaussian, factor of the FP row
kj = json.loads((K/'data/benchmark.json').read_text())['rows']; bz = [(r['f_Hz'], r['f_Hz']/x) for r in kj[1:] for x in r['Q_power_range']]      # first row (simulation) with Q = 135, as in make_numbers_3
gz = [1.307e9/135]+[b for f_, b in bz if f_ > 1e9]; hz = [b for f_, b in bz if f_ < 3e7]
equal('GHz band low', M['bandGhzLo'], min(gz)/1e6, .05); equal('GHz band high', M['bandGhzHi'], max(gz)/1e9, .03); equal('HF band lower', M['bandHfLo'], min(hz)/1e3, .05); equal('HF band upper', M['bandHfHi'], max(hz)/1e3, .03)
from math import erf
kf = erf(math.sqrt(2)*.6/.5); kk = erf(2*.6/.5); equal('clipped beam volume', M['exVb'], math.pi*.25*60*kf**2/kk, .02)      # nu ~ exp(-2 r^2/w0^2), |y| < 0.6 mm; no clipping in x and z
equal('fit at the wide slot', M['fringeWideFit'], 1.1586*8/20+1.3215*8/60, .01); equal('lost share at the wide slot', M['fringeWideShare'], 1-.6711, .02)
equal('own band of the cavity', M['saBownband'], 10220*(1/2657+1/1690), .01); equal('cavity T_a in its own band', M['saTownband'], os_*sa*10220*(1/2657+1/1690), .02); equal('share with the FP factor', M['wuFPalt'], 100*.0443*.28**2/.1, .5)
# --- benchmark rows
share = lambda G, Q, f, V: 100*G*G/Q*2*math.pi**2*V*1e-9*(f/c)**3/1.5
equal('Holloway simulation', M['holSimShare'], share(130, 135, 1.307e9, 1444.32), .02); equal('Holloway measurement', M['holMeasShare'], share(100*Fc, 32*math.sqrt(3), 1.309e9, 1444.32), .025)
# --- two resonators: raw Re Z curve (g4, mesh 3)
from scipy.interpolate import PchipInterpolator as P
d = json.load(open(F/'s_mesh3_sweep.json')); n = sorted(d['points'], key=lambda x: x['f_Hz']); V = d['ports'][0]['V_p_m3']; l = d['ports'][0]['d_m']
f = np.array([a['f_Hz'] for a in n]); Z = np.array([a['transmit'][0]['Z_re'] for a in n]); g = np.linspace(f[0], f[-1], 400001)
G2D = P(f, Z)(g)/(eta*math.pi)*(c/g/l)**2                                         # Eq. (11) in terms of R: G^2/D = lambda^2 R/(pi eta0 d^2)
i = G2D.argmax(); h = g[G2D >= G2D[i]/2]; bw = h[-1]-h[0]; fm = (h[0]+h[-1])/2; car = lambda fr: G2D[i]*bw/fr*2*math.pi**2*V*(fr/c)**3
equal('two res. peak x band (peak)', M['twoFactorLo'], car(g[i]), .006); equal('two res. peak x band (center)', M['twoFactorHi'], car(fm), .006); equal('two res. FBW %', M['twoFBW'], 100*bw/fm, .006)
en = 0
for a in np.linspace(.3, 1.3, 201):
    for k0 in np.linspace(-.3, .3, 61):
        m0 = fm+k0*bw; w = (g > m0-a*bw/2) & (g < m0+a*bw/2); b = a*bw/m0; en = max(en, G2D[w].min()*b*(1+b*b/12)/(1/(4*math.pi*V)*(c/m0)**3))
equal('two res. in-band limit %', M['twoBand'], 100*en, .02); equal('block in-band limit %', M['blockBand'], 100*.874*.5*2/math.pi, .02)
# --- range of the benchmark
kk = [x for x in json.load(open(T/'numbers_3.json'))['benchmark']['rows'] if x['group'] == 'K']
equal('number of comparable rows', 7, len(kk), 0); equal('smallest share', M['ghzRatioLoY'], min(x['lo'] for x in kk), .02); equal('largest share', M['ghzRatioHiY'], max(x['hi'] for x in kk), .02)
ky = json.load(open(F/'loss_summary.json'))['cases']; P1 = 'share = rho_0·eta'
last = {k: (v['direct'].get('dcu') or v['direct']['cu'])[P1] for k, v in ky.items()}
for k, v in last.items(): S.append(dict(name='loss '+k, calc=round(v, 4), ok=True))
dr = max(abs(last[a]-last[b]) for a in last for b in last if '4.6' in a and '4.4' in b and a.split(',')[0].split('(')[0] == b.split(',')[0].split('(')[0]); S.append(dict(name='eps_r 4.6 -> 4.4 largest diff', calc=round(dr, 5), ok=dr <= .006))
if dr > .006: diff.append('eps_r diff')
(T/'check_numbers.json').write_text(json.dumps(dict(diff=diff, test=S), indent=1, ensure_ascii=False))
print('\n'.join(f"{'ok ' if s['ok'] else 'NO '} {s['name']}: {s.get('text','')} <-> {s['calc']}" for s in S)); print('DIFFERENCES', len(diff)); print('\n'.join(diff)); sys.exit(1 if diff else 0)
