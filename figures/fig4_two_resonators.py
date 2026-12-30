"""Figure 4: design with two resonators. (a) block + strip dipoles on both end faces, computed FEM field at the band center (src/fem_field.py two, fig4_scene.py), dimensions
in units of the wavelength lambda_m at the band center; (b) direction-averaged S = G^2/D = Re Z lambda^2/(pi eta0 d^2).
Data: s_mesh3_sweep.json (two resonators, circles), single_block_sweep.json (grey; its peak is checked with k4_eighth_sweep.json), two_resonator_summary.json cmt + pole share (blue)."""
import math
from common import *
from matplotlib.patches import FancyArrowPatch
from scipy.interpolate import PchipInterpolator
import scenes, scene3d
eta0, c0, e0 = 376.7303134, 299792458.0, 8.8541878188e-12; VMAX = 50
def curve(route):
    d = json.loads(route.read_text()); n = sorted(d['points'], key=lambda q: q['f_Hz']); k = d['ports'][0]; f = np.array([q['f_Hz'] for q in n]); R = np.array([q['transmit'][0]['Z_re'] for q in n])
    return f, R*(c0/f)**2/(math.pi*eta0*k['d_m']**2), k
def half(f, S):
    x = np.linspace(f[0], f[-1], 400001); y = PchipInterpolator(f, S)(x); i = y.argmax(); q = x[y >= y[i]/2]; return y[i], x[i], q[0], q[-1]
f2, S2, kp = curve(FEM/'s_mesh3_sweep.json'); f1, S1, _ = curve(FIELDS/'single_block_sweep.json'); fk, Sk, _ = curve(FEM/'k4_eighth_sweep.json')
o = json.loads((FEM/'two_resonator_summary.json').read_text())['mesh']['mesh 3']; T2, T1 = half(f2, S2), half(f1, S1); fm = (o['f_lower_GHz']+o['f_upper_GHz'])/2*1e9
assert abs(T2[0]/o['S_peak']-1) < 2e-3 and abs((T2[3]-T2[2])/fm/o['FBW (relative to the band center)']-1) < 5e-3
c = o['cmt']; w1, w2 = 2*np.pi*1e9*c['f1_GHz'], 2*np.pi*1e9*c['f2_GHz']; kap = c['kappa/w0']*(w1+w2)/2; g1, g2, g12 = (c[q]*kap for q in ('g1/kappa', 'g2/kappa (target 1.414)', 'g12/kappa'))
def mode(f):                                                  # M = j(w - H) + Gamma; Z11 = [M^-1]_11 rho d^2/(2 eps0 V_p); no background
    w = 2*np.pi*f; m1, m2, m = 1j*(w-w1)+g1, 1j*(w-w2)+g2, -1j*kap+g12; return (m2/(m1*m2-m*m)).real*o['Sigma_rho']*kp['d_m']**2/(2*e0*kp['V_p_m3'])*(c0/f)**2/(np.pi*eta0*kp['d_m']**2)
w, h = 17., 6.5; fig = plt.figure(figsize=(W2, h*CM)); FS = 8
# ---- (a)
im, et, r = scenes.view('fig4', VMAX); lm = c0/fm*1e3; p = r['params']; assert abs(r['lam_mm']-lm) < 1e-3
filled = np.where((im < 252).any(2)); x0, x1, y0, y1 = filled[1].min(), filled[1].max(), filled[0].min(), filled[0].max(); ah = 6.0; margin = np.array([30, 60, 25, 150])
gw = ah*(x1-x0+margin[0]+margin[1])/(y1-y0+margin[2]+margin[3]); a = fig.add_axes([.1/w, .15/h, gw/w, ah/h]); a.imshow(im, interpolation='lanczos'); a.axis('off'); a.set_xlim(x0-margin[0], x1+margin[1]); a.set_ylim(y1+margin[3], y0-margin[2])
pt = (y1-y0+margin[2]+margin[3])/(ah/2.54*72); et = {k: np.array(v) for k, v in et.items()}
def arrow(q, s, st_='<|-|>', ms=4.5): a.add_patch(FancyArrowPatch(q, s, arrowstyle=st_, mutation_scale=ms, lw=.6, color='k', shrinkA=0, shrinkB=0, zorder=5))
def ext_line(q, s): a.plot([q[0], s[0]], [q[1], s[1]], color='.3', lw=.6, zorder=4)
put_text = lambda q, m, **k: a.text(q[0], q[1], m, fontsize=FS, zorder=6, **k)
k_ = et['arm']; ext_line(k_[0], k_[2]); ext_line(k_[3], k_[5]); arrow(k_[1], k_[4]); put_text((k_[1]+k_[4])/2+(4*pt, 0), rf'${p["La"]*1e3/lm:.3f}\lambda_m$', ha='left', va='center')
# two extension lines + two opposite arrows from outside: h = end face of the block (right) - inner face of the strip (left); w = strip width
q = et['h']; ext_line(q[0], q[2]); ext_line(q[3], q[5]); u = (q[1]-q[4])/np.linalg.norm(q[1]-q[4])*9*pt; arrow(q[1]+u, q[1], '-|>'); arrow(q[4]-u, q[4], '-|>')
put_text(q[1]+u+(3*pt, 0), rf'${p["hd"]*1e3/lm:.3f}\lambda_m$', ha='left', va='center')
q = et['w']; ext_line(q[0], q[2]); ext_line(q[3], q[5]); u = (q[4]-q[1])/np.linalg.norm(q[4]-q[1])*9*pt; arrow(q[4]+u, q[4], '-|>'); arrow(q[1]-u, q[1], '-|>')
put_text((q[2]+q[5])/2-(0, 3*pt), rf'${p["wa"]*1e3/lm:.3f}\lambda_m$', ha='center', va='bottom')
put_text(et['k']+(-4*pt, -10*pt), r'$\mathbf{k}$', ha='center', va='center'); put_text(et['E']+(4*pt, 0), r'$\mathbf{E}_i$', ha='left', va='center', color=st.RED)
ca = fig.add_axes([(.1+gw+.12)/w, 1.0/h, .2/w, 2.9/h]); cb = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(0, VMAX), scene3d.SCALE), cax=ca, ticks=range(0, VMAX+1, 10))
cb.set_label(r'$|\mathbf{E}|/|\mathbf{E}_i|$', labelpad=4); ca.tick_params(length=2, pad=2, direction='out'); cb.outline.set_linewidth(.6)
# ---- (b)
bx = .1+gw+2.45; b = fig.add_axes([bx/w, 1.0/h, (w-.15-bx)/w, (h-1.15)/h]); X = lambda f: (f/fm-1)*100; ff = np.linspace(.86*fm, 1.14*fm, 1500)
fine = np.linspace(f1[0], f1[-1], 6001); ls1 = np.exp(PchipInterpolator(f1, np.log(S1))(fine))
b.semilogy(X(fine), ls1, **st.REFERENCE, label='single block, full wave'); b.semilogy(X(ff), mode(ff), **st.FIRST, label='two resonators, coupled modes')
b.semilogy(X(f2), S2, 'o', mfc='white', mec=st.RED, mew=.8, ms=3.2, zorder=5, label='two resonators, full wave')
b.set(xlim=(-12.5, 12.5), ylim=(3, 1.8e4), xticks=range(-10, 11, 5), xlabel=r'$(f-f_m)/f_m$ (%)', ylabel=r'$G^2/D$'); b.tick_params(which='major', length=2.8); b.tick_params(which='minor', length=1.5)
y = T2[0]/2; b.annotate('', (X(T2[2]), y), (X(T2[3]), y), arrowprops=dict(arrowstyle='<|-|>', mutation_scale=5, lw=.6, color='k', shrinkA=0, shrinkB=0)); b.text(-3.0, y/1.16, f'{100*(T2[3]-T2[2])/fm:.1f}%', ha='center', va='top', fontsize=8)
b.legend(loc='upper left', borderaxespad=.5, handlelength=2.2, labelspacing=.3)
fig.text(.08/w, 1-.1/h, '(a)', va='top', ha='left'); fig.text((bx-1.0)/w, 1-.1/h, '(b)', va='top', ha='left')
save(fig, 'fig4_two_resonators')
icb = (f2 >= T2[2]) & (f2 <= T2[3])
print(dict(two=dict(S_peak=T2[0], f_peak=T2[1]/1e9, band=(T2[2]/1e9, T2[3]/1e9), FBW=(T2[3]-T2[2])/fm, S_center=float(np.interp(fm, f2, S2))), single=dict(S_peak=T1[0], f_peak=T1[1]/1e9, FBW=(T1[3]-T1[2])/T1[1], record_peak=half(fk, Sk)[0], x_peak=X(T1[1])),
           mode=dict(S_peak=float(mode(ff).max()), en_large_diff_band_pct=float(100*np.abs(mode(f2)/S2-1)[icb].max()), max_relative_to_peak=float(100*np.abs(mode(f2)-S2).max()/T2[0])), fm=fm/1e9, G_field=r['G_Vp_avg'], gw=gw, im=(x0, x1, y0, y1)))
carp = lambda T, fr: T[0]*(T[3]-T[2])/fr*2*np.pi**2*kp['V_p_m3']*(fr/c0)**3
print('S_peak FBW/(lambda^3/2pi^2 V_p):', dict(single=carp(T1, T1[1]), two_center=carp(T2, fm), two_peak=carp(T2, T2[1])), 'mode/FEM - 1 (%), x = -12..12:', {float(X(q).round(1)): round(float(100*(mode(q)/s_-1)), 1) for q, s_ in list(zip(f2, S2))[::3] if abs(X(q)) < 12.5})
