"""Figure 5 (Sec. V G): noise temperature of the copper block with glass plates.
(a) |E|/|E_i| computed on the middle plane of the slot (y = 0) and the boundary of a beam with a 1/e^2 radius of 0.5 mm; (b) cut z = 0, glass plates and beam;
(c) readout + loss noise against the sensitivity of the atoms: T_a(S_0) + kappa T_0 (1 - eta)/eta (Eq. (23), kappa = 2, T_0 = 290 K), in the computed band (19 MHz).
Light-sheet curve: S_0^2 V_b constant (Sec. III C), the horizontal axis is the sensitivity in the 1 mm beam. Grey: floor T_fl (Eq. (20)), the same for both beams.
Input: data/fields/glass_block.npz and glass_block.json (src/fem_field_glass.py); data/numbers_3.json -> example. The plotted points go to figures/out/fig5_points.json."""
import math
from common import *
from matplotlib.patches import Circle
from matplotlib import patheffects as pe
from scene3d import SCALE
FS = 8; VMAX = 110
s = numbers(); o = s['example']; d = np.load(FIELDS/'glass_block.npz'); r = json.loads((FIELDS/'glass_block.json').read_text())
p = {k: v*1e3 for k, v in r['params'].items() if k in ('Rb', 'Lg', 't', 'g', 'tw', 'glass')}; assert abs(r['ratio']/o['field']-1) < 1e-3, r['ratio']
w, h = 17., 7.6; fig = plt.figure(figsize=(W2, h*CM)); cm_ = 7.2/72                              # (a): 72 mm = 7.2 cm
mirror = lambda A, i: np.concatenate([np.flip(A, i)[(slice(None),)*i+(slice(0, -1),)], A], i)
# ---- (a) slot plane; horizontal z, vertical x
ax0, ay0, by0 = 1.12, 3.33, .95; a = fig.add_axes([ax0/w, ay0/h, 72*cm_/w, 40*cm_/h]); a.set_facecolor('#cfd4db')
x = np.r_[-d['X'][:0:-1, 0], d['X'][:, 0]]*1e3; z = d['Z'][0]*1e3; E = mirror(d['y0'], 0); xi = p['Lg']/2+2*p['Rb']; t2 = p['t']/2
E = np.where((np.abs(x)[:, None] > xi) & (np.abs(z)[None] <= t2), np.nan, E)
im = a.pcolormesh(z, x, np.ma.masked_invalid(E), cmap=SCALE, vmin=0, vmax=VMAX, shading='nearest', rasterized=True)
for q in (-1, 1):
    a.plot([-t2, -t2, t2, t2], [q*20, q*xi, q*xi, q*20], color='k', lw=.6, zorder=3)
    a.plot([-t2, t2], [q*p['Lg']/2]*2, color=st.DARK, lw=.6, ls=(0, (1, 1.6)), zorder=3); a.plot([-t2, t2], [q*.5, q*.5], color=st.BLUE, lw=st.STRIP, zorder=4, path_effects=[pe.Stroke(linewidth=1.9, foreground='white'), pe.Normal()])
a.set(xlim=(-36, 36), ylim=(-20, 20), xticks=range(-30, 31, 10), yticks=range(-20, 21, 10)); a.set_xlabel(r'$z$ (mm)', labelpad=1); a.set_ylabel(r'$x$ (mm)', labelpad=0); a.tick_params(length=2.5)
yz = lambda e, x_, y_, m_, clr='k', **k: e.text(x_, y_, m_, fontsize=FS, color=clr, zorder=8, **{**dict(ha='center', va='center'), **k})
yz(a, 0, 5.2, 'laser beam', 'white'); a.annotate('', (0, .75), (0, 3.3), zorder=8, arrowprops=dict(arrowstyle='-|>', mutation_scale=5, lw=.7, color='white', shrinkA=0, shrinkB=0)); yz(a, 0, 15.1, 'bore'); yz(a, 0, -15.1, 'bore')
# ---- (b) cut z = 0; horizontal x, vertical y, equal scale
hb = 1.5; b = fig.add_axes([ax0/w, by0/h, 72*cm_/w, hb/h]); Y = 1.3; Xb = Y*7.2/hb; b.set_facecolor('#cfd4db')
xk = np.r_[-d['Xk'][:0:-1, 0], d['Xk'][:, 0]]*1e3; yk = np.r_[-d['Yk'][0, :0:-1], d['Yk'][0]]*1e3; Extra = mirror(mirror(d['z0'], 0), 1).T; assert xk[-1] >= Xb
b.pcolormesh(xk, yk, np.ma.masked_invalid(Extra), cmap=SCALE, vmin=0, vmax=VMAX, shading='nearest', rasterized=True)
for q in (-1, 1):
    for y in (p['g']/2, p['g']/2-p['glass']): b.plot([-Xb, Xb], [q*y]*2, color='k', lw=.6, zorder=3)
b.add_patch(Circle((0, 0), .5, fill=False, ec=st.BLUE, lw=st.THICK, zorder=5, path_effects=[pe.Stroke(linewidth=2.3, foreground='white'), pe.Normal()]))
b.set(xlim=(-Xb, Xb), ylim=(-Y, Y), yticks=(-1, 0, 1), xticks=range(-6, 7, 2)); b.set_xlabel(r'$x$ (mm)', labelpad=1); b.set_ylabel(r'$y$ (mm)', labelpad=5); b.tick_params(length=2.5)
yz(b, -3.6, 0, 'vapor', 'white')
yz(b, 3.3, 0, 'glass', 'white')
for q in (-1, 1): b.annotate('', (3.3, q*.82), (3.3, q*.40), zorder=8, arrowprops=dict(arrowstyle='-|>', mutation_scale=6, lw=.8, color='white', shrinkA=0, shrinkB=0, path_effects=[pe.Stroke(linewidth=2., foreground='black'), pe.Normal()]))
ca = fig.add_axes([(ax0+7.35)/w, by0/h, .2/w, (ay0+4.0-by0)/h]); cb = fig.colorbar(im, cax=ca, ticks=range(0, 101, 20)); ca.tick_params(length=2, pad=2, direction='out'); cb.outline.set_linewidth(.6)
cb.set_label(r'$|\mathbf{E}|/|\mathbf{E}_i|$', labelpad=2)
# ---- (c)
cx = 11.05; c = fig.add_axes([cx/w, by0/h, (w-.15-cx)/w, (ay0+4.0-by0)/h]); S0 = np.logspace(math.log10(.5), math.log10(50), 400); q2 = lambda S: (S/23)**2
loss = o['thermal']; Tb = lambda S: o['Ta_beam']*q2(S)+loss; Tt = lambda S: o['Ta_sheet']*q2(S)+loss; Tfl = lambda S: o['Ta_beam']/o['ratio']*q2(S)
assert abs(Tb(2)-o['present']) < 1e-6
for T in (290, loss): c.axhline(T, color=st.DARK, lw=st.GUIDE, zorder=1.5)
c.plot(S0, Tfl(S0), **st.REFERENCE); c.plot(S0, Tb(S0), **st.FIRST); c.plot(S0, Tt(S0), **st.SECOND)
threshold = {k: 23*math.sqrt((290-loss)/o[t]) for k, t in (('beam', 'Ta_beam'), ('sheet', 'Ta_sheet'))}
for k, f, clr in (('beam', Tb, st.BLUE), ('sheet', Tt, st.RED)): c.plot(threshold[k], 290, 'o', mfc='white', mec=clr, mew=.9, ms=4.2, zorder=6)
for S in (2, 23): c.plot(S, Tb(S), 'o', color=st.BLUE, mew=0, ms=4.2, zorder=6)
for S in (2, 23): c.plot(S, Tt(S), 'o', color=st.RED, mew=0, ms=4.2, zorder=6)
c.set(xscale='log', yscale='log', xlim=(.5, 50), ylim=(10, 1e5)); c.set_xlabel('Sensitivity of the atoms (\u00b5V m$^{-1}$ Hz$^{-1/2}$)', labelpad=2); c.set_ylabel(r'$T_a$ + loss term (K)', labelpad=2)
c.set_xticks([1, 10], ['1', '10']); c.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); c.tick_params(which='major', length=2.8); c.tick_params(which='minor', length=1.5); c.tick_params(axis='x', pad=4.5)
yz(c, .56, 290*1.16, '290 K', st.DARK, ha='left', va='bottom'); yz(c, .56, loss/1.16, f'loss, {loss:.0f} K', st.DARK, ha='left', va='top')
en = dict(threshold=threshold, loss_K=loss, beam={S: Tb(S) for S in (2, 23)}, sheet={S: Tt(S) for S in (2, 23)}, base={S: Tfl(S) for S in (2, 23)}, T_fl_K_MHz=o['Ta_beam']/o['ratio']/o['B_MHz'])
(OUT/'fig5_points.json').write_text(json.dumps(en, indent=1)); print(json.dumps(en))
W_, H_ = (w-.15-cx), (ay0+4.0-by0); angle = math.degrees(math.atan2(2*H_/4, W_/2))                     # log-log slope 2
yz(c, 9.0, Tb(9.0)*1.85, 'laser beam', st.BLUE, rotation=angle, rotation_mode='anchor'); yz(c, 9.2, 440, 'light sheet', st.RED); yz(c, 12.5, Tfl(12.5)*.52, 'floor', st.DARK, rotation=angle, rotation_mode='anchor')
fig.text(.05/w, 1-.05/h, '(a)', va='top', ha='left'); fig.text(.05/w, 2.72/h, '(b)', va='top', ha='left'); fig.text((cx-1.3)/w, 1-.05/h, '(c)', va='top', ha='left')
save(fig, 'fig5_block_noise')
