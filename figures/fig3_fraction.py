"""Figure 3: (a) ratio to the limit (pole share rho) against the slot width g/lambda_0; (b) receive curve of the design of Fig. 1, incidence along the hole axis.
Input: data/enhancer/analysis.json, data/enhancer/k4_mesh2_pml_sweep.json (+z).
(a) blue solid + squares: loop-gap block (Lg 20, t 60 mm series, V_p = the whole slot); red dashed: plates, outer 70%; dark: plates, whole gap."""
from common import *
NAME, DIR = 'k4_mesh2_pml', '+z'
an = json.loads((ENH/'analysis.json').read_text())
block = sorted((o['choices'][0]['g/lam0'], o['choices'][0]['rho_pole']) for k, o in an.items() if o['family'] == 'keyhole' and '_Lg20_t60' in k)
plate = lambda n: sorted((s['g/lam0'], s['rho_pole']) for k, o in an.items() if o['family'] == 'folded' and k.startswith(('b2f_', 'b4_', 'b5_', 'b6_', 'b7_')) for s in o['choices'] if s['k'] == n)
o = an[f'{NAME}_sweep.json']['choices'][0]
fig = plt.figure(figsize=(W1, 10.2*CM)); a = fig.add_axes([.148, .475, .812, .515]); b = fig.add_axes([.148, .09, .812, .285])
a.axhline(1, color=st.DARK, lw=st.GUIDE, zorder=1); a.text(.0785, 1.012, 'limit', ha='right', va='bottom', fontsize=8, color=st.DARK)
a.plot(*zip(*block), marker='s', mew=.5, **{**st.FIRST, 'zorder': 8}, label='loop-gap block, whole slot')
a.plot(*zip(*plate(3)), marker='o', **st.SECOND, label='plate, outer 70% of the gap')
a.plot(*zip(*plate(0)), marker='o', mfc='white', **st.THIRD, label='plate, whole gap')
a.plot(o['g/lam0'], o['rho_pole'], '*', ms=4.8, color='k', mew=.5, zorder=7, label='design of Fig. 1')
a.set(xlim=(0, .08), ylim=(0, 1.16), xlabel=r'Width $g/\lambda_0$ of the slot or of the plate gap', ylabel='Fraction of the limit')
h_, l_ = a.get_legend_handles_labels(); a.legend(loc='lower left', borderaxespad=.6, handlelength=2.4, labelspacing=.3)
d = json.loads((ENH/f'{NAME}_sweep.json').read_text()); e = o['curve'][DIR]; f0, Q = o['f0_GHz']*1e9, o['Q']
f = np.array([n['f_Hz'] for n in d['points']]); g2 = np.array([n['recv_G2'][DIR][0] for n in d['points']])/e['G2_peak']
lor = lambda x: 1/(1+(2*Q*(x-f0)/f0)**2); ff = np.linspace(f[0], f[-1], 500)
b.plot((ff/f0-1)*100, lor(ff), **st.FIRST, label='single pole')
b.plot((f/f0-1)*100, g2, 'o', mfc='white', mec=st.RED, mew=.9, zorder=5, label='full wave')
b.set(xlim=(-2.05, 2.05), xticks=np.arange(-2, 2.1), ylim=(0, 1.1), xlabel=r'$(f-f_0)/f_0$ (%)', ylabel=r'$G^2/G^2_\mathrm{max}$'); b.legend(loc='upper right', borderaxespad=.5, handlelength=1.8)
for x, s, y in ((a, '(a)', .975), (b, '(b)', .945)): x.text(.02, y, s, transform=x.transAxes, ha='left', va='top'); x.tick_params(length=2.5); x.tick_params(axis='x', pad=6)
save(fig, 'fig3_fraction')
print(dict(block=block, plate70=plate(3), plate_full=plate(0), star=(o['g/lam0'], o['rho_pole']), f0=f0, Q=Q, G_peak=e['G2_peak']**.5, en_large_diff_pct=float(100*np.abs(g2-lor(f)).max())))
