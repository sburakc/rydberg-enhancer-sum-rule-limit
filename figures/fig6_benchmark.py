"""Figure 6: published enhancers, share of the applicable limit (left axis, %) and remaining margin (right axis, dB).
Input: data/numbers_3.json -> benchmark (same order of rows as Table IV).
Filled circle: measurement, open square: simulation, pale: indicative rows, bar: range of the definition of Q, star: FEM split ring (with D = 1.5)."""
from common import *
d = numbers()['benchmark']; clr = {'GHz': st.BLUE, 'VHF': st.RED, 'HF': st.RED}
# positions of the numbers (pt), set by hand
ofs = {1: (-5, 0), 2: (.2, 5), 3: (5, -2), 4: (-5, -1.5), 5: (-5, -3.0), 6: (5, -2.5), 7: (-5, -2.5), 8: (-5.6, -.5), 9: (5, -2.5), 10: (5.5, -2.5), 11: (5, -2.5), 12: (5.5, -2.5), 13: (5.5, -2.5), 14: (5, -2.5)}
fig = plt.figure(figsize=(W1, 8.6*CM)); a = fig.add_axes([.142, .117, .722, .87])
a.axhline(100, **{**st.REFERENCE}); a.text(8.5e-3, 145, 'limit', fontsize=8, color=st.DARK, va='bottom')
KAY = {1: .78, 8: .88}                                                                 # two overlapping markers are shifted to the left (stated in the caption)
for n, r in enumerate(d['rows'], 1):
    fx = r['f_GHz']*KAY.get(n, 1)
    c, al, y = clr[r['regime']], 1 if r['group'] == 'K' else .5, (r['lo']*r['hi'])**.5
    if r['hi']/r['lo'] > 1.01: a.errorbar(fx, y, yerr=[[y-r['lo']], [r['hi']-y]], fmt='none', ecolor=c, elinewidth=.6, capsize=2.6 if r['hi']/r['lo'] > 1.4 else 0, capthick=.6, alpha=al, zorder=2.6)
    a.plot(fx, y, 'o' if r['kind'] == 'M' else 's', mfc=c if r['kind'] == 'M' else 'white', mec=c, mew=.9, alpha=al, zorder=3)
    a.annotate(str(n), (fx, y), xytext=ofs[n], textcoords='offset points', fontsize=8, ha='left' if ofs[n][0] > 0 else 'right', va='baseline')
a.plot(d['fem']['f_GHz'], d['fem']['ratio'], '*', color='k', ms=7, mec='white', mew=.5, zorder=5)
a.set(xscale='log', yscale='log', xlim=(7e-3, 30), ylim=(1e-6, 1e3), xlabel='Frequency (GHz)', ylabel='Fraction of the limit (%)')
a.set_xticks([1e-2, 1e-1, 1, 10], ['0.01', '0.1', '1', '10']); a.set_yticks([10.**k for k in range(-6, 4)], minor=False); a.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
a.set_yticks([10.**k for k in range(-6, 3)])
c = a.twinx(); c.set(yscale='log', ylim=a.get_ylim(), ylabel='Headroom (dB)'); t = [10.**k for k in range(-6, 3)]
c.set_yticks(t, [f'{-10*k+20:.0f}' for k in range(-6, 3)]); c.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
for q, mk, kw in (('measured', 'o', {}), ('simulated', 's', dict(mfc='white')), ('indicative rows', 'o', dict(alpha=.5))): a.plot([], [], mk, color=st.DARK, label=q, **kw)
a.plot([], [], '*', color='k', ms=7, label='split ring of Sec. IV')
a.legend(loc='lower right', borderaxespad=.7, handletextpad=.4, labelspacing=.35)
for x in (a, c): x.tick_params(which='major', length=2.8); x.tick_params(which='minor', length=1.5)
a.tick_params(axis='x', pad=4.5)
save(fig, 'fig6_benchmark')
print({n: (r['name'], r['f_GHz'], round(r['lo'], 5), round(r['hi'], 5)) for n, r in enumerate(d['rows'], 1)}, d['fem'])
