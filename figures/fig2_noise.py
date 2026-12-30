"""Figure 2: floor of the noise temperature set by the enhancer, T_fl = slope x B (half-power band B of the enhancer).
Input: data/numbers_3.json -> noise (Tfl_K_MHz, Ta_K_MHz); atomic bandwidths from numbers/reference/numbers_2.tex (\\baLo, \\baHi).
Blue: split ring, orange: waveguide cavity (solid: enhancer, dashed: floor of its beams); dark: floor of the cell of Jing 2020."""
import re
from common import *
g = {r['name']: r for r in numbers()['noise']}; hr, ji = g['Split ring'], g['Superheterodyne cell']; wg = g['Waveguide cavity']
mk = dict(re.findall(r'\\newcommand\{\\(\w+)\}\{([^}]*)\}', (K/'numbers/reference/numbers_2.tex').read_text())); lo, hi = float(mk['baLo']), float(mk['baHi'])
hfk = 6.62607015e-34*10e9/1.380649e-23
X, Y = (1e-2, 1e2), (1e-1, 1e8); B = np.array(X)
fig = plt.figure(figsize=(W1, 7.8*CM)); a = fig.add_axes([.152, .135, .812, .848])
a.axvspan(lo, hi, color='#ececec', lw=0, zorder=0)
for T in (290, 100, hfk):
    a.axhline(T, color=st.DARK, lw=st.GUIDE, zorder=1)
a.plot(B, hr['Ta_K_MHz']*B, **st.FIRST)
a.plot(B, hr['Tfl_K_MHz']*B, color=st.BLUE, lw=st.THICK, ls=st.SECOND.get('ls', st.SECOND.get('linestyle', '--')), zorder=3)
a.plot(B, ji['Tfl_K_MHz']*B, **st.THIRD)
Bi, Bw, Bh = 10220/2657, 10220*(1/2657+1/1690), 1309/(3**.5*32)                              # loss band of the cavity; bands of the two enhancers themselves (rows 3 and 2 of Table IV)
a.plot([Bi, X[1]], wg['Ta_K_MHz']*np.array([Bi, X[1]]), color=st.RED, lw=st.THICK, zorder=3); a.plot([X[0], Bi], wg['Ta_K_MHz']*np.array([X[0], Bi]), color=st.RED, lw=st.THICK, ls=(0, (1, 1.4)), zorder=3)
a.plot(Bw, wg['Ta_K_MHz']*Bw, 'o', color=st.RED, mew=0, ms=4.2, zorder=6); a.plot(Bh, hr['Ta_K_MHz']*Bh, 'o', color=st.BLUE, mew=0, ms=4.2, zorder=6)
a.plot(B, wg['Tfl_K_MHz']*B, **st.SECOND)
a.set(xscale='log', yscale='log', xlim=X, ylim=Y, xlabel=r'Bandwidth $B$ of the enhancer (MHz)', ylabel=r'Noise temperature $T_a$ (K)')
from matplotlib.ticker import LogLocator, NullFormatter
a.yaxis.set_major_locator(LogLocator(base=100, numticks=20)); a.yaxis.set_minor_locator(LogLocator(base=10, numticks=20)); a.yaxis.set_minor_formatter(NullFormatter())
a.tick_params(which='major', length=3); a.tick_params(axis='x', pad=5.5); a.tick_params(which='minor', length=1.6)
w, h = np.array(fig.get_size_inches())*[a.get_position().width, a.get_position().height]
angle = np.degrees(np.arctan2(h/9, w/4))
def along(slope, b, s, clr, upper):
    # text parallel to the curve; above > 0: above the line (pt)
    n = np.array([-np.sin(np.radians(angle)), np.cos(np.radians(angle))])*upper
    a.annotate(s, (b, slope*b), xytext=n, textcoords='offset points', rotation=angle, rotation_mode='anchor', ha='center', va='center', color=clr, fontsize=8)
along(hr['Ta_K_MHz'], .1, 'split ring', st.BLUE, 7.8)
along(hr['Tfl_K_MHz'], 18, 'floor of the ring', st.BLUE, -8.2)
along(wg['Ta_K_MHz'], 30, 'waveguide cavity', st.RED, 8.4)
along(wg['Tfl_K_MHz'], 1.55, 'floor of the cavity', st.RED, 8.2)
along(ji['Tfl_K_MHz'], 4.4, 'floor of the bare cell', st.DARK, -8.2)
a.annotate('290 K', (X[0], 290), xytext=(4, 4.5), textcoords='offset points', fontsize=8, va='bottom', ha='left', color=st.DARK)
a.annotate('100 K', (X[0], 100), xytext=(4, -2.6), textcoords='offset points', fontsize=8, va='top', ha='left', color=st.DARK)
a.annotate(rf'$hf/k_B={hfk:.2f}$ K at 10 GHz', (X[1], hfk), xytext=(-4, -4), textcoords='offset points', fontsize=8, va='top', ha='right', color=st.DARK)
a.text(np.sqrt(lo*hi), 3.0e7, 'atomic bandwidth', fontsize=8, ha='center', va='center', color=st.DARK)
save(fig, 'fig2_noise')
print(dict(hr=(hr['Tfl_K_MHz'], hr['Ta_K_MHz']), wg=(wg['Tfl_K_MHz'], wg['Ta_K_MHz']), ji=ji['Tfl_K_MHz'], angle=angle))
