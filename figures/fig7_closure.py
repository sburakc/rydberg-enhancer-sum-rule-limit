"""Figure 7 (Appendix A): closure of the resistance integral with frequency, N(W) = int_0^W Re Z dw / [pi d^2/(2 eps0 V_p)]; three ports with closed forms.
Input: data/enhancer/appendix_a.json. Top: N and the prediction 1 - L_0 (grey); bottom: |1 - L_0 - N|."""
from common import *
d = json.loads((ENH/'appendix_a.json').read_text())
fig = plt.figure(figsize=(W1, 8.6*CM)); a = fig.add_axes([.15, .43, .83, .555]); b = fig.add_axes([.15, .105, .83, .295], sharex=a)
for name, s, et in (('A_sphere', st.FIRST, r'sphere, $L_0=1/3$'), ('B_TEM_glass', st.SECOND, 'line, lossless glass'), ('C_TEM_Lorentz_glass', st.THIRD, 'line, dispersive glass')):
    o = d[name]; x = np.array(o['length/lambda']); N = np.array(o['N'])
    a.semilogx(x, N, label=et, **s); b.loglog(x, np.abs(o['pred']-N), **{**s, 'lw': st.STRIP})
for y in sorted({round(d[k]['pred'], 6) for k in ('A_sphere', 'B_TEM_glass')}): a.axhline(y, **st.REFERENCE)
a.plot([], [], label=r'prediction $1-L_0$', **st.REFERENCE)
a.set(ylim=(0, 1.24), ylabel=r'$N(W)$', xlim=(.02, 600)); a.tick_params(labelbottom=False)
b.set(ylim=(1e-5, 40), xlabel=r'Probe size over the wavelength at $W$', ylabel=r'$|1-L_0-N|$')
b.set_yticks([1e-4, 1e-2, 1]); b.set_yticks([1e-5, 1e-3, 1e-1], minor=True); b.tick_params(axis='y', which='minor', labelleft=False)
a.legend(loc='lower right', borderaxespad=.6, handlelength=2.4, labelspacing=.3)
for x_, s in ((a, '(a)'), (b, '(b)')): x_.text(.02, .95 if x_ is b else .97, s, transform=x_.transAxes, ha='left', va='top'); x_.tick_params(which='major', length=2.8); x_.tick_params(which='minor', length=1.5)
save(fig, 'fig7_closure')
print({k: dict(pred=d[k]['pred'], last=[d[k]['length/lambda'][-1], d[k]['N'][-1]]) for k in ('A_sphere', 'B_TEM_glass', 'C_TEM_Lorentz_glass')})
