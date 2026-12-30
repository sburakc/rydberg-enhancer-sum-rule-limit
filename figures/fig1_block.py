"""Figure 1: (a) loop-gap block, dimensioned oblique view (front face to scale, depth at 30 degrees and half length);
(b) computed FEM field |E|/|E_i| of the same block at its receive resonance (src/fem_field.py block -> data/fields/block.npz, fig1_scene.py)."""
import math
from common import *
from matplotlib.patches import Polygon, FancyArrowPatch, PathPatch
from matplotlib.path import Path
import scenes, scene3d
P = json.loads((ENH/'k4_mesh2_pml_sweep.json').read_text())['params']; lam = json.loads((ENH/'analysis.json').read_text())['k4_mesh2_pml_sweep.json']['choices'][0]['lam0_mm']*1e-3
g, Lg, t, Rb, tw = (P[k]/lam for k in ('g', 'Lg', 't', 'Rb', 'tw')); VMAX = 50
fig = plt.figure(figsize=(W2, 4.75*CM)); FS = 8; w, h = 17., 4.75
# ---- (a): all coordinates in cm; s = 10.6 cm / lambda_0
a = fig.add_axes([0, 0, 8.9/w, 1]); a.axis('off'); s = 10.6; a.set_xlim(-3.60, -3.60+8.9); a.set_ylim(-1.86, -1.86+h)
X, Y, xb, R, G = (s*q for q in (2*(Lg/2+2*Rb+tw), 2*(Rb+tw), Lg/2+Rb, Rb, g)); dz = np.array([math.cos(math.pi/6), .5])*.5*t*s
f3 = lambda x: f'{x:.3f}'
arc = lambda cx, p, q: np.c_[cx+R*np.cos(np.radians(np.linspace(p, q, 60))), R*np.sin(np.radians(np.linspace(p, q, 60)))]
a0 = math.degrees(math.asin(G/2/R)); dx = R*math.cos(math.radians(a0)); empty = np.vstack([arc(-xb, a0, 360-a0), arc(xb, -180+a0, 180-a0)])
outer = np.array([(-X/2, -Y/2), (X/2, -Y/2), (X/2, Y/2), (-X/2, Y/2)])
a.add_patch(Polygon([outer[3], outer[2], outer[2]+dz, outer[3]+dz], fc='.93', ec='k', lw=.6, zorder=1)); a.add_patch(Polygon([outer[1], outer[1]+dz, outer[2]+dz, outer[2]], fc='.72', ec='k', lw=.6, zorder=1))
code = [Path.MOVETO]+[Path.LINETO]*3+[Path.CLOSEPOLY]+[Path.MOVETO]+[Path.LINETO]*(len(empty)-1)+[Path.CLOSEPOLY]
a.add_patch(PathPatch(Path(np.vstack([outer, outer[:1], empty[::-1], empty[-1:]]), code), fc='.86', ec='k', lw=.6, zorder=3)); a.add_patch(Polygon(empty, fc='.45', ec='none', zorder=2))
a.add_patch(Polygon([(-xb+dx, -G/2), (xb-dx, -G/2), (xb-dx, G/2), (-xb+dx, G/2)], fc=st.BLUE, ec='none', zorder=4))
for y in (-G/2, G/2): a.plot([-xb+dx, xb-dx], [y, y], color='k', lw=.6, zorder=5)
a.text(-.62, -(G/2+Y/2)/2, r'$V_p$', ha='center', va='center', fontsize=FS, color=st.BLUE, zorder=5)
def arrow(p, q, clr='k', st_='-|>', lw=.6, ms=5): a.add_patch(FancyArrowPatch(p, q, arrowstyle=st_, mutation_scale=ms, lw=lw, color=clr, shrinkA=0, shrinkB=0, zorder=10))
def ext_line(p, q): a.plot([p[0], q[0]], [p[1], q[1]], color='.4', lw=.6, zorder=7)
put_text = lambda x, y, m, ha='center', va='center', **k: a.text(x, y, m, ha=ha, va=va, fontsize=FS, zorder=9, **k)
y1, y2 = -Y/2-.24, -Y/2-.80
for q in (-1, 1): ext_line((q*Lg*s/2, -G/2-.05), (q*Lg*s/2, y1-.07)); ext_line((q*X/2, -Y/2), (q*X/2, y2-.07))
arrow((-Lg*s/2, y1), (Lg*s/2, y1), st_='<|-|>'); put_text(0, y1-.09, rf'$L_g={f3(Lg)}\lambda_0$', va='top')
arrow((-X/2, y2), (X/2, y2), st_='<|-|>'); put_text(0, y2-.09, rf'${f3(X/s)}\lambda_0$', va='top')
xs = -X/2-.24; ext_line((-X/2, -Y/2), (xs-.07, -Y/2)); ext_line((-X/2, Y/2), (xs-.07, Y/2)); arrow((xs, -Y/2), (xs, Y/2), st_='<|-|>'); put_text(xs-.09, 0, rf'${f3(Y/s)}\lambda_0$', ha='right')
arrow((-.10, Y/2+.37), (-.10, G/2)); arrow((-.10, -G/2-.36), (-.10, -G/2)); put_text(-.10, Y/2+.47, rf'$g={f3(g)}\lambda_0$', va='bottom')
m_ = np.array([-xb, 0.]); u_ = np.array([math.cos(math.radians(92)), math.sin(math.radians(92))]); arrow(m_, m_+R*u_, 'w'); a.plot(*m_, 'o', color='w', ms=1.8, mew=0, zorder=10); ext_line(m_+R*u_, (-1.70, 1.42)); put_text(-1.70, 1.55, rf'bore $R_b={f3(Rb)}\lambda_0$', va='bottom')
n = np.array([.5, -math.cos(math.pi/6)])*.24; ext_line(outer[1], outer[1]+n*1.3); ext_line(outer[1]+dz, outer[1]+dz+n*1.3); arrow(outer[1]+n, outer[1]+dz+n, st_='<|-|>')
q = outer[1]+dz/2+n*1.55; put_text(q[0], q[1], rf'$t={f3(t)}\lambda_0$', ha='left', va='top')
arrow((.62, -G/2-.04), (.62, G/2+.30), st.RED, lw=.9, ms=6); put_text(.79, G/2+.23, r'$\hat{\mathbf{u}}$', ha='left', color=st.RED)
o = np.array([-3.40, .74]); arrow(o, o+np.array([math.cos(math.pi/6), .5])*.85, lw=.9, ms=7); arrow(o, o+(0, .8), st.RED, lw=.9, ms=7)
put_text(o[0]+.80, o[1]+.42, r'$\mathbf{k}$', ha='left'); put_text(o[0]+.14, o[1]+.78, r'$\mathbf{E}_i$', ha='left', color=st.RED)
q = outer[3]+dz*.62+(X/2, 0); put_text(q[0], q[1], 'metal block')
# ---- (b)
im, et, r = scenes.view('fig1', VMAX); assert abs(r['G_Vp_avg']-42.6) < .15, r['G_Vp_avg']
filled = np.where((im < 252).any(2)); x0, x1, y0, y1_ = filled[1].min(), filled[1].max(), filled[0].min(), filled[0].max(); margin = 12
gw = 6.7; b = fig.add_axes([9.05/w, .02/h, gw/w, 4.45/h]); b.imshow(im, interpolation='lanczos'); b.axis('off'); b.set_xlim(x0-margin, x1+margin); b.set_ylim(y1_+margin, y0-margin); b.set_anchor('C')
pt = (x1-x0)/(gw/2.54*72)
b.text(et['k'][0]+3*pt, et['k'][1]+10*pt, r'$\mathbf{k}$', fontsize=FS, ha='center', va='center'); b.text(et['E'][0]+5*pt, et['E'][1]+3*pt, r'$\mathbf{E}_i$', fontsize=FS, color=st.RED, ha='left', va='center')
ca = fig.add_axes([15.85/w, .85/h, .2/w, 2.9/h]); c = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(0, VMAX), scene3d.SCALE), cax=ca, ticks=range(0, VMAX+1, 10))
c.set_label(r'$|\mathbf{E}|/|\mathbf{E}_i|$', labelpad=4); ca.tick_params(length=2, pad=2, direction='out'); c.outline.set_linewidth(.6)
fig.text(.08/w, 1-.1/h, '(a)', va='top', ha='left'); fig.text(9.0/w, 1-.1/h, '(b)', va='top', ha='left')
save(fig, 'fig1_block')
print({k: v for k, v in r.items() if k != 'params'}, dict(g=g, Lg=Lg, t=t, Rb=Rb, X=X/s, Y=Y/s), im.shape, (x0, x1, y0, y1_))
