"""Scene of Fig. 1(b): the final block, incidence along the hole axis. The front part of the upper half (y > 0, z < 0) is removed in the drawing."""
from scene3d import *


def view(size=(2600, 1900), vmax=50, outer=False, cmap=SCALE, line_w=2.4):
    d, r = read('block'); p = {k: v*1e3 for k, v in r['params'].items() if k in ('Rb', 'Lg', 't', 'g', 'tw')}; xb = p['Lg']/2+p['Rb']; xe = xb+p['Rb']+p['tw']; H = p['Rb']+p['tw']; t2 = p['t']/2
    P, T, L = d['P'], d['T'], d['L']
    for e in (0, 1): P, T, L = mirror(P, T, L, e)
    pl = scene(size); metal(pl, P, T, L, (2, 0., -1), line_w)
    X, Z, E = d['y0_X'], d['y0_Z'], d['y0_E']; xi = xb+p['Rb']; m = X[:, 0] <= xi+1e-6
    z1 = Z[0] <= 1e-3; z1 &= Z[0] >= (-48 if outer else -t2)-1e-6
    for s in (1, -1): plate(pl, s*X[np.ix_(m, z1)], np.zeros((m.sum(), z1.sum())), Z[np.ix_(m, z1)], E[np.ix_(m, z1)], vmax, cmap)
    for s in (1, -1):                                       # cut faces of the metal (y = 0 and z = 0)
        a, b = np.meshgrid([s*xi, s*xe], [-t2, 0], indexing='ij'); flat(pl, a, 0*a+.01, b)
        x = np.unique(np.r_[np.linspace(0, xb-p['Rb'], 40), xb-p['Rb']*np.cos(np.linspace(0, np.pi, 181)), xe]); da = np.sqrt(np.maximum(p['Rb']**2-(x-xb)**2, 0))
        lower = np.where(x <= xb, np.maximum(da, p['g']/2), da); flat(pl, s*np.c_[x, x], np.c_[lower, 0*x+H], np.full((len(x), 2), -.02))
    Xk, Yk, E_zcut = d['z0_X'], d['z0_Y'], d['z0_E']; dk = np.sqrt(np.maximum(p['Rb']**2-(Xk-xb)**2, 0)); inner = Yk <= np.where(Xk <= xb, np.maximum(dk, p['g']/2), dk)+.05; inner &= Xk <= xi
    m = Xk[:, 0] <= xi+.05; n = Yk[0] <= p['Rb']+.05
    for s in (1, -1): plate(pl, s*Xk[np.ix_(m, n)], Yk[np.ix_(m, n)], np.zeros((m.sum(), n.sum())), np.where(inner, E_zcut, np.nan)[np.ix_(m, n)], vmax, cmap)
    O = np.array((26, -5, -50.)); arrow3d(pl, O, O+(0, 0, 19), 'black', .34, 3.6, 1.1); arrow3d(pl, O, O+(0, 13, 0), '#d55e00', .34, 3.6, 1.1)
    im, screen = shoot(pl, (-140, 172, -235), (0, -1, -6), 15, [((-60, 240, -160), .85), ((-250, 40, -60), .28), ((40, 30, -300), .38)])
    et = {'k': screen(O+(0, 0, 19)), 'E': screen(O+(0, 13, 0)), 'root': screen(O)}
    pl.close(); return im, et, r, d
