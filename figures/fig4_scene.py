"""Scene of Fig. 4(a): block + strip dipoles on both end faces, incidence +x (main direction), E along y, band center. The part x > 1 mm, y > 0 of the block is removed in the drawing;
|E|/|E_i| on the middle plane of the slot is visible, the dipoles and posts are complete. View from +x, +y, +z."""
from scene3d import *


def view(size=(2600, 2300), vmax=50, line_w=2.2):
    d, r = read('two'); p = {k: v*1e3 for k, v in r['params'].items() if k in ('Rb', 'Lg', 't', 'g', 'tw', 'La', 'wa', 'ta', 'hd', 'tpd')}
    xb = p['Lg']/2+p['Rb']; xi = xb+p['Rb']; xe = xi+p['tw']; H = p['Rb']+p['tw']; t2 = p['t']/2; wa = p['wa']/2
    P, T, L = d['P'], d['T'], d['L']
    for e in (1, 2): P, T, L = mirror(P, T, L, e)
    pl = scene(size); metal(pl, P, T, L, (0, wa+1e-4, 1), line_w, t2+1e-3)
    X, Z, E = d['y0_X'], d['y0_Z'], d['y0_E']; m = (X[:, 0] >= -xi-1e-6) & (X[:, 0] <= xi+1e-6); n = Z[0] <= t2+1e-6
    for s in (1, -1): plate(pl, X[np.ix_(m, n)], np.zeros((m.sum(), n.sum())), s*Z[np.ix_(m, n)], E[np.ix_(m, n)], vmax)
    a, b = np.meshgrid([xi, xe], [-t2, t2], indexing='ij'); flat(pl, a, 0*a+.01, b)                      # cut face of the right wall (y = 0)
    a, b = np.meshgrid([p['g']/2, H], [-t2, t2], indexing='ij'); flat(pl, 0*a+wa+.01, a, b)              # cut face x = 1 mm
    O = np.array((-18, -23.5, 32.5)); arrow3d(pl, O, O+(12.5, 0, 0), 'black', .34, 3.4, 1.05); arrow3d(pl, O, O+(0, 10, 0), '#d55e00', .34, 3.4, 1.05)
    im, screen = shoot(pl, (165, 150, 235), (0, 0, 0), 17, [((160, 240, 60), .80), ((250, 40, 60), .22), ((-20, 40, 300), .42)])
    z0, z1, y0, y1 = t2+p['hd'], t2+p['hd']+p['ta'], p['g']/2, p['g']/2+p['La']
    zz = -(t2+p['hd']+p['ta'])                                                              # the arm length is marked on the rear dipole, the height at the lower end and the width at the upper end of the front dipole
    et = {'k': screen(O+(12.5, 0, 0)), 'E': screen(O+(0, 10, 0)), 'root': screen(O), 'arm': [screen((x, y, zz)) for y in (y0, y1) for x in (wa+.8, wa+6, wa+7)],
          'h': [screen((wa, y, z)) for z, y_ in ((t2, -H-.4), (z0, -y1-.6)) for y in (y_, -y1-3, -y1-4.2)], 'w': [screen((x, y, z1)) for x in (-wa, wa) for y in (y1+.6, y1+3, y1+4)], 'slot': screen((8, 0, 0))}
    pl.close(); return im, et, r


if __name__ == '__main__':
    import sys; from PIL import Image
    im, et, r = view((1300, 1150)); Image.fromarray(im).save(sys.argv[1]); print(et)
