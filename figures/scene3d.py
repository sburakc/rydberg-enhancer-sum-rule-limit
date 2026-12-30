"""3-D view of a computed FEM field (PyVista): metal surface (the mesh lines are those of the surface mesh of the solution), |E|/|E_i| on the cut planes. Unit of length mm.
view(...) -> (image, screen): screen(point) gives the image pixel; the labels are added with matplotlib as vector graphics."""
import json, pathlib
import numpy as np
try:
    import pyvista as pv
except ImportError:            # the color scale is still available; the stored views are used
    pv = None
from matplotlib.colors import LinearSegmentedColormap
HERE = pathlib.Path(__file__).resolve().parent; FIELDS = HERE.parent/'data/fields'
GREY, CUTCLR, MESHCLR, DIPOLE = '#cfd4db', '#9aa1ab', '#4a4f57', '#8d99a8'
# sequential color scale that starts from the light end: |E| ~ 0 close to white, peak dark
SCALE = LinearSegmentedColormap.from_list('field', ['#fffdf0', '#ffeda0', '#fed976', '#feb24c', '#fd8d3c', '#fc4e2a', '#e31a1c', '#bd0026', '#800026'])


def read(name):
    d = dict(np.load(FIELDS/f'{name}.npz')); r = json.loads((FIELDS/f'{name}.json').read_text())
    for k in d:
        if k == 'P' or k[-2:] in ('_X', '_Y', '_Z'): d[k] = d[k]*1e3
    return d, r


def mirror(P, T, L, axis):
    """mirror images in one symmetry plane (triangle and edge lists together)"""
    Q = P.copy(); Q[:, axis] *= -1; n = len(P); return np.vstack([P, Q]), np.vstack([T, T[:, ::-1]+n]), np.vstack([L, L+n])


def polydata(P, T): return pv.PolyData(P, np.hstack([np.full((len(T), 1), 3), T]).ravel())
def line(P, L):
    m = pv.PolyData(); m.points = P; m.lines = np.hstack([np.full((len(L), 1), L.shape[1]), L]).ravel(); return m


def metal(pl, P, T, L, cut, line_w=2.4, zd=None):
    """cut = (axis, value, direction): in the half y > 0 only the side axis*direction < value*direction is kept; the half y < 0 is complete. zd: the part |z| > zd (dipoles) is dark grey."""
    yT, yL = P[T][:, :, 1].mean(1), P[L][:, :, 1].mean(1); cut_axis, deg, dir_ = cut; n = np.eye(3)[cut_axis]*dir_; o = np.eye(3)[cut_axis]*deg
    for lower in (True, False):
        s, c = polydata(P, T[(yT < 0) == lower]), line(P, L[(yL <= 1e-6) == lower])
        if not lower: s, c = s.clip(n, origin=o, invert=True), c.clip(n, origin=o, invert=True)
        s = pv.PolyData(s.points, s.faces) if isinstance(s, pv.PolyData) else s.extract_surface()
        par = [(s, GREY)]
        if zd is not None:
            q = np.abs(s.cell_centers().points[:, 2]) > zd; par = [(s.extract_cells(~q), GREY), (s.extract_cells(q), DIPOLE)]
        for x, clr in par: pl.add_mesh(x, color=clr, ambient=.38, diffuse=.62, specular=.18, specular_power=18, smooth_shading=False)
        pl.add_mesh(c, color=MESHCLR, line_width=line_w, lighting=False, opacity=.75)


def plate(pl, X, Y, Z, E, vmax, cmap=SCALE):
    g = pv.StructuredGrid(X, Y, Z); g['E'] = E.ravel(order='F'); g = g.threshold(-1, scalars='E')
    pl.add_mesh(g, scalars='E', cmap=cmap, clim=(0, vmax), show_scalar_bar=False, lighting=False)


def flat(pl, X, Y, Z, clr=CUTCLR, **k): pl.add_mesh(pv.StructuredGrid(X, Y, Z), color=clr, lighting=False, **k)


def arrow3d(pl, a, b, clr, r=.38, start=3.6, rb=1.15):
    a, b = np.array(a, float), np.array(b, float); u = (b-a)/np.linalg.norm(b-a)
    pl.add_mesh(pv.Cylinder(center=(a+b-start*u)/2, direction=u, radius=r, height=np.linalg.norm(b-a)-start, resolution=40), color=clr, lighting=False)
    pl.add_mesh(pv.Cone(center=b-start*u/2, direction=u, height=start, radius=rb, resolution=40), color=clr, lighting=False)


def scene(size):
    pl = pv.Plotter(off_screen=True, window_size=size, lighting='none'); pl.set_background('white'); return pl


def shoot(pl, location, focus, angle, light):
    pl.camera_position = [location, focus, (0, 1, 0)]; pl.camera.view_angle = angle
    for p, s in light: pl.add_light(pv.Light(position=p, focal_point=focus, intensity=s))
    pl.enable_anti_aliasing('ssaa'); im = pl.screenshot(None, return_img=True)
    def screen(P):
        r = pl.renderer; r.SetWorldPoint(*P, 1.0); r.WorldToDisplay(); q = r.GetDisplayPoint(); return q[0]*im.shape[1]/pl.window_size[0], im.shape[0]-q[1]*im.shape[0]/pl.window_size[1]
    return im, screen
