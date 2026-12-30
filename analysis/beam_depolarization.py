#!/usr/bin/env python3
"""Static depolarization factor L_0 of the laser beam (Secs. II B and III C). P = p nu(x,y) y_hat, nu = exp(-2 r^2/w0^2) (long beam, 2-D).
eps_r div grad phi = div P / eps0 ; L_0 = int nu d(phi)/dy / int nu^2.  Cases: far wall in free space (expected 1/2), PEC plates with g = 4 w0, slot of the block
(g = 2 mm, 0.4 mm glass, eps_r 4.6), and a flat weight that fills the gap (expected: 0 when the plates touch it; the parallel-plate value with glass). Two independent routes:
NGSolve 2-D, and Fourier in x + finite differences in y. Output results/beam_depolarization.json"""
import json, math, pathlib
import numpy as np, ngsolve as ng
from netgen.occ import WorkPlane, OCCGeometry, Glue, Rectangle
V = pathlib.Path(__file__).resolve().parent.parent/'results'; V.mkdir(exist_ok=True)
def fem(g, w0, glass=0., er=4.6, X=None, flat=False, h=None, p=4):
    X = X or max(12*w0, 3*g); H = g/2; part = []
    ys = [-H, -H+glass, H-glass, H] if glass else [-H, H]
    for i, (a, b) in enumerate(zip(ys[:-1], ys[1:])):
        f = WorkPlane().MoveTo(-X, a).Rectangle(2*X, b-a).Face(); f.faces.name = 'glass' if glass and i != 1 else 'empty'; part.append(f)
    s = Glue(part) if len(part) > 1 else part[0]
    for e in s.edges:
        c = e.center
        if abs(abs(c.y)-H) < 1e-9 or abs(abs(c.x)-X) < 1e-9: e.name = 'pec'
    m = ng.Mesh(OCCGeometry(s, dim=2).GenerateMesh(maxh=h or min(w0/3, g/4), grading=.5) if g < 20*w0 else OCCGeometry(s, dim=2).GenerateMesh(maxh=g/12, grading=.3))
    if g >= 20*w0:                                                                     # far wall: refine at the center
        for _ in range(6):
            m.SetRefinementFlags([any(math.hypot(*m[v].point) < 4*w0 for v in el.vertices) and False or min(math.hypot(*m[v].point) for v in el.vertices) < 5*w0 for el in m.Elements(ng.VOL)]); m.Refine()
            if m.ne > 60000: break
    F = ng.H1(m, order=p, dirichlet='pec'); u, v = F.TnT(); eps = m.MaterialCF({'glass': er}, default=1)
    nu = m.MaterialCF({'empty': 1.}, default=0) if flat else ng.exp(-2*(ng.x**2+ng.y**2)/w0**2)
    A = ng.BilinearForm(eps*ng.grad(u)*ng.grad(v)*ng.dx).Assemble(); b = ng.LinearForm(nu*ng.grad(v)[1]*ng.dx).Assemble(); f = ng.GridFunction(F)
    f.vec.data = A.mat.Inverse(F.FreeDofs(), 'sparsecholesky')*b.vec; o = 2*p+8
    return ng.Integrate(nu*ng.grad(f)[1], m, order=o)/ng.Integrate(nu*nu, m, order=o), F.ndof
def fourier(g, w0, glass=0., er=4.6, ny=2001, nk=240):
    """nu(x,y) = X(x) Y(y); for each k_x -(eps phi')' + eps k^2 phi = -(Y)' ; L_0 = int |X^|^2 int Y phi' / (int|X^|^2 int Y^2)"""
    from scipy.linalg import solve_banded
    y = np.linspace(-g/2, g/2, ny); h = y[1]-y[0]; ym = (y[1:]+y[:-1])/2; em = np.where(np.abs(ym) > g/2-glass, er, 1.) if glass else np.ones(ny-1); Y = np.exp(-2*ym**2/w0**2)
    k, wk = np.polynomial.legendre.leggauss(nk); K = 9/w0; k = (k+1)*K/2; wk = wk*K/2; Xk2 = np.exp(-(k*w0)**2/4); share = 0
    en = (em[1:]+em[:-1])/2
    for q, W, x2 in zip(k, wk, Xk2):
        D = (em[1:]+em[:-1])/h**2+en*q*q; U = -em[1:-1]/h**2; M = np.zeros((3, ny-2)); M[1] = D; M[0, 1:] = U; M[2, :-1] = U
        f = np.r_[0, solve_banded((1, 1), M, -(Y[1:]-Y[:-1])/h), 0]; share += W*x2*np.sum(Y*np.diff(f))
    return share/(np.sum(wk*Xk2)*np.sum(Y*Y)*h)
r = {}
for name, a in (('far wall (g = 60 w0)', dict(g=30., w0=.5, X=15.)), ('PEC plate g = 4 w0', dict(g=2., w0=.5)), ('slot of the block, glass 0.4 mm', dict(g=2., w0=.5, glass=.4))):
    L, n = fem(**a); q = {k_: v for k_, v in a.items() if k_ != 'X'}; F2 = fourier(**q, ny=2001 if a['g'] < 5 else 12001); r[name] = dict(fem=L, fourier=F2, ndof=n); print(name, 'FEM', round(L, 5), 'Fourier', round(F2, 5), n, flush=True)
L, n = fem(2., .5, glass=.4, flat=True, X=40.); r['flat weight, slot with glass'] = dict(fem=L, parallel_plate=1/(1+4.6*1.2/.8)); print('flat weight with glass', L, 1/(1+4.6*1.2/.8))
sa = 4.185341289958622; Bi = 10220/2657; T = lambda L0, tau=sa, Bi=Bi: (lambda t: (2*t*Bi*(1+math.sqrt(1+580/(t*Bi))), Bi*(1+math.sqrt(1+580/(t*Bi)))))(tau/(1-L0))
r['cavity minimum total (K, MHz)'] = {str(q): T(q) for q in (0., .5)}; r['cavity Q_i 700'] = {str(q): T(q, Bi=10220/700) for q in (0., .5)}; print(r['cavity minimum total (K, MHz)'], r['cavity Q_i 700'])
(V/'beam_depolarization.json').write_text(json.dumps(r, indent=1, ensure_ascii=False))
