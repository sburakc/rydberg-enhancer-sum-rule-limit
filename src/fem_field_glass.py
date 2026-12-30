"""Field of Fig. 5(a): copper block with glass plates, incidence +z, E along y, planes xy (full z), at resonance (f0 of the case dcu in loss_summary).
|E|/|E_i| on the middle plane of the slot (y = 0) and on the cut z = 0. Check: vapor average and beam average (w0 = 0.5 mm, 60 mm) against
beam_field.json of the 1/8 model. Output results/fields/glass_block.npz and glass_block.json"""
import argparse, json, math, time
from fem_field import *                                                                    # noqa: F401,F403
t0 = time.time(); ng.SetNumThreads(4); e = 1e-7; mm = 1e-3
a = argparse.Namespace(**json.loads((S/'loss_c0_dcu_sweep.json').read_text())['params']); a.sim = 'xy'; a.hgap = a.hglass = 1.0e-3; a.grading = .3; f0 = 2.6295331402385123e9      # fine mesh in the slot: smooth colors on the cuts
with ng.TaskManager():
    K, E, G, inv, A, k, gfu = solve_field('block', a, f0, '+z'); mesh = K['mesh']; kp = K['ports'][0]; b = kp['region']
    I = lambda c, o=8: ng.Integrate(c, mesh, definedon=b, order=o)
    V = I(ng.CF(1.0)); Ep = I(E[1])/V; g = ng.exp(-2*(ng.x**2+ng.y**2)/(.5*mm)**2); N = I(g, 14); Eb = I(g*E[1], 14)/N
    xs = np.linspace(0, 20*mm, 401); zs = np.linspace(-36*mm, 36*mm, 721)
    X, Z = np.meshgrid(np.where(xs < e, e, xs), np.where(np.abs(zs) < e, e, zs), indexing='ij'); y0 = sample(mesh, E, X, np.full(X.shape, e), Z)
    xk = np.linspace(0, 7*mm, 701); yk = np.linspace(0, 1.4*mm, 281); Xk, Yk = np.meshgrid(np.maximum(xk, e), np.maximum(yk, e), indexing='ij'); z0 = sample(mesh, E, Xk, Yk, np.full(Xk.shape, e))
np.savez_compressed(FIELDS/'glass_block.npz', X=X, Z=Z, y0=y0, Xk=Xk, Yk=Yk, z0=z0)
r = dict(f0_GHz=f0/1e9, ndof=K['fes'].ndof, G_vapor=abs(Ep), G_beam=abs(Eb), ratio=abs(Eb/Ep), V_vapor_mm3=K['mult']*V*1e9, max_y0=float(np.nanmax(y0)), y0_center=float(y0[0, 360]), time_s=time.time()-t0,
         eight=json.loads((ROOT/'data/beam_field.json').read_text())[-1]['beam']['0.5 mm']['ratio'], params={k: v for k, v in vars(a).items() if isinstance(v, (int, float, str))})
(FIELDS/'glass_block.json').write_text(json.dumps(r, indent=1, ensure_ascii=False)); print({k: v for k, v in r.items() if k != 'params'}); print({k: a.__dict__[k] for k in ('Lg', 't', 'g', 'Rb', 'hglass', 'er', 'tand', 'sigma') if k in a.__dict__})
