"""Example of Sec. V G: coherent average of the field over a Gaussian beam of 1 mm diameter in the slot of the copper block with glass plates, relative to the average over the vapor region.
Receive solution (plane wave +z), 1/8 model, same setup as fem_symmetric.py. Output results/beam_field.json"""
import sys, json, math, argparse
from pathlib import Path
K0 = Path(__file__).resolve().parents[1]; (K0/'results').mkdir(exist_ok=True)
sys.path.insert(0, str(K0/'src')); sys.argv = ['x']
import numpy as np, ngsolve as ng, fem_symmetric as S
P = json.load(open(K0/'data/symmetric/loss_c0_dcu_sweep.json'))['params']; f0 = 2.6295331402385123e9
out = []
for hg, hm in ((P['hgap'], P['hmax']), (P['hgap']/2, P['hmax'])):
    a = argparse.Namespace(**{**P, 'hgap': hg, 'hmax': hm}); ng.SetNumThreads(3)
    with ng.TaskManager():
        K = S.build(a); mesh = K['mesh']; gfu = ng.GridFunction(K['fes']); w = 2*math.pi*f0; k = w/S.c0
        A, inv = S.factor(K, a, k, w); kh, ph = map(np.array, S.CANONICAL['+z'])
        S.recv(K, a, A.mat, inv, gfu, k, kh, ph); E = gfu[1] + S.einc_cf(ng, k, kh, ph, a.sim)[1]
        kp = K['ports'][0]; b = kp['region']; I = lambda c, o=8: ng.Integrate(c, mesh, definedon=b, order=o)
        V = I(ng.CF(1.0)); Ep = I(E)/V; U = abs(Ep)**2/(I(ng.Norm(E)**2)/V)
        r = dict(ndof=K['fes'].ndof, Vp_mm3=K['mult']*V*1e9, G_vapor=abs(Ep), uniformity=U, beam={})
        for w0 in (.5e-3, .3e-3):
            g = ng.exp(-2*(ng.x**2 + ng.y**2)/w0**2); N = I(g, 14); Eb = I(g*E, 14)/N
            r['beam'][f'{w0*1e3:.1f} mm'] = dict(ratio=abs(Eb/Ep), Vb_mm3=K['mult']*N**2/I(g*g, 14)*1e9)
    out.append(r); print(r, flush=True); json.dump(out, open(K0/'results/beam_field.json', 'w'), indent=1, ensure_ascii=False)
