"""Computed fields of Figs. 1(b) and 4(a): the solver fem_symmetric.py is used again with symmetry planes that suit the incident wave (the sum of the mirror waves
is the incident wave itself, so the field is the full field). The surface mesh of the metal and |E|/|E_i| on planar cuts go to results/fields/<name>.npz, the checks to <name>.json.
  block: the final block (k4), incidence +z (hole axis), E along y, planes xy; frequency = receive peak (single-pole fit).
  two  : block + strip dipoles on both ends (g4), incidence +x (main direction), E along y, planes yz; frequency = center of the half-power band (two_resonator_summary.json, mesh 3)."""
import argparse, json, math, pathlib, sys, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(HERE)); import fem_symmetric as fs                                 # noqa: E402,E702
FIELDS = ROOT/'results/fields'; FIELDS.mkdir(parents=True, exist_ok=True)
import ngsolve as ng                                                                      # noqa: E402
S = ROOT/'data/symmetric'


def surface(mesh, name, N=3):
    """curved surface of the boundary elements: N^2 sub-triangles for each triangle, and the edge lines (N+1 points)"""
    b = [(i/N, j/N) for i in range(N+1) for j in range(N+1-i)]; no = {q: k for k, q in enumerate((i, j) for i in range(N+1) for j in range(N+1-i))}
    tri = [(no[i, j], no[i+1, j], no[i, j+1]) for i in range(N) for j in range(N-i)]+[(no[i+1, j], no[i+1, j+1], no[i, j+1]) for i in range(N) for j in range(N-i-1)]
    edges = [[no[i, 0] for i in range(N+1)], [no[0, j] for j in range(N+1)], [no[i, N-i] for i in range(N+1)]]
    P, T, L = [], [], []; n = 0
    for el in mesh.Elements(ng.BND):
        if el.mat != name: continue
        tr = mesh.GetTrafo(el); P += [tr(*q).point for q in b]; T += [[n+k for k in t] for t in tri]; L += [[n+k for k in s] for s in edges]; n += len(b)
    return np.array(P), np.array(T), np.array(L)


def solve_field(name, a, f, dir_):
    K = fs.build(a); w = 2*math.pi*f; k = w/fs.c0; gfu = ng.GridFunction(K['fes']); A, inv = fs.factor(K, a, k, w)
    kh, ph = (np.array(q) for q in fs.CANONICAL[dir_]); G = math.sqrt(fs.recv(K, a, A.mat, inv, gfu, k, kh, ph)['G2'][0])
    return K, gfu+fs.einc_cf(ng, k, kh, ph, a.sim), G, inv, A, k, gfu


def sample(mesh, E, X, Y, Z):
    mp = mesh(X.ravel(), Y.ravel(), Z.ravel()); ok = mp['nr'] >= 0; o = np.full(X.size, np.nan); o[ok] = np.sqrt((np.abs(E(mp[ok]))**2).sum(-1)); return o.reshape(X.shape)


def main(which):
    t0 = time.time()
    if which == 'block':
        a = argparse.Namespace(**json.loads((S/'k4_eighth_sweep.json').read_text())['params']); a.sim = 'xy'; a.glass, a.closedcell = 0.0, 0; a.hgap = 1.1e-3; dir_ = '+z'      # fine mesh in the slot: smooth colors on the cuts
        K = fs.build(a); fl = np.linspace(3.110e9, 3.142e9, 9); g = []; gfu = ng.GridFunction(K['fes'])
        for f in fl:
            w = 2*math.pi*f; A, inv = fs.factor(K, a, w/fs.c0, w); g.append(fs.recv(K, a, A.mat, inv, gfu, w/fs.c0, *(np.array(q) for q in fs.CANONICAL[dir_]))['G2'][0]); del inv, A
        p = np.polyfit((fl-fl.mean())/1e9, 1/np.array(g), 2); f0 = fl.mean()-1e9*p[1]/2/p[0]          # 1/G^2 of a single pole is a parabola
        print('sweep G', np.sqrt(g).round(3), 'f0', f0/1e9, flush=True)
    else:
        a = argparse.Namespace(**json.loads((S/'s_mesh3_sweep.json').read_text())['params']); a.sim = 'yz'; a.hgap = 1.2e-3; dir_ = '+x'
        o = json.loads((S/'two_resonator_summary.json').read_text())['mesh']['mesh 3']; f0 = (o['f_lower_GHz']+o['f_upper_GHz'])/2*1e9
    K, E, G, inv, A, k, gfu = solve_field(which, a, f0, dir_); mesh = K['mesh']; V = K['ports'][0]
    avg = abs(ng.Integrate(E[1], mesh, definedon=V['region'])/V['Vp_part']); rms = math.sqrt(ng.Integrate(ng.Norm(E)**2, mesh, definedon=V['region']).real/V['Vp_part'])
    P, T, L = surface(mesh, 'metal'); e = 1e-7; mm = 1e-3
    d = dict(P=P, T=T, L=L)
    # plane y = 0 (middle of the slot): open region of the block |x| < 18 mm, and outside
    xs = np.linspace(0 if which == 'block' else -34*mm, 34*mm, 341 if which == 'block' else 681); zs = np.linspace(-48*mm, 48*mm, 961) if which == 'block' else np.linspace(0, 48*mm, 481)
    X, Z = np.meshgrid(np.where(np.abs(xs) < e, e, xs), np.where(np.abs(zs) < e, e, zs), indexing='ij'); d.update(y0_X=X, y0_Z=Z, y0_E=sample(mesh, E, X, np.full(X.shape, e), Z))
    if which == 'block':                                                                   # cross-section z = 0
        X, Y = np.meshgrid(np.linspace(0, 30*mm, 601), np.linspace(0, 16*mm, 641), indexing='ij'); X, Y = np.maximum(X, e), np.maximum(Y, e)
        d.update(z0_X=X, z0_Y=Y, z0_E=sample(mesh, E, X, Y, np.full(X.shape, e)))
    else:                                                                                 # cross-section x = 0: strip dipoles and slot
        Y, Z = np.meshgrid(np.linspace(0, 34*mm, 681), np.linspace(0, 48*mm, 961), indexing='ij'); Y, Z = np.maximum(Y, e), np.maximum(Z, e)
        d.update(x0_Y=Y, x0_Z=Z, x0_E=sample(mesh, E, np.full(Y.shape, e), Y, Z))
    np.savez_compressed(FIELDS/f'{which}.npz', **d)
    r = dict(f0_GHz=f0/1e9, lam_mm=fs.c0/f0*1e3, **{'dir': dir_}, sim=a.sim, ndof=K['fes'].ndof, nel=mesh.ne, Vp_mm3=V['Vp']*1e9, G_Vp_avg=G, G_check=avg, E_rms_avg=rms, time_s=time.time()-t0,
             max_y0_slot=float(np.nanmax(d['y0_E'])))
    r['params'] = {q: getattr(a, q, None) for q in ('Rb', 'Lg', 't', 'g', 'tw', 'La', 'wa', 'ta', 'hd', 'tpd', 'hmax', 'hgap', 'hmetal', 'grading', 'Rd', 'Rp', 'p')}
    if which == 'two':
        n = json.loads((S/'s_mesh3_sweep.json').read_text())['points']; r['G_1/8 model (interpolated)'] = float(np.interp(f0, [q['f_Hz'] for q in n], [math.sqrt(q['recv']['+x']['G2'][0]) for q in n]))
    (FIELDS/f'{which}.json').write_text(json.dumps(r, indent=1, ensure_ascii=False)); print(json.dumps(r, ensure_ascii=False))


if __name__ == '__main__':
    ng.SetNumThreads(4)
    with ng.TaskManager(): main(sys.argv[1])
