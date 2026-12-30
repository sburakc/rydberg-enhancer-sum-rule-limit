#!/usr/bin/env python3
"""Enhancer designs approaching the bound, NGSolve full wave; a generalization of src/fem_split_ring.py.

Geometry families (in all of them û = ŷ, slot field along y; PEC + vacuum; optional glass):
  lgr     : loop-gap (the split ring of fem_split_ring.py; Ri, Ro, t, g). V_p = the whole slot (one slice).
  folded  : short-circuited quarter-wave parallel plates (U shape). Plates x ∈ [0, L], z ∈ [−w/2, w/2], gap y ∈ [−g/2, g/2], thickness tp;
            short-circuit wall at x = 0. The gap is divided into slices along x (--slices: bounds relative to L). V_p choice k = the part from
            slice k to the open end (k = 0: the whole gap). --glass > 0: glass layer (ε_r) on both plates, V_p = the vacuum in the middle.
  keyhole : rectangular metal block with holes and a slot (see mesh_keyhole).
Time factor e^{-iωt}; ∇×∇×E − k²ε_r E = iωμ0 J; spherical PML, PEC outside.

At each frequency ONE factorization, then:
  transmit : uniform port current for each V_p choice → Z_k = V/I; stored energies W_e, W_m (outside the PML), ∫|H|²dS on the metal surface
             (for the copper-loss perturbation), mean-square field inside V_p.
  receive  : canonical plane waves (E = ŷ; k = +x, −x, +z) → G² = |⟨E_y⟩|² for each V_p choice.
  --mod dir: nt × nphi directions × 2 polarizations at one frequency (reciprocity check and D).
  --mod dc : low-frequency limit → L0 (static depolarization factor), from two frequencies.
Keyhole family with --glass > 0: glass on the two slot faces (--closedcell 0) or a closed cell inside the slot (--closedcell 1); V_p = the vapour
inside the glass; in the receive problem the volume source k²(ε_r − 1)E_inc of the glass is added.
The output is saved after each frequency point: results/enhancer/<name>_<mode>.json
Run: python src/fem_enhancer.py --name b1 --family folded --mod sweep --L 22e-3 --w 25e-3 --g 2e-3 --f1 2.4e9 --f2 3.6e9 --n 13
"""
import argparse, json, math, pathlib, time
import numpy as np

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0
FOLDER = pathlib.Path(__file__).resolve().parent.parent / "results" / "enhancer"


def mesh_lgr(ng, occ, a):
    Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry = occ
    ann = Cylinder(Pnt(0, 0, -a.t / 2), Z, r=a.Ro, h=a.t) - Cylinder(Pnt(0, 0, -a.t / 2), Z, r=a.Ri, h=a.t)
    box = Box(Pnt(0.5 * a.Ri, -a.g / 2, -a.t), Pnt(1.5 * a.Ro, a.g / 2, a.t))
    ring = ann - box
    ring.faces.name = "metal"; ring.faces.maxh = a.hmetal
    probe = ann * box
    probe.faces.name = "gapif"
    probe.faces.Min(Y).name = "metal"; probe.faces.Max(Y).name = "metal"
    probe.mat("gap0"); probe.maxh = a.hgap
    inner = Sphere(Pnt(0, 0, 0), a.Rd); inner.faces.name = "mid"
    outer = Sphere(Pnt(0, 0, 0), a.Rp); outer.faces.name = "outer"
    pml = outer - inner; pml.mat("pml")
    air = inner - ring - probe; air.mat("air")
    return OCCGeometry(Glue([air, pml, probe])), 1


def mesh_folded(ng, occ, a):
    Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry = occ
    from netgen.occ import X
    x0 = -a.L / 2                                       # keep the centre of the structure near the origin
    upper = Box(Pnt(x0, a.g / 2, -a.w / 2), Pnt(x0 + a.L, a.g / 2 + a.tp, a.w / 2))
    lower = Box(Pnt(x0, -a.g / 2 - a.tp, -a.w / 2), Pnt(x0 + a.L, -a.g / 2, a.w / 2))
    wall = Box(Pnt(x0 - a.tp, -a.g / 2 - a.tp, -a.w / 2), Pnt(x0, a.g / 2 + a.tp, a.w / 2))
    metal = upper + lower + wall
    metal.faces.name = "metal"; metal.faces.maxh = a.hmetal
    bound = [float(s) for s in a.slices.split(",")]
    assert abs(bound[0]) < 1e-12 and abs(bound[-1] - 1) < 1e-12
    parts = []; yp = a.g / 2 - a.glass
    for i in range(len(bound) - 1):
        xa, xb = x0 + bound[i] * a.L, x0 + bound[i + 1] * a.L
        p = Box(Pnt(xa, -yp, -a.w / 2), Pnt(xb, yp, a.w / 2))
        p.faces.name = "gapif"
        if a.glass == 0:
            p.faces.Min(Y).name = "metal"; p.faces.Max(Y).name = "metal"
        if i == 0:
            p.faces.Min(X).name = "metal"
        p.mat(f"gap{i}"); p.maxh = a.hgap
        parts.append(p)
    if a.glass > 0:
        for s in (+1, -1):
            ya, yb = (yp, a.g / 2) if s > 0 else (-a.g / 2, -yp)
            cb = Box(Pnt(x0, ya, -a.w / 2), Pnt(x0 + a.L, yb, a.w / 2))
            cb.faces.name = "gapif"
            (cb.faces.Max(Y) if s > 0 else cb.faces.Min(Y)).name = "metal"
            cb.faces.Min(X).name = "metal"
            cb.mat("glass"); cb.maxh = a.hgap
            parts.append(cb)
    inner = Sphere(Pnt(0, 0, 0), a.Rd); inner.faces.name = "mid"
    outer = Sphere(Pnt(0, 0, 0), a.Rp); outer.faces.name = "outer"
    pml = outer - inner; pml.mat("pml")
    air = inner - metal
    for p in parts:
        air = air - p
    air.mat("air")
    return OCCGeometry(Glue([air, pml] + parts)), len(bound) - 1


def mesh_keyhole(ng, occ, a):
    """Keyhole / loop-gap, rectangular block: hole(s) of radius Rb along z + a slot of width g between them (or up to the outer face).
    nholes = 2: two holes, the slot between them (two rings, one slot); nholes = 1: one hole, the slot opens to the outer face at x = +Lg/2.
    V_p = the part of the slot outside the holes (length ≈ Lg), one slice."""
    Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry = occ
    Rb1, Rb2, Lg, tw = a.Rb, (a.Rb2 if a.Rb2 > 0 else a.Rb), a.Lg, a.tw
    xb1 = -Lg / 2 - Rb1; xb2 = Lg / 2 + Rb2
    H = 2 * (max(Rb1, Rb2 if a.nholes == 2 else 0) + tw)
    xs = xb1 - Rb1 - tw; xe = (xb2 + Rb2 + tw) if a.nholes == 2 else Lg / 2
    shift = -(xs + xe) / 2                              # centre of the structure at the origin
    block = Box(Pnt(xs + shift, -H / 2, -a.t / 2), Pnt(xe + shift, H / 2, a.t / 2))
    c1 = Cylinder(Pnt(xb1 + shift, 0, -a.t), Z, r=Rb1, h=2 * a.t)
    slot = Box(Pnt(xb1 + shift, -a.g / 2, -a.t / 2), Pnt((xb2 if a.nholes == 2 else xe + 1e-3) + shift, a.g / 2, a.t / 2))
    notch = c1 + slot
    if a.nholes == 2:
        c2 = Cylinder(Pnt(xb2 + shift, 0, -a.t), Z, r=Rb2, h=2 * a.t); notch = notch + c2
    metal = block - notch
    metal.faces.name = "metal"; metal.faces.maxh = a.hmetal
    probe = Box(Pnt(xb1 + shift, -a.g / 2, -a.t / 2), Pnt((xb2 if a.nholes == 2 else xe) + shift, a.g / 2, a.t / 2)) - c1
    if a.nholes == 2:
        probe = probe - c2
    a._hole = [(xb1 + shift, Rb1)] + ([(xb2 + shift, Rb2)] if a.nholes == 2 else [])   # hole axes (for the electric energy share)
    inner = Sphere(Pnt(0, 0, 0), a.Rd); inner.faces.name = "mid"
    outer = Sphere(Pnt(0, 0, 0), a.Rp); outer.faces.name = "outer"
    pml = outer - inner; pml.mat("pml")
    air = inner - metal - probe; air.mat("air")
    if a.glass > 0:
        # Glass. The whole slot is the 'cell' region; the vapour (V_p) is the box inside the glass.
        # --closedcell 0: only two glass plates attached to the two slot faces (cell longer than the slot; end walls outside the slot),
        # --closedcell 1: closed cell with all six walls inside the slot (end walls in x and z as thick as the glass).
        assert a.nholes == 2
        yp = a.g / 2 - a.glass; e = a.glass if a.closedcell else 0.0
        if a.closedcell:
            vapor = Box(Pnt(-Lg / 2 + e, -yp, -a.t / 2 + e), Pnt(Lg / 2 - e, yp, a.t / 2 - e))
        else:
            vapor = Box(Pnt(xb1 + shift, -yp, -a.t / 2), Pnt(xb2 + shift, yp, a.t / 2)) - c1 - c2
        glass = probe - vapor
        glass.faces.name = "gapif"; glass.faces.Min(Y).name = "metal"; glass.faces.Max(Y).name = "metal"
        glass.mat("glass"); glass.maxh = a.hglass if a.hglass > 0 else a.hgap
        vapor.faces.name = "gapif"; vapor.mat("gap0"); vapor.maxh = a.hgap
        return OCCGeometry(Glue([air, pml, vapor, glass])), 1
    probe.faces.name = "gapif"
    probe.faces.Min(Y).name = "metal"; probe.faces.Max(Y).name = "metal"
    probe.mat("gap0"); probe.maxh = a.hgap
    return OCCGeometry(Glue([air, pml, probe])), 1


def build(a):
    import ngsolve as ng
    from netgen.occ import Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry
    occ = (Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry)
    geo, nd = {"lgr": mesh_lgr, "folded": mesh_folded, "keyhole": mesh_keyhole}[a.family](ng, occ, a)
    mesh = ng.Mesh(geo.GenerateMesh(maxh=a.hmax, grading=a.grading))
    mesh.Curve(2)
    mesh.SetPML(ng.pml.Radial(rad=a.Rd, alpha=a.alfa * 1j, origin=(0, 0, 0)), "pml")
    fes = ng.HCurl(mesh, order=a.p, complex=True, dirichlet="metal|outer")
    epsr = mesh.MaterialCF({"glass": a.er}, default=1.0)
    region = [mesh.Materials("|".join(f"gap{i}" for i in range(k, nd))) for k in range(nd)]
    Vp = [ng.Integrate(ng.CF(1.0), mesh, definedon=b) for b in region]
    d = a.g - 2 * a.glass
    inner = "air|glass|" + "|".join(f"gap{i}" for i in range(nd))
    return ng, mesh, fes, epsr, region, Vp, d, mesh.Materials(inner), nd


def factor(ng, fes, epsr, k, solver):
    u, v = fes.TnT()
    A = ng.BilinearForm(fes, symmetric=True)
    A += (ng.curl(u) * ng.curl(v) - k * k * epsr * u * v) * ng.dx
    A.Assemble()
    return A, A.mat.Inverse(fes.FreeDofs(), inverse=solver)


def transmit(ng, mesh, fes, epsr, inv, gfu, w, region_k, Vp_k, d, inner, a, energy=True):
    _, v = fes.TnT()
    Aport = Vp_k / d                                    # port cross-section; J0 = 1 → I = Aport
    Lf = ng.LinearForm(fes); Lf += 1j * w * mu0 * v[1] * ng.dx(definedon=region_k); Lf.Assemble()
    gfu.vec.data = inv * Lf.vec
    Ey = ng.Integrate(gfu[1], mesh, definedon=region_k) / Vp_k
    Z = (-Ey * d) / Aport
    o = {"Z_re": Z.real, "Z_im": Z.imag}
    if energy:
        E2 = (ng.Norm(gfu))**2
        H2 = (ng.Norm(ng.curl(gfu)))**2 / (w * mu0)**2
        We = 0.25 * eps0 * ng.Integrate(epsr * E2, mesh, definedon=inner)
        Wm = 0.25 * mu0 * ng.Integrate(H2, mesh, definedon=inner)
        E2p = ng.Integrate((ng.Norm(gfu[1]))**2, mesh, definedon=region_k) / Vp_k
        Hs2 = ng.Integrate(ng.BoundaryFromVolumeCF(H2), mesh, ng.BND, definedon=mesh.Boundaries("metal"))
        if getattr(a, "_hole", None):
            ind = sum(ng.IfPos(R * R - ((ng.x - xc)**2 + ng.y**2), 1.0, 0.0) for xc, R in a._hole) * ng.IfPos(a.t / 2 - ng.sqrt(ng.z * ng.z), 1.0, 0.0)
            o["W_e_hole"] = 0.25 * eps0 * ng.Integrate(ind * E2, mesh, definedon=mesh.Materials("air"), order=6)
            if a.glass > 0:
                o["W_e_glass"] = 0.25 * eps0 * ng.Integrate(epsr * E2, mesh, definedon=mesh.Materials("glass"))
        o.update({"W_e": We, "W_m": Wm, "Ep_coherent": abs(Ey), "Ep2_meansq": E2p, "Hs2_metal": Hs2,
                  "P_port (I=Aport)": 0.5 * Aport**2 * Z.real})
    return o


def recv(ng, mesh, fes, Amat, inv, gfu, k, kh, ph, region, Vp, glass=None):
    """Scattered field: ∇×∇×E_s − k²ε_r E_s = k²(ε_r − 1)E_inc (volume source in the glass; glass = (region, ε_r) or None)."""
    eikr = ng.exp(1j * k * (kh[0] * ng.x + kh[1] * ng.y + kh[2] * ng.z))
    Einc = ng.CF((ph[0] * eikr, ph[1] * eikr, ph[2] * eikr))
    gfu.vec[:] = 0
    gfu.Set(-Einc, ng.BND, definedon=mesh.Boundaries("metal"))
    r = gfu.vec.CreateVector(); r.data = -1 * (Amat * gfu.vec)
    if glass is not None:
        v = fes.TestFunction()
        Lc = ng.LinearForm(fes); Lc += k * k * (glass[1] - 1.0) * (Einc * v) * ng.dx(definedon=glass[0]); Lc.Assemble()
        r.data += Lc.vec
    gfu.vec.data += inv * r
    return [abs(ng.Integrate(gfu[1] + Einc[1], mesh, definedon=b) / V)**2 for b, V in zip(region, Vp)]


CANONICAL = {"+x": ((1.0, 0, 0), (0, 1.0, 0)), "-x": ((-1.0, 0, 0), (0, 1.0, 0)), "+z": ((0, 0, 1.0), (0, 1.0, 0))}


def sweep(a, K=None, freqs=None, full=True, extra=None):
    ng, mesh, fes, epsr, region, Vp, d, inner, nd = K if K is not None else build(a)
    record = {"params": vars(a), "V_p_m3": Vp, "d_m": d, "ndof": fes.ndof, "nel": mesh.ne, "points": []}
    if extra:
        record.update(extra)
    print(f"ndof {fes.ndof}, ne {mesh.ne}, slices {nd}, V_p(0) {Vp[0]*1e9:.3f} mm³, d {d*1e3:.3f} mm", flush=True)
    if a.dry:
        return
    gfu = ng.GridFunction(fes)
    route = FOLDER / (f"{a.name}_sweep.json" if full else f"{a.name}_pre.json")
    for f in (np.linspace(a.f1, a.f2, a.n) if freqs is None else freqs):
        t0 = time.time(); w = 2 * math.pi * f; k = w / c0
        A, inv = factor(ng, fes, epsr, k, a.solver)
        point = {"f_Hz": f, "transmit": [transmit(ng, mesh, fes, epsr, inv, gfu, w, region[i], Vp[i], d, inner, a, a.energy and full) for i in range(nd)]}
        if a.recv and (a.glass == 0 or a.family == "keyhole") and full:
            glass_mat = (mesh.Materials("glass"), a.er) if a.glass > 0 else None
            point["recv_G2"] = {name: recv(ng, mesh, fes, A.mat, inv, gfu, k, np.array(kh), np.array(ph), region, Vp, glass_mat)
                                for name, (kh, ph) in CANONICAL.items()}
        point["time_s"] = time.time() - t0
        record["points"].append(point)
        g0 = point["transmit"][0]
        print(f"f {f/1e9:.5f} GHz  R0 {g0['Z_re']:.4e}  X0 {g0['Z_im']:.4e}  ({point['time_s']:.1f} s)", flush=True)
        route.write_text(json.dumps(record, indent=1, default=float))
        del inv, A
    return record


def auto(a):
    """Finds the resonance itself: (A) coarse sweep (Z only) → (B) 9 points around the largest |Z| → pole fit →
    (C) full sweep with a.n points in f0·(1 ± wide/Q) (energy + receive). The first two stages go to <name>_pre.json, the last one to <name>_sweep.json."""
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "analysis"))
    from split_ring_analysis import pole_fit
    K = build(a)
    if a.dry:
        print("ndof", K[2].ndof); return
    def Zk(rec):
        f = np.array([n["f_Hz"] for n in rec["points"]])
        Z = np.array([n["transmit"][0]["Z_re"] + 1j * n["transmit"][0]["Z_im"] for n in rec["points"]])
        return f, Z
    kA = sweep(a, K, np.linspace(a.f1, a.f2, a.ncoarse), full=False)
    f, Z = Zk(kA); i = int(np.argmax(np.abs(Z))); i = min(max(i, 1), len(f) - 2)
    kB = sweep(a, K, np.linspace(f[i - 1], f[i + 1], 9), full=False)
    f, Z = Zk(kB); p, _, art = pole_fit(2 * math.pi * f, Z)
    f0 = p.real / 2 / math.pi; Q = p.real / (-2 * p.imag)
    print(f"PRE: f0 {f0/1e9:.5f} GHz, Q {Q:.2f}, residual {art:.2e}", flush=True)
    if not (f[0] < f0 < f[-1]) or Q <= 0:              # if the fit failed, fall back to the point of largest |Z|
        j = int(np.argmax(np.abs(Z))); f0 = f[j]; Q = max(f0 / (f[1] - f[0]) / 2, 5.0)
        print(f"PRE (fallback): f0 {f0/1e9:.5f} GHz, Q {Q:.1f}", flush=True)
    half = min(a.wide / Q, 0.2)
    sweep(a, K, np.linspace(f0 * (1 - half), f0 * (1 + half), a.n), full=True, extra={"pre": {"f0_Hz": f0, "Q": Q}})


def dirs(nt, nphi):
    xg, wg = np.polynomial.legendre.leggauss(nt)
    out = []
    for ct, wt in zip(xg, wg):
        st = math.sqrt(1 - ct * ct)
        for j in range(nphi):
            ph = 2 * math.pi * (j + 0.5) / nphi
            out.append((np.array([st * math.cos(ph), st * math.sin(ph), ct]), np.array([ct * math.cos(ph), ct * math.sin(ph), -st]),
                        np.array([-math.sin(ph), math.cos(ph), 0.0]), wt * (2 * math.pi / nphi)))
    return out


def dir_(a):
    ng, mesh, fes, epsr, region, Vp, d, inner, nd = build(a)
    f = a.f0; w = 2 * math.pi * f; k = w / c0; lam = c0 / f
    A, inv = factor(ng, fes, epsr, k, a.solver)
    gfu = ng.GridFunction(fes)
    record = {"params": vars(a), "V_p_m3": Vp, "d_m": d, "f_Hz": f, "ndof": fes.ndof, "dirs": []}
    top = np.zeros(nd)
    glass_mat = (mesh.Materials("glass"), a.er) if (a.glass > 0 and a.family == "keyhole") else None
    for kh, th_h, ph_h, wq in dirs(a.nt, a.nphi):
        g2 = [recv(ng, mesh, fes, A.mat, inv, gfu, k, kh, p, region, Vp, glass_mat) for p in (th_h, ph_h)]
        top += wq * (np.array(g2[0]) + np.array(g2[1]))
        record["dirs"].append({"k": kh.tolist(), "G2_theta": g2[0], "G2_phi": g2[1], "w": wq})
    record["S_recv"] = (top / (4 * math.pi)).tolist()
    record["canonical_G2"] = {name: recv(ng, mesh, fes, A.mat, inv, gfu, k, np.array(kh), np.array(ph), region, Vp, glass_mat) for name, (kh, ph) in CANONICAL.items()}
    gd = [transmit(ng, mesh, fes, epsr, inv, gfu, w, region[i], Vp[i], d, inner, a, False) for i in range(nd)]
    record["S_transmit"] = [g["Z_re"] * lam**2 / (math.pi * eta0 * d**2) for g in gd]
    record["ratio_recv_transmit"] = [x / y for x, y in zip(record["S_recv"], record["S_transmit"])]
    record["D_canonical (from the receive pattern)"] = {name: [g / s for g, s in zip(v, record["S_recv"])] for name, v in record["canonical_G2"].items()}
    print(json.dumps({k_: v_ for k_, v_ in record.items() if k_ not in ("dirs", "params")}, indent=1, default=float))
    (FOLDER / f"{a.name}_dir.json").write_text(json.dumps(record, indent=1, default=float))


def dc(a):
    """Low-frequency limit: Z → i/(ωC0) − iωL (e^{-iωt}). 1/C0 and L from two frequencies; L0 = C_∞/C0, C_∞ = ε0 V_p/d². <name>_dc.json"""
    ng, mesh, fes, epsr, region, Vp, d, inner, nd = build(a)
    gfu = ng.GridFunction(fes); record = {"params": vars(a), "V_p_m3": Vp, "d_m": d, "ndof": fes.ndof, "points": []}
    for f in (a.fdc, 2 * a.fdc):
        w = 2 * math.pi * f
        A, inv = factor(ng, fes, epsr, w / c0, a.solver)
        g = transmit(ng, mesh, fes, epsr, inv, gfu, w, region[0], Vp[0], d, inner, a, False)
        record["points"].append({"f_Hz": f, **g}); del inv, A
    (w1, x1), (w2, x2) = [(2 * math.pi * n["f_Hz"], n["Z_im"]) for n in record["points"]]
    # x·ω = 1/C0 − ω²L
    L = (x1 * w1 - x2 * w2) / (w2**2 - w1**2); invC0 = x1 * w1 + w1**2 * L
    Cinf = eps0 * Vp[0] / d**2
    record.update({"1/C0": invC0, "L_H": L, "C_inf_F": Cinf, "L0": invC0 * Cinf,
                  "L0 (1-D prediction, glass)": (1 / (1 + a.er * d / (2 * a.glass)) if a.glass > 0 else 0.0)})
    print(json.dumps({k_: v_ for k_, v_ in record.items() if k_ != "params"}, indent=1, default=float))
    (FOLDER / f"{a.name}_dc.json").write_text(json.dumps(record, indent=1, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True); ap.add_argument("--family", choices=["lgr", "folded", "keyhole"], required=True)
    ap.add_argument("--mod", choices=["sweep", "dir", "auto", "dc"], required=True)
    ap.add_argument("--Ri", type=float, default=8e-3); ap.add_argument("--Ro", type=float, default=12e-3); ap.add_argument("--t", type=float, default=4e-3)
    ap.add_argument("--Rb", type=float, default=5e-3); ap.add_argument("--Rb2", type=float, default=0.0); ap.add_argument("--Lg", type=float, default=12e-3)
    ap.add_argument("--tw", type=float, default=2e-3); ap.add_argument("--nholes", type=int, default=2)
    ap.add_argument("--L", type=float, default=22e-3); ap.add_argument("--w", type=float, default=25e-3); ap.add_argument("--tp", type=float, default=1e-3)
    ap.add_argument("--g", type=float, default=2e-3); ap.add_argument("--slices", default="0,0.15,0.3,0.45,0.6,0.8,1")
    ap.add_argument("--glass", type=float, default=0.0); ap.add_argument("--er", type=float, default=4.6)
    ap.add_argument("--closedcell", type=int, default=0); ap.add_argument("--hglass", type=float, default=0.0); ap.add_argument("--fdc", type=float, default=0.15e9)
    ap.add_argument("--Rd", type=float, default=45e-3); ap.add_argument("--Rp", type=float, default=80e-3); ap.add_argument("--alfa", type=float, default=3.0)
    ap.add_argument("--hmax", type=float, default=9e-3); ap.add_argument("--hgap", type=float, default=1.2e-3); ap.add_argument("--hmetal", type=float, default=3e-3)
    ap.add_argument("--grading", type=float, default=0.3); ap.add_argument("--p", type=int, default=2)
    ap.add_argument("--f1", type=float, default=2.4e9); ap.add_argument("--f2", type=float, default=3.6e9); ap.add_argument("--n", type=int, default=13)
    ap.add_argument("--f0", type=float, default=3e9); ap.add_argument("--nt", type=int, default=6); ap.add_argument("--nphi", type=int, default=12)
    ap.add_argument("--energy", action="store_true", default=True); ap.add_argument("--recv", action="store_true", default=True)
    ap.add_argument("--dry", action="store_true"); ap.add_argument("--ncoarse", type=int, default=25); ap.add_argument("--wide", type=float, default=2.0)
    ap.add_argument("--workers", type=int, default=4, dest="worker"); ap.add_argument("--solver", default="sparsecholesky")
    a = ap.parse_args()
    FOLDER.mkdir(parents=True, exist_ok=True)
    import ngsolve as ng
    ng.SetNumThreads(a.worker)
    with ng.TaskManager():
        {"sweep": sweep, "dir": dir_, "auto": auto, "dc": dc}[a.mod](a)
