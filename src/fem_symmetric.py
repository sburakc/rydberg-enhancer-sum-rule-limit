#!/usr/bin/env python3
"""Symmetric full-wave (NGSolve FEM) model with copper loss, glass loss and several ports; a generalization of src/fem_enhancer.py.

Additions to fem_enhancer.py:
  * Symmetry planes (--sim "xy", "xyz", "yz", ""): the port class is M_x even (magnetic wall), M_y odd (electric wall), M_z even (magnetic
    wall). The model reduces to 1/2^m of the structure. In the receive problem the incident plane wave is projected on the symmetry class of
    the port (signed sum of its mirror waves); since V_p is symmetric, <E_y> is IDENTICAL to that of the full model (the average over V_p of
    the other classes is zero).
  * Families: keyhole (loop-gap block with two holes; same dimensions as in fem_enhancer.py), holloway (split ring of Holloway 2022,
    optional cylindrical glass cell), pair (two blocks on the hole axis: 1 = probe, 2 = bright), dipole (block with strip dipoles).
  * Loss: complex ε for glass (--tand), impedance boundary condition for copper (--sigma > 0; Leontovich), both with e^{-iωt}.
  * Several ports: one transmit solution per port (same factorization). Extra outputs in the receive problem (center point, average along the axis).
Time factor e^{-iωt}; ∇×∇×E − k²ε_r E = iωμ0 J; spherical PML, PEC outside.
Output: results/symmetric/<name>_<mode>.json (written after each frequency point).
"""
import argparse, json, math, pathlib, time
import numpy as np

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0
FOLDER = pathlib.Path(__file__).resolve().parent.parent / "results" / "symmetric"
CHI = {0: +1.0, 1: -1.0, 2: +1.0}                      # port class: M_x even, M_y odd, M_z even
LARGE = 10.0                                           # m; half size of the cutting box


def truncation_box(occ, sim):
    Box, Pnt, X, Y, Z = occ["Box"], occ["Pnt"], occ["X"], occ["Y"], occ["Z"]
    lo = [0.0 if ch in sim else -LARGE for ch in "xyz"]
    Q = Box(Pnt(*lo), Pnt(LARGE, LARGE, LARGE))
    Q.faces.name = "far"
    if "x" in sim: Q.faces.Min(X).name = "sym_x"
    if "y" in sim: Q.faces.Min(Y).name = "sym_y"
    if "z" in sim: Q.faces.Min(Z).name = "sym_z"
    return Q


def two_hole_block(occ, Rb, Lg, g, tw, za, zb, Hextra=0.0):
    """Ring-and-slot block with two holes, z in [za, zb], center x = y = 0. Returns (metal, slot region, list of holes)."""
    Box, Pnt, Cylinder, Zax = occ["Box"], occ["Pnt"], occ["Cylinder"], occ["Z"]
    xb = Lg / 2 + Rb; H = 2 * (Rb + tw) + 2 * Hextra; xe = xb + Rb + tw; t = zb - za
    block = Box(Pnt(-xe, -H / 2, za), Pnt(xe, H / 2, zb))
    c1 = Cylinder(Pnt(-xb, 0, za - t), Zax, r=Rb, h=3 * t)
    c2 = Cylinder(Pnt(xb, 0, za - t), Zax, r=Rb, h=3 * t)
    slot = Box(Pnt(-xb, -g / 2, za), Pnt(xb, g / 2, zb))
    metal = block - (c1 + slot + c2)
    probe = slot - c1 - c2
    probe.faces.name = "gapif"; probe.faces.Min(occ["Y"]).name = "metal"; probe.faces.Max(occ["Y"]).name = "metal"
    return metal, probe, [(-xb, Rb), (xb, Rb)]


def geo_keyhole(occ, a):
    metal, probe, a._hole = two_hole_block(occ, a.Rb, a.Lg, a.g, a.tw, -a.t / 2, a.t / 2)
    if a.glass <= 0:
        return {"metal": [metal], "regions": [("gap0", probe, a.hgap, 1.0)], "ports": [("slot", "gap0", a.g)]}
    # Glass (same definition as mesh_keyhole of src/fem_enhancer.py): --closedcell 0: plates attached to the two slot faces; 1: closed cell inside the slot.
    Box, Pnt, Cylinder, Zax = occ["Box"], occ["Pnt"], occ["Cylinder"], occ["Z"]
    xb = a.Lg / 2 + a.Rb; yp = a.g / 2 - a.glass; e = a.glass if a.closedcell else 0.0
    if a.closedcell:
        vapor = Box(Pnt(-a.Lg / 2 + e, -yp, -a.t / 2 + e), Pnt(a.Lg / 2 - e, yp, a.t / 2 - e))
    else:
        c1 = Cylinder(Pnt(-xb, 0, -a.t), Zax, r=a.Rb, h=2 * a.t); c2 = Cylinder(Pnt(xb, 0, -a.t), Zax, r=a.Rb, h=2 * a.t)
        vapor = Box(Pnt(-xb, -yp, -a.t / 2), Pnt(xb, yp, a.t / 2)) - c1 - c2
    vapor.faces.name = "gapif"
    glass = probe - vapor
    return {"metal": [metal], "regions": [("gap0", vapor, a.hgap, 1.0), ("glass", glass, a.hglass if a.hglass > 0 else a.hgap, a.er)], "ports": [("vapor", "gap0", a.g - 2 * a.glass)]}


def geo_pair(occ, a):
    """Block 1 (probe): Rb, Lg, g, tw, t. Block 2 (bright): Rb2, Lg2, g2, tw2, t2. Spacing s between them (hole axes along z)."""
    T = a.t + a.s + a.t2
    z1a, z1b = -T / 2, -T / 2 + a.t; z2a, z2b = z1b + a.s, T / 2
    m1, p1, _ = two_hole_block(occ, a.Rb, a.Lg, a.g, a.tw, z1a, z1b)
    m2, p2, _ = two_hole_block(occ, a.Rb2, a.Lg2, a.g2, a.tw2, z2a, z2b, a.Hextra2)
    a._hole = None
    return {"metal": [m1, m2], "regions": [("gap0", p1, a.hgap, 1.0), ("gapb", p2, a.hgap2, 1.0)],
            "ports": [("slot1", "gap0", a.g), ("slot2", "gapb", a.g2)]}


def geo_holloway(occ, a):
    """Holloway 2022, Fig. 1: frame in the x–y plane (strip w, thickness tm in z), plates in the x–z plane (Lp × Lp, thickness tm in y),
    gap gp. The origin is the center of the gap; the plate center is aligned with the lower arm (assumption; shifted with --xlev).
    Cell (--cell 1): axis z, outer radius gp/2 (embedded in the plates by --embed: a tangent contact cannot be meshed), wall tc, length Lc."""
    Box, Pnt, Cylinder, Zax = occ["Box"], occ["Pnt"], occ["Cylinder"], occ["Z"]
    w, tm, gp, Lp = a.w_strip, a.t_metal, a.gp, a.Lp
    ya_outer = a.Wy / 2; ya_inner = ya_outer - w                 # side arms
    xlow = a.xlev + w / 2; xhigh = xlow - a.Hx             # frame x in [xhigh, xlow]
    par = []
    par.append(Box(Pnt(xhigh, -ya_outer, -tm / 2), Pnt(xhigh + w, ya_outer, tm / 2)))                    # upper arm
    for s in (+1, -1):
        y1, y2 = sorted((s * ya_inner, s * ya_outer))
        par.append(Box(Pnt(xhigh, y1, -tm / 2), Pnt(xlow, y2, tm / 2)))                             # side arm
        y1, y2 = sorted((s * (gp / 2 + tm / 2), s * ya_outer))
        par.append(Box(Pnt(xlow - w, y1, -tm / 2), Pnt(xlow, y2, tm / 2)))                         # lower arm (up to the plate)
        y1, y2 = sorted((s * gp / 2, s * (gp / 2 + tm)))
        par.append(Box(Pnt(-Lp / 2, y1, -Lp / 2), Pnt(Lp / 2, y2, Lp / 2)))                        # plate
    metal = par[0]
    for p in par[1:]:
        metal = metal + p
    metal.faces.name = "metal"; metal.faces.maxh = a.hmetal
    Y = occ["Y"]
    box = Box(Pnt(-Lp / 2, -gp / 2, -Lp / 2), Pnt(Lp / 2, gp / 2, Lp / 2))                        # volume between the plates
    box.faces.name = "gapif"
    if not a.nometal:
        box.faces.Min(Y).name = "metal"; box.faces.Max(Y).name = "metal"
    if not a.cell:
        return {"metal": [metal], "regions": [("gap0", box, a.hgap, 1.0)], "ports": [("plate_between", "gap0", gp)]}
    # Cell: outer radius gp/2 + embed, cut by the planes y = ±gp/2 (it touches the plate along a strip of width 2·sqrt(2·R·embed);
    # a tangent line contact cannot be meshed). The part under the plate (|z| <= Lp/2) and the end windows are separate solids: the contact strip is "metal" only under the plate.
    Rc = gp / 2 + a.embed; Ri = gp / 2 - a.tc
    slab = Box(Pnt(-1, -gp / 2, -1), Pnt(1, gp / 2, 1))
    cylinder = Cylinder(Pnt(0, 0, -a.Lc / 2), Zax, r=Rc, h=a.Lc) * slab
    mid = cylinder * box
    mid.faces.name = "gapif"
    if not a.nometal:
        mid.faces.Min(Y).name = "metal"; mid.faces.Max(Y).name = "metal"
    ends = cylinder - box; ends.faces.name = "gapif"
    vapor = Cylinder(Pnt(0, 0, -a.Lc / 2 + a.tc), Zax, r=Ri, h=a.Lc - 2 * a.tc); vapor.faces.name = "gapif"
    glass1 = mid - vapor
    remaining = box - mid                                   # air between the plates and outside the cell
    return {"metal": [] if a.nometal else [metal], "regions": [("gap0", vapor, a.hgap, 1.0), ("glass", glass1, a.hglass, a.er), ("glass", ends, a.hglass, a.er), ("gapd", remaining, a.hgapd, 1.0)],
            "ports": [("vapor", "gap0", gp)]}


def geo_dipole(occ, a):
    """Probe = loop-gap block with two holes (keyhole). Second resonator = strip dipole fed from the slot lips (arms along ±y),
    at the height h above the end face z = +t/2 of the block (--ndip 2: on both ends; the model is then symmetric in z).
    Arm: x in [−wa/2, wa/2], y in [g/2 + ya0, g/2 + ya0 + La], thickness ta. Post: on the slot lip, y in [g/2, g/2 + tpd], from the end face to the arm.
    Circuit: slot capacitance C1 ∥ hole inductance L1 ∥ (dipole: series R, L_d, C_d) -> two-pole ladder terminated at one end."""
    Box, Pnt = occ["Box"], occ["Pnt"]
    metal, probe, a._hole = two_hole_block(occ, a.Rb, a.Lg, a.g, a.tw, -a.t / 2, a.t / 2)
    par = []
    for extn in ((+1,) if a.ndip == 1 else (+1, -1)):
        zt = extn * a.t / 2
        z1, z2 = sorted((zt, zt + extn * (a.hd + a.ta))); z3, z4 = sorted((zt + extn * a.hd, zt + extn * (a.hd + a.ta)))
        for sy in (+1, -1):
            y1, y2 = sorted((sy * a.g / 2, sy * (a.g / 2 + a.tpd)))
            par.append(Box(Pnt(-a.wa / 2, y1, z1), Pnt(a.wa / 2, y2, z2)))                         # post
            y1, y2 = sorted((sy * a.g / 2, sy * (a.g / 2 + a.La)))
            par.append(Box(Pnt(-a.wa / 2, y1, z3), Pnt(a.wa / 2, y2, z4)))                         # arm
    for q in par:
        metal = metal + q
    return {"metal": [metal], "regions": [("gap0", probe, a.hgap, 1.0)], "ports": [("slot", "gap0", a.g)], "fine_z": a.t / 2 + 1e-7, "fine_h": a.hdip}


def build(a):
    import ngsolve as ng
    from netgen.occ import Cylinder, Box, Sphere, Pnt, X, Y, Z, Glue, OCCGeometry
    occ = {"Cylinder": Cylinder, "Box": Box, "Sphere": Sphere, "Pnt": Pnt, "X": X, "Y": Y, "Z": Z}
    G = {"keyhole": geo_keyhole, "pair": geo_pair, "holloway": geo_holloway, "dipole": geo_dipole}[a.family](occ, a)
    Q = truncation_box(occ, a.sim)
    metal = None
    if G["metal"]:
        metal = G["metal"][0]
        for m in G["metal"][1:]:
            metal = metal + m
        metal.faces.name = "metal"; metal.faces.maxh = a.hmetal
        if "fine_z" in G:                               # the dipole faces (metal faces beyond the end face) get a finer mesh
            for fc in metal.faces:
                if abs(fc.center.z) > G["fine_z"]:
                    fc.maxh = G["fine_h"]
    inner = Sphere(Pnt(0, 0, 0), a.Rd); inner.faces.name = "mid"
    outer = Sphere(Pnt(0, 0, 0), a.Rp); outer.faces.name = "outer"
    pml = outer - inner
    air = inner - metal if metal is not None else inner
    solids = []; er_table = {}
    for name, fig, h, er in G["regions"]:
        air = air - fig
    for name, fig, h, er in G["regions"]:
        s = fig * Q if a.sim else fig
        s.mat(name); s.maxh = h
        solids.append(s)
        if er != 1.0:
            er_table[name] = er
    hv = air * Q if a.sim else air
    hv.mat("air")
    pm = pml * Q if a.sim else pml
    pm.mat("pml")
    geo = OCCGeometry(Glue([hv, pm] + solids))
    mesh = ng.Mesh(geo.GenerateMesh(maxh=a.hmax, grading=a.grading))
    mesh.Curve(2)
    mesh.SetPML(ng.pml.Radial(rad=a.Rd, alpha=a.alfa * 1j, origin=(0, 0, 0)), "pml")
    snr = set(mesh.GetBoundaries())
    for needed in ([] if metal is None else ["metal"]) + ["outer"] + [f"sym_{ch}" for ch in a.sim]:
        assert needed in snr, f"no boundary with the name {needed}; available names {sorted(snr)}"
    dirichlet = "outer|sym_y" if "y" in a.sim else "outer"
    if a.sigma <= 0 and metal is not None:
        dirichlet += "|metal"
    fes = ng.HCurl(mesh, order=a.p, complex=True, dirichlet=dirichlet)
    tand = {"glass": a.tand}
    epsr = mesh.MaterialCF({name: complex(er * (1 + 1j * tand.get(name, 0.0))) for name, er in er_table.items()}, default=1.0 + 0j)
    epsr_re = mesh.MaterialCF({name: er for name, er in er_table.items()}, default=1.0)
    mult = 2 ** len(a.sim)
    ports = []
    for name, mat, d in G["ports"]:
        b = mesh.Materials(mat)
        ports.append({"name": name, "region": b, "Vp_part": ng.Integrate(ng.CF(1.0), mesh, definedon=b), "d": d})
        ports[-1]["Vp"] = mult * ports[-1]["Vp_part"]
    icmat = "air|" + "|".join(sorted(set(name for name, *_ in G["regions"])))
    return {"ng": ng, "mesh": mesh, "fes": fes, "epsr": epsr, "epsr_re": epsr_re, "ports": ports, "inner": mesh.Materials(icmat), "mult": mult,
            "glass": (mesh.Materials("glass"), er_table["glass"] * (1 + 1j * a.tand)) if "glass" in er_table else None, "region_names": [name for name, *_ in G["regions"]]}


def factor(K, a, k, w):
    ng, fes, epsr, mesh = K["ng"], K["fes"], K["epsr"], K["mesh"]
    u, v = fes.TnT()
    A = ng.BilinearForm(fes, symmetric=True)
    A += (ng.curl(u) * ng.curl(v) - k * k * epsr * u * v) * ng.dx
    if a.sigma > 0:                                     # Leontovich: n×H = (1/Z_s) E_t,  Z_s = (1 − i)/(σδ)  (e^{-iωt})
        delta = math.sqrt(2 / (w * mu0 * a.sigma)); Zs = (1 - 1j) / (a.sigma * delta)
        A += (-1j * w * mu0 / Zs) * (u.Trace() * v.Trace()) * ng.ds("metal")
    A.Assemble()
    return A, A.mat.Inverse(fes.FreeDofs(), inverse=a.solver)


def transmit(K, a, inv, gfu, w, kp, energy=True):
    ng, mesh, fes, epsr, mult = K["ng"], K["mesh"], K["fes"], K["epsr"], K["mult"]
    _, v = fes.TnT()
    Vp, d, b = kp["Vp"], kp["d"], kp["region"]
    Aport = Vp / d                                       # port cross-section; J0 = 1 → I = Aport
    Lf = ng.LinearForm(fes); Lf += 1j * w * mu0 * v[1] * ng.dx(definedon=b); Lf.Assemble()
    gfu.vec.data = inv * Lf.vec
    Ey = ng.Integrate(gfu[1], mesh, definedon=b) / kp["Vp_part"]
    Z = (-Ey * d) / Aport
    o = {"Z_re": Z.real, "Z_im": Z.imag}
    if energy:
        E2 = (ng.Norm(gfu))**2
        H2 = (ng.Norm(ng.curl(gfu)))**2 / (w * mu0)**2
        We = mult * 0.25 * eps0 * ng.Integrate(K["epsr_re"] * E2, mesh, definedon=K["inner"])
        Wm = mult * 0.25 * mu0 * ng.Integrate(H2, mesh, definedon=K["inner"])
        E2p = ng.Integrate((ng.Norm(gfu[1]))**2, mesh, definedon=b) / kp["Vp_part"]
        Hs2 = mult * ng.Integrate(ng.BoundaryFromVolumeCF(H2), mesh, ng.BND, definedon=mesh.Boundaries("metal"))
        o.update({"W_e": We, "W_m": Wm, "Ep_coherent": abs(Ey), "Ep2_meansq": E2p, "Hs2_metal": Hs2, "P_port (I=Aport)": 0.5 * Aport**2 * Z.real})
        if K["glass"] is not None:
            o["W_e_glass"] = mult * 0.25 * eps0 * ng.Integrate(K["epsr_re"] * E2, mesh, definedon=K["glass"][0])
        # coherent average field in the regions of the other ports (transfer impedance): Z_jk = −<E_y>_j d_j / I_k
        o["transfer"] = {}
        for kq in K["ports"]:
            if kq is not kp:
                Eq = ng.Integrate(gfu[1], mesh, definedon=kq["region"]) / kq["Vp_part"]
                Zq = (-Eq * kq["d"]) / Aport
                o["transfer"][kq["name"]] = [Zq.real, Zq.imag]
    return o


def einc_cf(ng, k, kh, ph, sim):
    """Plane wave projected on the symmetry class of the port (signed sum of the mirror waves)."""
    terms = [(np.array(kh, float), np.array(ph, float), 1.0)]
    for ch in sim:
        ax = "xyz".index(ch); new = []
        for kk, pp, c in terms:
            k2 = kk.copy(); k2[ax] = -k2[ax]; p2 = pp.copy(); p2[ax] = -p2[ax]
            new.append((kk, pp, 0.5 * c)); new.append((k2, p2, 0.5 * c * CHI[ax]))
        terms = new
    comp = [0, 0, 0]
    for kk, pp, c in terms:
        e = ng.exp(1j * k * (kk[0] * ng.x + kk[1] * ng.y + kk[2] * ng.z))
        for i in range(3):
            if pp[i] != 0:
                comp[i] = comp[i] + c * pp[i] * e
    return ng.CF(tuple(comp))


def recv(K, a, Amat, inv, gfu, k, kh, ph, extra_dim=False):
    """Scattered field; on the metal E_s,tangential = −E_inc,tangential; volume source k²(ε_r − 1)E_inc in the glass.
    With the impedance boundary condition (sigma > 0) the right-hand side is the residual of the incident field on the metal surface (below)."""
    ng, mesh, fes = K["ng"], K["mesh"], K["fes"]
    Einc = einc_cf(ng, k, kh, ph, a.sim)
    gfu.vec[:] = 0
    v = fes.TestFunction()
    if a.sigma <= 0:
        if "metal" in set(mesh.GetBoundaries()):
            gfu.Set(-Einc, ng.BND, definedon=mesh.Boundaries("metal"))
        r = gfu.vec.CreateVector(); r.data = -1 * (Amat * gfu.vec)
    else:
        # E = E_g + E_s. Weak form (total field, Robin condition on the metal surface) − the free-space equation satisfied by the incident field:
        # a(E_s, v) = +∮_metal [(n×∇×E_g)·v + (iωμ0/Z_s) E_g,t·v_t] dS (+ volume term of the glass); n points out of the region (into the metal).
        w = k * c0; delta = math.sqrt(2 / (w * mu0 * a.sigma)); Zs = (1 - 1j) / (a.sigma * delta)
        n = ng.specialcf.normal(3)
        curlE = einc_curl_cf(ng, k, kh, ph, a.sim)
        Lr = ng.LinearForm(fes)
        Lr += ((ng.Cross(n, curlE) * v.Trace()) + (1j * w * mu0 / Zs) * (Einc * v.Trace())) * ng.ds("metal")
        Lr.Assemble()
        r = gfu.vec.CreateVector(); r.data = Lr.vec
    if K["glass"] is not None:
        Lc = ng.LinearForm(fes); Lc += k * k * (K["glass"][1] - 1.0) * (Einc * v) * ng.dx(definedon=K["glass"][0]); Lc.Assemble()
        r.data += Lc.vec
    gfu.vec.data += inv * r
    out = {"G2": [abs(ng.Integrate(gfu[1] + Einc[1], mesh, definedon=kp["region"]) / kp["Vp_part"])**2 for kp in K["ports"]]}
    if extra_dim and a.family == "holloway":
        Et = gfu + Einc
        eps = 1e-6
        out["E_center"] = abs(Et[1](mesh(eps, eps, eps)))
        zs = np.linspace(0.02, 0.98, 13) * (a.Lp / 2 if not a.cell else (a.Lc / 2 - a.tc))
        out["E_axis_avg"] = float(np.mean([abs(Et[1](mesh(eps, eps, float(z)))) for z in zs]))
        names = [x for x in ("gap0", "glass", "gapd") if x in K["region_names"]]
        box = mesh.Materials("|".join(names))
        # coherent average over the box between the plates (|z| <= Lp/2): the part of the glass outside the box is excluded with IfPos
        ind = (ng.IfPos(a.Lp / 2 - ng.z, 1.0, 0.0) * ng.IfPos(a.Lp / 2 + ng.z, 1.0, 0.0) * ng.IfPos(a.Lp / 2 - ng.x, 1.0, 0.0) * ng.IfPos(a.Lp / 2 + ng.x, 1.0, 0.0)
               * ng.IfPos(a.gp / 2 - ng.y, 1.0, 0.0) * ng.IfPos(a.gp / 2 + ng.y, 1.0, 0.0))
        Vk = ng.Integrate(ind, mesh, definedon=box, order=4)
        out["E_box_avg"] = abs(ng.Integrate(ind * Et[1], mesh, definedon=box, order=6) / Vk)
        out["V_box_part"] = Vk
    return out


def einc_curl_cf(ng, k, kh, ph, sim):
    """Curl of the projected incident field: ∇×(p e^{ik k̂·r}) = ik (k̂ × p) e^{ik k̂·r}; mirror terms as in einc_cf."""
    terms = [(np.array(kh, float), np.array(ph, float), 1.0)]
    for ch in sim:
        ax = "xyz".index(ch); new = []
        for kk, pp, c in terms:
            k2 = kk.copy(); k2[ax] = -k2[ax]; p2 = pp.copy(); p2[ax] = -p2[ax]
            new.append((kk, pp, 0.5 * c)); new.append((k2, p2, 0.5 * c * CHI[ax]))
        terms = new
    comp = [0, 0, 0]
    for kk, pp, c in terms:
        e = ng.exp(1j * k * (kk[0] * ng.x + kk[1] * ng.y + kk[2] * ng.z)); cr = np.cross(kk, pp)
        for i in range(3):
            if cr[i] != 0:
                comp[i] = comp[i] + 1j * k * c * cr[i] * e
    return ng.CF(tuple(comp))


CANONICAL = {"+x": ((1.0, 0, 0), (0, 1.0, 0)), "-x": ((-1.0, 0, 0), (0, 1.0, 0)), "+z": ((0, 0, 1.0), (0, 1.0, 0)), "-z": ((0, 0, -1.0), (0, 1.0, 0))}


def freqs(a):
    if a.flist:
        return np.array([float(x) for x in a.flist.split(",")])
    return np.linspace(a.f1, a.f2, a.n)


def sweep(a, K=None, fl=None, extra="sweep", full=True):
    K = K if K is not None else build(a); ng, fes, mesh = K["ng"], K["fes"], K["mesh"]
    P = {k_: v_ for k_, v_ in vars(a).items() if not k_.startswith("_")}
    record = {"params": P, "ports": [{"name": kp["name"], "V_p_m3": kp["Vp"], "d_m": kp["d"]} for kp in K["ports"]],
             "ndof": fes.ndof, "nel": mesh.ne, "symmetry_mult": K["mult"], "points": []}
    print(f"ndof {fes.ndof}, ne {mesh.ne}, mult {K['mult']}, " + ", ".join(f"{kp['name']}: V_p {kp['Vp']*1e9:.3f} mm³ d {kp['d']*1e3:.3f} mm" for kp in K["ports"]), flush=True)
    route = FOLDER / f"{a.name}_{extra}.json"
    if a.dry:
        return
    gfu = ng.GridFunction(fes)
    for f in (freqs(a) if fl is None else fl):
        t0 = time.time(); w = 2 * math.pi * f; k = w / c0
        A, inv = factor(K, a, k, w)
        point = {"f_Hz": float(f), "transmit": [transmit(K, a, inv, gfu, w, kp, bool(a.energy) and full) for kp in K["ports"]]}
        if a.recv and full:
            point["recv"] = {yn: recv(K, a, A.mat, inv, gfu, k, np.array(CANONICAL[yn][0]), np.array(CANONICAL[yn][1]), True) for yn in a.dirs.split(",")}
        point["time_s"] = time.time() - t0
        record["points"].append(point)
        g0 = point["transmit"][0]
        print(f"f {f/1e9:.5f} GHz  R0 {g0['Z_re']:.4e}  X0 {g0['Z_im']:.4e}  ({point['time_s']:.1f} s)", flush=True)
        route.write_text(json.dumps(record, indent=1, default=float))
        del inv, A
    return record


def auto(a):
    """Finds the resonance by itself (port 0): (A) coarse sweep -> (B) 9 points around the largest |Z| -> single-pole fit ->
    (C) full sweep with a.n points over f0·(1 ± wide/Q). The first two stages are saved in <name>_pre.json (and _pre2.json), the last one in <name>_sweep.json."""
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "analysis"))
    from symmetric_analysis import fit_pole_n
    K = build(a)
    if a.dry:
        print("ndof", K["fes"].ndof); return
    def Zk(rec):
        f = np.array([n["f_Hz"] for n in rec["points"]])
        return f, np.array([n["transmit"][0]["Z_re"] + 1j * n["transmit"][0]["Z_im"] for n in rec["points"]])
    kA = sweep(a, K, np.linspace(a.f1, a.f2, a.ncoarse), extra="pre", full=False)
    f, Z = Zk(kA); i = int(np.argmax(np.abs(Z))); i = min(max(i, 1), len(f) - 2)
    kB = sweep(a, K, np.linspace(f[i - 1], f[i + 1], 9), extra="pre2", full=False)
    f, Z = Zk(kB); p, A, _, resid, _ = fit_pole_n(2 * math.pi * f, Z, 1)
    f0 = p[0].real / 2 / math.pi; Q = p[0].real / (-2 * p[0].imag)
    print(f"PRE: f0 {f0/1e9:.5f} GHz, Q {Q:.2f}, residual {resid:.2e}", flush=True)
    if not (f[0] < f0 < f[-1]) or Q <= 0:
        j = int(np.argmax(np.abs(Z))); f0 = f[j]; Q = max(f0 / (f[1] - f[0]) / 2, 5.0)
        print(f"PRE (fallback): f0 {f0/1e9:.5f} GHz, Q {Q:.1f}", flush=True)
    half = min(a.wide / Q, 0.2)
    sweep(a, K, np.linspace(f0 * (1 - half), f0 * (1 + half), a.n), extra="sweep", full=True)
    if a.dir_after:
        a.f0 = f0; a.flist = ""
        directions(a, K)


def dir_list(nt, nphi):
    xg, wg = np.polynomial.legendre.leggauss(nt)
    out = []
    for ct, wt in zip(xg, wg):
        st = math.sqrt(1 - ct * ct)
        for j in range(nphi):
            ph = 2 * math.pi * (j + 0.5) / nphi
            out.append((np.array([st * math.cos(ph), st * math.sin(ph), ct]), np.array([ct * math.cos(ph), ct * math.sin(ph), -st]),
                        np.array([-math.sin(ph), math.cos(ph), 0.0]), wt * (2 * math.pi / nphi)))
    return out


def directions(a, K=None):
    """nt × nphi directions × 2 polarizations at the given frequencies: reciprocity ratio and D in the canonical directions."""
    K = K if K is not None else build(a); ng, fes, mesh = K["ng"], K["fes"], K["mesh"]
    P = {k_: v_ for k_, v_ in vars(a).items() if not k_.startswith("_")}
    record = {"params": P, "ports": [{"name": kp["name"], "V_p_m3": kp["Vp"], "d_m": kp["d"]} for kp in K["ports"]], "ndof": fes.ndof, "freqs": []}
    gfu = ng.GridFunction(fes); nk = len(K["ports"])
    flist = [float(x) for x in a.flist.split(",")] if a.flist else [a.f0]
    for f in flist:
        t0 = time.time(); w = 2 * math.pi * f; k = w / c0; lam = c0 / f
        A, inv = factor(K, a, k, w)
        top = np.zeros(nk); max_ = np.zeros(nk); max_dir = [None] * nk
        for kh, th_h, ph_h, wq in dir_list(a.nt, a.nphi):
            g2 = [np.array(recv(K, a, A.mat, inv, gfu, k, kh, p)["G2"]) for p in (th_h, ph_h)]
            top += wq * (g2[0] + g2[1])
            for i in range(nk):
                m = max(g2[0][i], g2[1][i])
                if m > max_[i]:
                    max_[i] = m; max_dir[i] = kh.tolist()
        S_recv = top / (4 * math.pi)
        canon = {yn: recv(K, a, A.mat, inv, gfu, k, np.array(CANONICAL[yn][0]), np.array(CANONICAL[yn][1]))["G2"] for yn in CANONICAL}
        gd = [transmit(K, a, inv, gfu, w, kp, False) for kp in K["ports"]]
        S_trans = [g["Z_re"] * lam**2 / (math.pi * eta0 * kp["d"]**2) for g, kp in zip(gd, K["ports"])]
        o = {"f_Hz": f, "S_recv": S_recv.tolist(), "S_transmit": S_trans, "ratio_recv_transmit": [x / y for x, y in zip(S_recv, S_trans)],
             "canonical_G2": canon, "D_canonical": {yn: [g / s for g, s in zip(v, S_recv)] for yn, v in canon.items()},
             "D_max": [float(e / s) for e, s in zip(max_, S_recv)], "D_max_dir": max_dir, "Z": [[g["Z_re"], g["Z_im"]] for g in gd], "time_s": time.time() - t0}
        record["freqs"].append(o)
        print(json.dumps({k_: v_ for k_, v_ in o.items()}, default=float), flush=True)
        (FOLDER / f"{a.name}_dir.json").write_text(json.dumps(record, indent=1, default=float))
        del inv, A


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True); ap.add_argument("--family", choices=["keyhole", "pair", "holloway", "dipole"], required=True)
    ap.add_argument("--mod", choices=["sweep", "dir", "auto"], required=True); ap.add_argument("--sim", default="")
    # keyhole / block 1 of the pair
    ap.add_argument("--Rb", type=float, default=3.0e-3); ap.add_argument("--Lg", type=float, default=24e-3); ap.add_argument("--t", type=float, default=60e-3)
    ap.add_argument("--g", type=float, default=2e-3); ap.add_argument("--tw", type=float, default=2e-3)
    ap.add_argument("--glass", type=float, default=0.0); ap.add_argument("--closedcell", type=int, default=0)
    # block 2 of the pair
    ap.add_argument("--Rb2", type=float, default=6.0e-3); ap.add_argument("--Lg2", type=float, default=20e-3); ap.add_argument("--t2", type=float, default=30e-3)
    ap.add_argument("--g2", type=float, default=8e-3); ap.add_argument("--tw2", type=float, default=2e-3); ap.add_argument("--s", type=float, default=5e-3)
    ap.add_argument("--Hextra2", type=float, default=0.0); ap.add_argument("--hgap2", type=float, default=3e-3)
    # dipole
    ap.add_argument("--ndip", type=int, default=1); ap.add_argument("--La", type=float, default=21e-3); ap.add_argument("--wa", type=float, default=4e-3)
    ap.add_argument("--ta", type=float, default=1e-3); ap.add_argument("--hd", type=float, default=2e-3); ap.add_argument("--tpd", type=float, default=1e-3); ap.add_argument("--hdip", type=float, default=2e-3)
    # holloway
    ap.add_argument("--w_strip", type=float, default=1.10e-3); ap.add_argument("--t_metal", type=float, default=0.41e-3); ap.add_argument("--gp", type=float, default=10.03e-3)
    ap.add_argument("--Lp", type=float, default=12e-3); ap.add_argument("--Wy", type=float, default=15.77e-3); ap.add_argument("--Hx", type=float, default=16.40e-3)
    ap.add_argument("--nometal", type=int, default=0); ap.add_argument("--xlev", type=float, default=0.0); ap.add_argument("--cell", type=int, default=0); ap.add_argument("--tc", type=float, default=1e-3)
    ap.add_argument("--Lc", type=float, default=14e-3); ap.add_argument("--embed", type=float, default=0.06e-3); ap.add_argument("--hglass", type=float, default=1.2e-3); ap.add_argument("--hgapd", type=float, default=2.0e-3)
    # material
    ap.add_argument("--er", type=float, default=4.6); ap.add_argument("--tand", type=float, default=0.0); ap.add_argument("--sigma", type=float, default=0.0)
    # mesh, PML
    ap.add_argument("--Rd", type=float, default=62e-3); ap.add_argument("--Rp", type=float, default=112e-3); ap.add_argument("--alfa", type=float, default=1.5)
    ap.add_argument("--hmax", type=float, default=10e-3); ap.add_argument("--hgap", type=float, default=2.0e-3); ap.add_argument("--hmetal", type=float, default=4.5e-3)
    ap.add_argument("--grading", type=float, default=0.45); ap.add_argument("--p", type=int, default=2)
    # frequency
    ap.add_argument("--f1", type=float, default=3.085e9); ap.add_argument("--f2", type=float, default=3.165e9); ap.add_argument("--n", type=int, default=11)
    ap.add_argument("--flist", default=""); ap.add_argument("--f0", type=float, default=3.1253e9)
    ap.add_argument("--nt", type=int, default=6); ap.add_argument("--nphi", type=int, default=12)
    ap.add_argument("--energy", type=int, default=1); ap.add_argument("--recv", type=int, default=1); ap.add_argument("--dirs", default="+z")
    ap.add_argument("--ncoarse", type=int, default=19); ap.add_argument("--wide", type=float, default=2.0); ap.add_argument("--dir_after", type=int, default=0)
    ap.add_argument("--dry", action="store_true"); ap.add_argument("--workers", type=int, default=3, dest="worker"); ap.add_argument("--solver", default="sparsecholesky")
    a = ap.parse_args()
    FOLDER.mkdir(parents=True, exist_ok=True)
    import ngsolve as ng
    ng.SetNumThreads(a.worker)
    with ng.TaskManager():
        {"sweep": sweep, "dir": directions, "auto": auto}[a.mod](a)
