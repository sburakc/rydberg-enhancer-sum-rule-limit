#!/usr/bin/env python3
"""Independent full-wave (NGSolve FEM) check of the bound on a split-ring resonator.

Structure: thick PEC ring (inner radius Ri, outer radius Ro, height t) with a slot of width g along y on the +x side (split ring, SRR).
Probe volume V_p = slot volume (ring ∩ |y| < g/2); atomic dipole direction û = ŷ (slot field). Optional: glass (ε_r) walls inside the slot,
then V_p is only the vacuum in the middle.
Time factor e^{-iωt} (NGSolve PML convention). Equation ∇×∇×E − k²ε_r E = iωμ0 J. Outer boundary: spherical PML, PEC outside.

Three tests (all on the same mesh):
  sweep : TRANSMIT. Uniform current J = J0·ŷ in the slot (probe port). Z(ω) = V/I, V = −(1/A)∫_Vp E_y dV, I = J0·A, A = V_p/d, d = g_p.
          By reciprocity, the direction-averaged enhancement summed over two polarizations is S(ω) = R(ω)·λ²/(π·η0·d²) (lossless: R = R_rad).
          Bode resistance integral (short circuit through the ring at DC → 1/C0 = 0): ∫0^∞ R dω = π/(2 C∞), C∞ = ε0 V_p/d²
          → share used by one resonance ρ = ∫_res R dω / [π d²/(2 ε0 V_p)]. For a single Lorentzian ρ = S_peak·FBW / [λ³/(2π² V_p)].
  dir   : RECEIVE at one frequency (resonance). Gauss–Legendre(cosθ) × uniform φ directions × 2 polarizations of plane waves → G² = |⟨E_y⟩_Vp|²/|E_i|²;
          the direction average (1/4π)∮ Σ_pol G² dΩ is compared with S of the transmit test (independent check of the reciprocity step).
  recv  : RECEIVE, frequency sweep, canonical incidence (k̂ = +x̂, E = ŷ, H = ẑ): G(f), FBW_G, G²·FBW ↔ D·λ³/(2π² V_p), D = G²/S (partial directivity).
Also: at resonance V_eff = 2W/(ε0 |⟨E_y⟩|²) (W = 2W_e, energy in air + slot + glass, PML excluded) → single-mode formula G²·FBW = D λ³/(2π² V_eff).
Output (saved after each step): results/fem/<name>_<mode>.json
Run: python src/fem_split_ring.py --name srr_g2 --mod sweep --f1 2e9 --f2 5e9 --n 31
Not included: conductor loss (PEC), loss of the cell glass, laser crossing volume; Bode integral up to ∞ (only the resonance share ρ).
"""
import argparse, json, math, pathlib, time
import numpy as np
from netgen.occ import Cylinder, Box, Sphere, Pnt, Z, Y, Glue, OCCGeometry
import ngsolve as ng
from ngsolve import x, y, z, CF, exp, curl, dx, Integrate, InnerProduct, Conj

c0 = 299792458.0; mu0 = 4e-7 * math.pi; eps0 = 1 / (mu0 * c0**2); eta0 = mu0 * c0
FOLDER = pathlib.Path(__file__).resolve().parent.parent / "results" / "fem"
FOLDER.mkdir(parents=True, exist_ok=True)
PML_ALFA = [3.0]
SOLVER = ["umfpack"]


def mesh_build(Ri, Ro, t, g, Rd, Rp, hmax, hgap, hring, glass=0.0, er=1.0):
    ann = Cylinder(Pnt(0, 0, -t / 2), Z, r=Ro, h=t) - Cylinder(Pnt(0, 0, -t / 2), Z, r=Ri, h=t)
    box = Box(Pnt(0.5 * Ri, -g / 2, -t), Pnt(1.5 * Ro, g / 2, t))
    ring = ann - box
    ring.faces.name = "metal"
    ring.faces.maxh = hring
    parts = []
    if glass > 0:   # two glass walls in the slot (attached to the PEC faces), vacuum in the middle = probe volume
        slit = ann * box
        probe = ann * Box(Pnt(0.5 * Ri, -g / 2 + glass, -t), Pnt(1.5 * Ro, g / 2 - glass, t))
        glasses = slit - probe
        probe.faces.name = "gapif"; glasses.faces.name = "gapif"
        glasses.faces.Min(Y).name = "metal"; glasses.faces.Max(Y).name = "metal"
        probe.mat("gap"); glasses.mat("glass"); probe.maxh = hgap; glasses.maxh = hgap
        vacuum = probe + glasses
        parts = [probe, glasses]
    else:
        probe = ann * box
        probe.faces.name = "gapif"
        probe.faces.Min(Y).name = "metal"; probe.faces.Max(Y).name = "metal"
        probe.mat("gap"); probe.maxh = hgap
        vacuum = probe
        parts = [probe]
    inner = Sphere(Pnt(0, 0, 0), Rd); inner.faces.name = "mid"
    outer = Sphere(Pnt(0, 0, 0), Rp); outer.faces.name = "outer"
    pml = outer - inner; pml.mat("pml")
    air = inner - ring - vacuum; air.mat("air")
    geo = OCCGeometry(Glue([air, pml] + parts))
    mesh = ng.Mesh(geo.GenerateMesh(maxh=hmax))
    mesh.Curve(2)
    mesh.SetPML(ng.pml.Radial(rad=Rd, alpha=PML_ALFA[0] * 1j, origin=(0, 0, 0)), "pml")
    return mesh


def build(args):
    mesh = mesh_build(args.Ri, args.Ro, args.t, args.g, args.Rd, args.Rp, args.hmax, args.hgap, args.hring, args.glass, args.er)
    fes = ng.HCurl(mesh, order=args.p, complex=True, dirichlet="metal|outer")
    epsr = mesh.MaterialCF({"glass": args.er}, default=1.0)
    gap = mesh.Materials("gap")
    Vp = Integrate(CF(1.0), mesh, definedon=gap)
    d = args.g - 2 * args.glass
    return mesh, fes, epsr, gap, Vp, d


def solve(fes, epsr, k, f=None, dirichlet=None, mesh=None):
    u, v = fes.TnT()
    a = ng.BilinearForm(fes, symmetric=True)
    a += (curl(u) * curl(v) - k * k * epsr * u * v) * dx
    a.Assemble()
    inv = a.mat.Inverse(fes.FreeDofs(), inverse=SOLVER[0])
    return a, inv


def sweep(args):
    mesh, fes, epsr, gap, Vp, d = build(args)
    A = Vp / d; J0 = 1.0; I = J0 * A
    record = {"params": vars(args), "V_p_m3": Vp, "d_m": d, "ndof": fes.ndof, "nel": mesh.ne, "points": []}
    bode_total = math.pi * d**2 / (2 * eps0 * Vp)
    record["bode_total_pi_d2_2eps0Vp"] = bode_total
    print(f"ndof {fes.ndof}, ne {mesh.ne}, V_p {Vp*1e9:.3f} mm³, d {d*1e3:.3f} mm", flush=True)
    gfu = ng.GridFunction(fes)
    for f in np.linspace(args.f1, args.f2, args.n):
        t0 = time.time()
        w = 2 * math.pi * f; k = w / c0
        a, inv = solve(fes, epsr, k)
        _, v = fes.TnT()
        L = ng.LinearForm(fes)
        L += 1j * w * mu0 * J0 * v[1] * dx(definedon=gap)
        L.Assemble()
        gfu.vec.data = inv * L.vec
        V = -Integrate(gfu[1], mesh, definedon=gap) / A
        Zp = V / I
        lam = c0 / f
        S = Zp.real * lam**2 / (math.pi * eta0 * d**2)
        point = {"f_Hz": f, "Z_re": Zp.real, "Z_im": Zp.imag, "S": S, "time_s": time.time() - t0}
        if args.energy:
            We = 0.25 * eps0 * Integrate(epsr * InnerProduct(gfu, Conj(gfu)).real, mesh,
                                         definedon=mesh.Materials("air|gap|glass"))
            Ep = abs(Integrate(gfu[1], mesh, definedon=gap) / Vp)
            point["W_e_J"] = We; point["E_p"] = Ep; point["V_eff_m3 (2*2We/eps0|Ep|^2)"] = 4 * We / (eps0 * Ep**2)
        record["points"].append(point)
        print(f"f {f/1e9:.5f} GHz  R {Zp.real:.4e}  X {Zp.imag:.4e}  S {S:.4e}  ({point['time_s']:.1f} s)", flush=True)
        (FOLDER / f"{args.name}_sweep.json").write_text(json.dumps(record, indent=1, default=float))
    return record


def dirs(nt, nphi):
    xg, wg = np.polynomial.legendre.leggauss(nt)
    out = []
    for ct, wt in zip(xg, wg):
        st = math.sqrt(1 - ct * ct)
        for j in range(nphi):
            ph = 2 * math.pi * (j + 0.5) / nphi
            kh = np.array([st * math.cos(ph), st * math.sin(ph), ct])
            th_h = np.array([ct * math.cos(ph), ct * math.sin(ph), -st])
            ph_h = np.array([-math.sin(ph), math.cos(ph), 0.0])
            out.append((kh, th_h, ph_h, wt * (2 * math.pi / nphi)))
    return out


def recv_solve(mesh, fes, a, inv, gfu, k, kh, ph, gap, Vp):
    eikr = exp(1j * k * (kh[0] * x + kh[1] * y + kh[2] * z))
    Einc = CF((ph[0] * eikr, ph[1] * eikr, ph[2] * eikr))
    gfu.vec[:] = 0
    gfu.Set(-Einc, ng.BND, definedon=mesh.Boundaries("metal"))
    r = gfu.vec.CreateVector()
    r.data = -1 * (a.mat * gfu.vec)
    gfu.vec.data += inv * r
    Ey = Integrate(gfu[1] + Einc[1], mesh, definedon=gap) / Vp
    return abs(Ey)**2


def dir_(args):
    mesh, fes, epsr, gap, Vp, d = build(args)
    f = args.f0; w = 2 * math.pi * f; k = w / c0
    a, inv = solve(fes, epsr, k)
    gfu = ng.GridFunction(fes)
    top = 0.0; record = {"params": vars(args), "V_p_m3": Vp, "d_m": d, "f_Hz": f, "dirs": []}
    for kh, th_h, ph_h, wq in dirs(args.nt, args.nphi):
        g2 = [recv_solve(mesh, fes, a, inv, gfu, k, kh, p, gap, Vp) for p in (th_h, ph_h)]
        top += wq * sum(g2)
        record["dirs"].append({"k": kh.tolist(), "G2_theta": g2[0], "G2_phi": g2[1], "w": wq})
    record["S_receive (1/4pi)∮ΣG²dΩ"] = top / (4 * math.pi)
    kh = np.array([1.0, 0, 0]); p = np.array([0, 1.0, 0])
    record["G2_canonical (k=+x, E=y)"] = recv_solve(mesh, fes, a, inv, gfu, k, kh, p, gap, Vp)
    # transmit S at the same frequency
    _, v = fes.TnT()
    L = ng.LinearForm(fes); L += 1j * w * mu0 * v[1] * dx(definedon=gap); L.Assemble()
    gfu.vec.data = inv * L.vec
    A = Vp / d
    Zp = (-Integrate(gfu[1], mesh, definedon=gap) / A) / A
    lam = c0 / f
    record["Z_port"] = [Zp.real, Zp.imag]
    record["S_transmit R*lam^2/(pi*eta0*d^2)"] = Zp.real * lam**2 / (math.pi * eta0 * d**2)
    record["ratio S_receive/S_transmit"] = record["S_receive (1/4pi)∮ΣG²dΩ"] / record["S_transmit R*lam^2/(pi*eta0*d^2)"]
    record["D_partial_canonical = G2/S"] = record["G2_canonical (k=+x, E=y)"] / record["S_transmit R*lam^2/(pi*eta0*d^2)"]
    print(json.dumps({k_: v_ for k_, v_ in record.items() if k_ != "dirs"}, indent=1, default=float))
    (FOLDER / f"{args.name}_dir.json").write_text(json.dumps(record, indent=1, default=float))


def recv(args):
    mesh, fes, epsr, gap, Vp, d = build(args)
    record = {"params": vars(args), "V_p_m3": Vp, "d_m": d, "points": []}
    gfu = ng.GridFunction(fes)
    for f in np.linspace(args.f1, args.f2, args.n):
        t0 = time.time(); w = 2 * math.pi * f; k = w / c0
        a, inv = solve(fes, epsr, k)
        g2 = recv_solve(mesh, fes, a, inv, gfu, k, np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), gap, Vp)
        record["points"].append({"f_Hz": f, "G2": g2})
        print(f"f {f/1e9:.5f} GHz  G {math.sqrt(g2):.3f}  ({time.time()-t0:.1f} s)", flush=True)
        (FOLDER / f"{args.name}_recv.json").write_text(json.dumps(record, indent=1, default=float))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True); ap.add_argument("--mod", choices=["sweep", "dir", "recv"], required=True)
    ap.add_argument("--Ri", type=float, default=8e-3); ap.add_argument("--Ro", type=float, default=12e-3)
    ap.add_argument("--t", type=float, default=4e-3); ap.add_argument("--g", type=float, default=2e-3)
    ap.add_argument("--glass", type=float, default=0.0); ap.add_argument("--er", type=float, default=4.6)
    ap.add_argument("--Rd", type=float, default=40e-3); ap.add_argument("--Rp", type=float, default=60e-3)
    ap.add_argument("--hmax", type=float, default=6e-3); ap.add_argument("--hgap", type=float, default=0.7e-3)
    ap.add_argument("--hring", type=float, default=1.5e-3); ap.add_argument("--p", type=int, default=2)
    ap.add_argument("--f1", type=float, default=2e9); ap.add_argument("--f2", type=float, default=5e9)
    ap.add_argument("--n", type=int, default=31); ap.add_argument("--f0", type=float, default=3.5e9)
    ap.add_argument("--nt", type=int, default=6); ap.add_argument("--nphi", type=int, default=12)
    ap.add_argument("--energy", action="store_true"); ap.add_argument("--workers", type=int, default=8, dest="worker")
    ap.add_argument("--alfa", type=float, default=3.0); ap.add_argument("--solver", default="umfpack")
    args = ap.parse_args()
    ng.SetNumThreads(args.worker); PML_ALFA[0] = args.alfa; SOLVER[0] = args.solver
    with ng.TaskManager():
        {"sweep": sweep, "dir": dir_, "recv": recv}[args.mod](args)
