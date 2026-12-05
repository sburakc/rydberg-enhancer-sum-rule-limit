#!/usr/bin/env python3
"""Figure 1: geometry of the design that approaches the bound.
One panel, cabinet (oblique) projection: the front face = cross-section (x, y) at TRUE scale, the hole axis (z) drawn at 30° and half length.
Front face with the two holes, the slot (V_p, blue) and all sizes in units of λ0; incident plane wave k along the hole axis, E_i normal to the slot faces.
All sizes are computed from the run parameters (data/enhancer/k4_mesh2_pml_sweep.json "params") and λ0 of analysis.json; no number by hand.
Output: figures/out/fig1_geometry.pdf (+ .png), figures/out/fig1_geometry.json.
Width = printed width 0.72\textwidth (REVTeX reprint figure*: 367.2 pt = 12.9 cm), height = the equal-scale height of the drawing; all text 10 pt.
"""
import json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch, PathPatch
from matplotlib.path import Path

K = pathlib.Path(__file__).resolve().parent.parent
S = K / "data/enhancer"
NAME = "k4_mesh2_pml_sweep.json"
P = json.loads((S / NAME).read_text())["params"]
lam = json.loads((S / "analysis.json").read_text())[NAME]["choices"][0]["lam0_mm"] * 1e-3
g, Lg, t, Rb, tw = (P[k] / lam for k in ("g", "Lg", "t", "Rb", "tw"))
X = 2 * (Lg / 2 + 2 * Rb + tw); Y = 2 * (Rb + tw); xb = Lg / 2 + Rb
BLUE = (0, 0.447, 0.698); RED = (0.835, 0.369, 0)
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"], "font.size": 10,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42})
ANGLE = math.radians(30); SHORT = 0.5
dz = np.array([math.cos(ANGLE), math.sin(ANGLE)]) * SHORT * t        # offset of the back face


def f3(x):
    return f"{x:.3f}"


def arc(cx, a0, a1, n=40):
    th = np.radians(np.linspace(a0, a1, n)); return np.column_stack([cx + Rb * np.cos(th), Rb * np.sin(th)])


# closed outline of the opening on the front face (hole + slot + hole): the slot cuts the holes at y = ±g/2.
a0 = math.degrees(math.asin(g / 2 / Rb)); dx = Rb * math.cos(math.radians(a0))
left_hole = arc(-xb, a0, 360 - a0); right_hole = arc(xb, -180 + a0, 180 - a0)
vacuum = np.vstack([left_hole, right_hole])                                      # left hole (top → bottom), lower slot edge, right hole, upper slot edge
outer = np.array([(-X / 2, -Y / 2), (X / 2, -Y / 2), (X / 2, Y / 2), (-X / 2, Y / 2)])

XL = (-X / 2 - 0.24, X / 2 + dz[0] + 0.10); YL = (-Y / 2 - 0.105, Y / 2 + dz[1] + 0.02)    # drawing window (λ0)
GEN = 0.72 * 510 / 72.27                                          # printed width (in): REVTeX reprint 0.72\textwidth
fig = plt.figure(figsize=(GEN, GEN * (YL[1] - YL[0]) / (XL[1] - XL[0]))); a = fig.add_axes([0, 0, 1, 1]); a.set_aspect("equal"); a.axis("off")
# top and right faces (with the back edges)
a.add_patch(Polygon([outer[3], outer[2], outer[2] + dz, outer[3] + dz], fc="0.93", ec="k", lw=0.7, zorder=1))
a.add_patch(Polygon([outer[1], outer[1] + dz, outer[2] + dz, outer[2]], fc="0.70", ec="k", lw=0.7, zorder=1))
# front face: outer rectangle minus the opening
code = [Path.MOVETO] + [Path.LINETO] * 3 + [Path.CLOSEPOLY] + [Path.MOVETO] + [Path.LINETO] * (len(vacuum) - 1) + [Path.CLOSEPOLY]
pts = np.vstack([outer, outer[:1], vacuum[::-1], vacuum[-1:]])
a.add_patch(PathPatch(Path(pts, code), fc="0.86", ec="k", lw=0.7, zorder=3))
# inner wall of the holes (dark) and the inside of the slot (V_p, blue): behind the opening
a.add_patch(Polygon(vacuum, fc="0.45", ec="none", zorder=2))
slot = np.array([(-xb + dx, -g / 2), (xb - dx, -g / 2), (xb - dx, g / 2), (-xb + dx, g / 2)])
a.add_patch(Polygon(slot, fc=BLUE, ec="k", lw=0.55, zorder=4))
a.text(0, (-g / 2 - Y / 2) / 2, r"$V_p$", color="k", ha="center", va="center", fontsize=10, zorder=5)   # below the slot, on the front face


def dim(p, q, words, shift, ha="center", va="center", extn=0.0):
    p = np.asarray(p, float); q = np.asarray(q, float)
    a.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>", mutation_scale=5, lw=0.55, color="k", shrinkA=0, shrinkB=0, zorder=8))
    m = (p + q) / 2 + np.asarray(shift); a.text(m[0], m[1], words, ha=ha, va=va, fontsize=10, zorder=9)


def extension(p, q):
    a.plot([p[0], q[0]], [p[1], q[1]], color="0.35", lw=0.55, zorder=7)


# bottom: Lg (slot length) and X (block width)
y1 = -Y / 2 - 0.022; y2 = -Y / 2 - 0.066       # dimension labels below the line (va="top"), 10 pt
for x in (-xb + dx, xb - dx):
    extension((x, -g / 2), (x, y1 - 0.006))
dim((-xb + dx, y1), (xb - dx, y1), rf"$L_g={f3(Lg)}\lambda_0$", (0, -0.007), va="top")
for x in (-X / 2, X / 2):
    extension((x, -Y / 2), (x, y2 - 0.006))
dim((-X / 2, y2), (X / 2, y2), rf"${f3(X)}\lambda_0$", (0, -0.0065), va="top")
# left: Y (block height)
xs = -X / 2 - 0.022
extension((-X / 2, -Y / 2), (xs - 0.006, -Y / 2)); extension((-X / 2, Y / 2), (xs - 0.006, Y / 2))
dim((xs, -Y / 2), (xs, Y / 2), rf"${f3(Y)}\lambda_0$", (-0.008, 0), ha="right")
# g: shown with an arrow head above the slot (narrow dimension)
a.annotate(rf"$g={f3(g)}\lambda_0$", xy=(-0.055, g / 2), xytext=(-0.02, Y / 2 + 0.035), fontsize=10, ha="center", va="bottom", zorder=9,
           arrowprops=dict(arrowstyle="-|>", lw=0.55, color="k", mutation_scale=5, shrinkA=1, shrinkB=0))
# hole diameter
a.annotate(rf"bore $2R_b={f3(2 * Rb)}\lambda_0$", xy=(-xb + Rb * math.cos(math.radians(120)), Rb * math.sin(math.radians(120))),
           xytext=(-X / 2 - 0.03, Y / 2 + 0.07), fontsize=10, ha="center", va="bottom", zorder=9,
           arrowprops=dict(arrowstyle="-|>", lw=0.55, color="k", mutation_scale=5, shrinkA=1, shrinkB=0))
# t: along the lower right oblique edge
n = np.array([math.sin(ANGLE), -math.cos(ANGLE)]) * 0.022
extension(outer[1], outer[1] + n * 1.3); extension(outer[1] + dz, outer[1] + dz + n * 1.3)
dim(outer[1] + n, outer[1] + dz + n, rf"$t={f3(t)}\lambda_0$", n * 0.9 + np.array([0.012, -0.004]), ha="left", va="top")
# û and E_i (normal to the slot faces, along y), k (along the hole axis)
a.add_patch(FancyArrowPatch((0.045, -g / 2 - 0.004), (0.045, g / 2 + 0.03), arrowstyle="-|>", mutation_scale=6, lw=0.9, color=RED, zorder=10))
a.text(0.056, g / 2 + 0.02, r"$\hat{\mathbf{u}}$", color=RED, ha="left", va="center", zorder=10)
k0 = np.array([-X / 2 - 0.19, -Y / 2 - 0.045]); kb = np.array([math.cos(ANGLE), math.sin(ANGLE)]) * 0.085
a.add_patch(FancyArrowPatch(k0, k0 + kb, arrowstyle="-|>", mutation_scale=7, lw=0.9, color="k", zorder=10))
a.add_patch(FancyArrowPatch(k0, k0 + np.array([0, 0.07]), arrowstyle="-|>", mutation_scale=7, lw=0.9, color=RED, zorder=10))
a.text(k0[0] + kb[0] + 0.006, k0[1] + kb[1], r"$\mathbf{k}$", ha="left", va="center")
a.text(k0[0] - 0.010, k0[1] + 0.07, r"$\mathbf{E}_i$", color=RED, ha="right", va="center")
a.text(outer[2][0] + dz[0] * 0.5 - 0.09, Y / 2 + dz[1] * 0.5 + 0.004, "metal block", fontsize=10, ha="center", va="center",
       rotation=0, zorder=9)

a.set_xlim(*XL); a.set_ylim(*YL)
(K / "figures/out").mkdir(parents=True, exist_ok=True)
fig.savefig(K / "figures/out/fig1_geometry.pdf"); fig.savefig(K / "figures/out/fig1_geometry.png", dpi=300)
et = {"g": round(g, 4), "Lg": round(Lg, 4), "t": round(t, 4), "2Rb": round(2 * Rb, 4), "tw": round(tw, 4), "X": round(X, 4), "Y": round(Y, 4),
      "lam0_mm": lam * 1e3, "source": NAME}
(K / "figures/out/fig1_geometry.json").write_text(json.dumps(et, indent=1))
print("written: figures/out/fig1_geometry.pdf", et)
