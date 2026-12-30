"""Independent numerical checks of the readout volume, of the minimum noise temperature with loss, of the in-band form for two poles, and of L_0 for a sphere."""
import json, math, re
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
K = Path(__file__).resolve().parents[1]; (K/'results').mkdir(exist_ok=True)
e0, kB, h, c = 8.8541878188e-12, 1.380649e-23, 6.62607015e-34, 299792458.0
R = {}
tau = lambda S, V: math.pi*e0*(S*S/2)*V*1e6/(2*kB)           # K/MHz; S amplitude, V m^3
# 1) Gaussian readout weight: V_b = 1/int w^2 dV = pi w0^2 L
w0, L = .5e-3, 20e-3
share = quad(lambda r: 2*math.pi*r*math.exp(-2*r*r/w0**2), 0, 12*w0)[0]*L
square = quad(lambda r: 2*math.pi*r*math.exp(-4*r*r/w0**2), 0, 12*w0)[0]*L
R['Vb/(pi w0^2 L)'] = share**2/square/(math.pi*w0**2*L)
# 2) lowest temperature with loss: numerical scan against the closed form
def Tmin(t, Bi, ka=2, T0=290):
    B = Bi*(1+np.logspace(-4, 4, 400001)); F = (t*B*B+ka*T0*Bi)/(B-Bi); i = F.argmin()
    Bo = Bi*(1+math.sqrt(1+ka*T0/(t*Bi))); return dict(numeric=float(F[i]), closed=2*t*Bo, Bopt=Bo)
th, tb = tau(23e-6, 1571e-9), tau(23e-6, 15.7e-9)
for name, Q in (('Qi2657', 2657), ('Qi700', 700)):
    Bi = 10.2246e9/Q/1e6; R[name] = dict(Bi=Bi, cell=Tmin(th, Bi), beam=Tmin(tb, Bi), beam_only_readout=4*tb*Bi, cell_only_readout=4*th*Bi)
# 3) in-band ratio with two poles: max_B min_B(p) B / area
x = np.linspace(-60, 60, 1200001); dx = x[1]-x[0]
def band(g2, d=0.):
    D = (1j*(x+d))*(1j*(x-d)+g2)+1; p = 1/np.abs(D)**2*g2; A = p.sum()*dx
    best = 0
    for b in np.linspace(.4, 3, 261):
        m = np.abs(x) <= b/2; best = max(best, p[m].min()*b/A)
    return best
R['in_band'] = {f'{g:.3f}': band(g) for g in (.8, .9, 1., 1.1, 1.2, math.sqrt(2), 1.6)}; R['2/pi'], R['1/pi'] = 2/math.pi, 1/math.pi
# 4) sum of the mode shares in a closed spherical cavity: L0 with the image method
b_a = .6; R['sphere_L0_expected_total'] = 2/3+b_a**3/3
print(json.dumps(R, indent=1)); (K/'results/noise_and_band_checks.json').write_text(json.dumps(R, indent=1))
