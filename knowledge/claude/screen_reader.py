"""
Part XIV, E3: the screen as a Reader.  A which-path detector click is a shadow of the hit phase.
Registered predictions: predictions_xiv.md (sha256 d0e7887c...).   python3 screen_reader.py  (seconds)
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

M = 1 << 16
PHI = 2 * np.pi * np.arange(M) / M          # periodic trapezoid: spectrally accurate for smooth periodic integrands

def avg(h):                                  # (1/2pi) * integral over a period
    return h.mean()

def ratios(theta):
    c = np.cos(theta / 2)
    pY = 1 + c * np.cos(PHI)                               # densities relative to the flat 1/2pi
    p0, p1 = (1 + c * c) / 2, (1 - c * c) / 2              # P(no click), P(click)
    q0 = (1 + c * c + 2 * c * np.cos(PHI)) / (1 + c * c)   # P(Y | no click), relative to flat
    q1 = np.ones_like(PHI)                                 # P(Y | click) = flat
    i0, i1 = avg(q0 * np.log(q0 / pY)), avg(q1 * np.log(q1 / pY))
    l0, l1 = avg(pY * np.log(pY / q0)), avg(pY * np.log(pY / q1))
    I = p0 * i0 + p1 * i1
    L = p0 * l0 + p1 * l1
    F = -np.log(p0 * np.exp(-l0) + p1 * np.exp(-l1))
    return I, L, F

def ratios_quad(theta):                      # independent check by adaptive quadrature
    c = np.cos(theta / 2)
    pY = lambda x: 1 + c * np.cos(x)
    q0 = lambda x: (1 + c * c + 2 * c * np.cos(x)) / (1 + c * c)
    A = lambda h: quad(h, 0, 2 * np.pi, epsabs=1e-14, epsrel=1e-13, limit=400)[0] / (2 * np.pi)
    p0, p1 = (1 + c * c) / 2, (1 - c * c) / 2
    i0 = A(lambda x: q0(x) * np.log(q0(x) / pY(x))); i1 = A(lambda x: -np.log(pY(x)))
    l0 = A(lambda x: pY(x) * np.log(pY(x) / q0(x))); l1 = A(lambda x: pY(x) * np.log(pY(x)))
    I = p0 * i0 + p1 * i1; L = p0 * l0 + p1 * l1
    return I, L, -np.log(p0 * np.exp(-l0) + p1 * np.exp(-l1))

print("=" * 78)
print("E3.1 weak-detector limit: linear fit in theta, intercepts vs (1-ln2)/ln2 and (1-2/e)/ln2")
print("=" * 78)
LI0, FI0 = (1 - np.log(2)) / np.log(2), (1 - 2 / np.e) / np.log(2)
ths = np.array([np.pi / 96, np.pi / 48, np.pi / 24, np.pi / 12])
rows = []
for t in ths:
    I, L, F = ratios(t)
    Iq, Lq, Fq = ratios_quad(t)
    rows.append((L / I, F / I))
    print(f"  theta = pi/{np.pi / t:4.0f}: P(click) = {np.sin(t / 2) ** 2 / 2:.2e}  I = {I:.4e}  L/I = {L / I:.5f}  "
          f"F/I = {F / I:.5f}   (quad: {Lq / Iq:.5f}, {Fq / Iq:.5f})")
rows = np.array(rows)
for k, (name, target) in enumerate([("L/I", LI0), ("F/I", FI0)]):
    b, a0 = np.polyfit(ths, rows[:, k], 1)
    res = rows[:, k] - (a0 + b * ths)
    print(f"  {name}: intercept {a0:.5f} (predicted {target:.5f}, diff {a0 - target:+.5f})  slope {b:.4f}  "
          f"residual at pi/96 {res[0]:+.2e}  max |residual| {np.abs(res).max():.2e}")
# a sharper look at the limit: quadratic fit and a much smaller angle
for t in (np.pi / 1536, np.pi / 6144):
    I, L, F = ratios_quad(t)
    print(f"  diagnostic theta = pi/{np.pi / t:.0f}: L/I = {L / I:.5f}  F/I = {F / I:.5f}")

print("\n" + "=" * 78)
print("E3.2 per-hit verification rate KL(fringe V || flat) vs closed form")
print("=" * 78)
for V in (0.1, 0.5, 0.866, 0.99, 1.0):
    num = quad(lambda x: (1 + V * np.cos(x)) * np.log(1 + V * np.cos(x)) if 1 + V * np.cos(x) > 0 else 0.0,
               0, 2 * np.pi, epsabs=1e-15, epsrel=1e-14, limit=500, points=[np.pi])[0] / (2 * np.pi)
    w = np.sqrt(1 - V * V)
    cf = 1 - w + np.log((1 + w) / 2)
    print(f"  V = {V:5.3f}: quadrature {num:.12f}  closed form {cf:.12f}  diff {num - cf:+.1e}")

print("\n" + "=" * 78)
print("E3.3 reproduction and the class map")
print("=" * 78)
for t in (np.pi / 12, np.pi / 6, np.pi / 4, np.pi / 3, np.pi / 2, 2 * np.pi / 3, 5 * np.pi / 6):
    I, L, F = ratios(t)
    print(f"  theta = {t / np.pi:.4f} pi  P(click) = {np.sin(t / 2) ** 2 / 2:.4f}  L/I = {L / I:.4f}  F/I = {F / I:.4f}  "
          f"stealth/trust I/F = {I / F:.3f}")
xL = brentq(lambda t: ratios(t)[1] - ratios(t)[0], 0.2, 2.8)
xF = brentq(lambda t: ratios(t)[2] - ratios(t)[0], 0.2, 2.8)
print(f"  L = I at theta = {xL / np.pi:.4f} pi (P(click) {np.sin(xL / 2) ** 2 / 2:.4f});  "
      f"F = I at theta = {xF / np.pi:.4f} pi (P(click) {np.sin(xF / 2) ** 2 / 2:.4f})")
