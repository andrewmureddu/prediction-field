"""
Part XVIII diagnostics, NOT registered (written after F1-F5 were scored).  Imports xviii.py.
python3 xviii_diag.py
"""
import math
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from xviii import hA0, hB, social_R, nash_R, u_from, argmax_log, hr

hr("D1. Is world B's commons scale-free? f = exp(-2 beta R)")
for beta in (0.25, 1.0, 4.0):
    f = lambda R, b=beta: np.exp(-2.0 * b * R)
    row = []
    for n in (2, 3):
        Rs, Rn = social_R(n, hB, f), nash_R(n, hB, f)
        row.append(f"Theta_B({n}) = {Rn / Rs:.4f}")
    R1 = social_R(1, hB, f)
    print(f"  beta = {beta:4.2f}: R*_B = {R1:.4f} (A: {0.5 / beta:.4f}), " + ", ".join(row))

hr("D2. Theta_B(n) for larger crowds (EXP, beta = 1), against sqrt(n) and n")
f = lambda R: np.exp(-2.0 * R)
for n in (2, 3, 5, 8, 12):
    Rs, Rn = social_R(n, hB, f), nash_R(n, hB, f)
    print(f"  n = {n:2d}: Theta_B = {Rn / Rs:.4f}   sqrt(n) = {math.sqrt(n):.4f}   n = {n}   R_soc = {Rs:.4f}")

hr("D3. Where the harm goes in world B: harm elasticity split into innovation and persistence parts")
# h = 1/2 ln(1 + u(s, q)) with s = r q(R), oma2 = q(R).  Vary q only inside s (innovation part)
# or only inside oma2 (persistence part).
RB = social_R(1, hB, f)
for share in (0.25, 0.5, 1.0):
    r = share * RB
    def lh(qs, qp):
        return math.log(0.5 * math.log1p(float(u_from(r * qs, qp))))
    q = math.exp(-2 * RB)
    d = 1e-6
    # d ln q / d ln R = -2R
    dq = -2 * RB
    b_innov = -(lh(q * math.exp(d), q) - lh(q * math.exp(-d), q)) / (2 * d) * dq
    b_pers = -(lh(q, q * math.exp(d)) - lh(q, q * math.exp(-d))) / (2 * d) * dq
    print(f"  own share {share:4.2f}: b = {b_innov + b_pers:+.5f} = innovation {b_innov:+.5f} "
          f"+ persistence {b_pers:+.5f}  (persistence offsets {100 * -b_pers / b_innov:.1f}% of the innovation harm)")

hr("D4. Floors in the world: steepness k needed for a restraint point with a 38% floor, g = exp(-R^k)")
def phic(n, k):
    K = (k / n) * math.exp(-(1 + n / k))
    return K / (1 + K)
k1 = brentq(lambda k: phic(1, k) - 0.38, 0.5, 50)
for n in (1, 2, 10, 100):
    print(f"  n = {n:3d}: restraint point needs k > {n * k1:.2f}")
