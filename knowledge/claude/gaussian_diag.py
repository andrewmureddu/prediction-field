"""Unregistered diagnostics for gaussian_records.py.  python3 gaussian_diag.py"""
import sys, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):          # import machinery without re-running the registered lines
    src = open("gaussian_records.py").read().split("r0 = 0.5")[0]
    exec(src)
r0 = 0.5; c0 = np.cosh(2 * r0)

print("D1 eraser (p-homodyne): Delta_er vs S(QS); chiQ, chiS")
for g in (1e-3, 0.01, 0.1, 0.5, 1, 3):
    V = state(r0, [g])
    D = T_read(V, [2], "p") - I(V, [0], [1])
    print(f"  g = {g:<6}: Delta_er = {D:+.4e}  S(QS) = {S(V, [0, 1]):.4e}  chiQ = {chi(V, 0, [2], 'p'):.2e}  "
          f"chiS = {chi(V, 1, [2], 'p'):.4e}  pointer Delta = {T_read(V, [2], 'x') - I(V, [0], [1]):+.4e}  "
          f"het Delta = {T_read(V, [2], 'het') - I(V, [0], [1]):+.4e}")
print("  after the gate p_E is unchanged but p_S' = p_S - g p_E, so reading p_E informs about S (chiS > 0)")

print("\nD2 best single-mode Gaussian readout: rotated quadrature x cos(phi) + p sin(phi), phi grid")
for g in (0.01, 0.1, 0.5, 1, 3):
    V = state(r0, [g]); base = I(V, [0], [1]); best = (-9, None)
    for phi in np.linspace(0, np.pi, 181):
        R = np.eye(V.shape[0]); c, s = np.cos(phi), np.sin(phi)
        R[4:6, 4:6] = [[c, s], [-s, c]]               # rotate E's quadratures, read x
        d = T_read(R @ V @ R.T, [2], "x") - base
        if d > best[0]: best = (d, phi)
    print(f"  g = {g:<4}: best Delta = {best[0]:+.4f} at phi = {np.degrees(best[1]):5.1f} deg   S(QS) = {S(V, [0, 1]):.4f}")

print("\nD3 thermal windows: effective record strengths g^2 k (fragment) and g^2 (N-k) (complement) at N*")
for nb, (lo, hi, Ns) in {0.0: (2484, 2506, 4990), 0.5: (8790, 8869, 11726), 1.0: (13236, 13327, 16095),
                         2.0: (21454, 21526, 24195)}.items():
    km = (lo + hi) / 2
    print(f"  nbar = {nb}: fragment {0.01 * km:6.1f}   complement {0.01 * (Ns - km):5.1f}   "
          f"fragment / (2nbar+1) = {0.01 * km / (2 * nb + 1):5.1f}")

print("\nD4 N* g^2 against r (balanced split, pure; uses the collective reduction)")
def nstar_g2(r, eps=0.05):
    lo, hi = 1e-3, 1e6                     # bisection on the balanced collective strength G = g^2 N / 2
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if delta_coll(mid, mid, r) <= eps: hi = mid
        else: lo = mid
    return 2 * hi
for r in (0.0625, 0.125, 0.25, 0.5, 1.0, 1.5, 2.0):
    v = nstar_g2(r)
    print(f"  r = {r:<6}: N* g^2 = {v:10.2f}   / r^2 = {v / r ** 2:8.1f}   / sinh^2(2r) = {v / np.sinh(2 * r) ** 2:8.1f}   "
          f"delta(empty) = I(Q:S) at start = {2 * f([np.cosh(2 * r)])[0]:.3f} bits")

print("\nD5 nested readout profile T(k), N = 10")
for g in (0.05, 0.5, 3.0):
    V = state(r0, [g] * 10)
    T = [T_read(V, list(range(2, 2 + k)), "x") for k in range(11)]
    print(f"  g = {g:<4}: " + " ".join(f"{t:.3f}" for t in T) + f"   rising steps: {[k for k in range(10) if T[k + 1] - T[k] > 1e-10]}")

from scipy.optimize import minimize_scalar
def window_min(N, g, r, nb):
    fn = lambda k: delta_coll(g * g * k, g * g * (N - k), r, nb)
    kc = int(round(minimize_scalar(fn, bounds=(1, N - 1), method="bounded", options={"xatol": 0.5}).x))
    return min(fn(k) for k in range(max(1, kc - 3), min(N - 1, kc + 3) + 1))

print("\nD6 thermal window at small nbar (g = 0.1, r = 0.5): fragment and complement strengths at N*")
for nb in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5):
    lo, hi = 2, 4
    while window_min(hi, 0.1, r0, nb) > 0.05: hi *= 2
    lo = hi // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if window_min(mid, 0.1, r0, nb) <= 0.05: hi = mid
        else: lo = mid
    ks = np.arange(1, hi); prof = np.array([delta_coll(0.01 * k, 0.01 * (hi - k), r0, nb) for k in ks])
    km = ks[prof <= 0.05].mean()
    print(f"  nbar = {nb:<5}: N* = {hi:6d}   fragment {0.01 * km:6.1f}  complement {0.01 * (hi - km):5.1f}   "
          f"fragment/(2nbar+1) = {0.01 * km / (2 * nb + 1):5.1f}")
