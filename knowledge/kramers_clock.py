"""
Part XV, X2: the Kramers clock for the Great Silence.
Section 30 continuation field (N = 3, rates 1/4, exponential back-action, K = 0.05, quadratic onset), reduced to the
symmetric 1-D flow ds = b(s) dt + sigma dW, b(s) = S H^2/(H^2 + K^2) - s, H = ln(1 + x s), x = e^{-1}/4.
Registered predictions: predictions_xv.md (sha256 a3a45e11...).   python3 kramers_clock.py   (a few minutes)
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

K, X = 0.05, 0.25 * np.exp(-1.0)

def b(s, S):
    H = np.log1p(X * s)
    return S * H * H / (H * H + K * K) - s

def db(s, S, h=1e-7):
    return (b(s + h, S) - b(s - h, S)) / (2 * h)

def roots(S):
    """Interior zeros of b on (0, S]: (saddle, live) or ()."""
    g = np.concatenate([np.linspace(1e-6, 0.05, 4000), np.linspace(0.05, S + 1, 20000)])
    v = b(g, S)
    z = [brentq(b, g[i], g[i + 1], args=(S,), xtol=1e-15) for i in range(len(g) - 1) if v[i] * v[i + 1] < 0]
    return tuple(z)

def V(s, S):
    return -quad(b, 0, s, args=(S,), epsabs=1e-15, epsrel=1e-13, limit=400)[0]

def S_sn():
    lo, hi = 1.0, 1.2
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if len(roots(mid)) == 2: hi = mid
        else: lo = mid
    return hi

Ssn = S_sn()
print(f"saddle-node S_sn = {Ssn:.6f}   (section 30: 1.1146)")

print("\n" + "=" * 78)
print("X2.1 barrier exponent near the edge")
print("=" * 78)
eps = np.logspace(-4, -2, 9)
dV = []
for e in eps:
    S = Ssn + e
    sd, sl = roots(S)
    dV.append(V(sd, S) - V(sl, S))
slope = np.polyfit(np.log(eps), np.log(dV), 1)[0]
print("  S - S_sn : " + " ".join(f"{e:.1e}" for e in eps))
print("  barrier  : " + " ".join(f"{d:.2e}" for d in dV))
print(f"  fitted exponent = {slope:.4f}   (registered 1.50 +/- 0.05)")

print("\n" + "=" * 78)
print("X2.2 Maxwell point")
print("=" * 78)
def depth(S):
    sd, sl = roots(S)
    return V(sl, S)            # V(0) = 0
grid = np.linspace(Ssn + 1e-4, 3.0, 300)
dvals = [depth(S) for S in grid]
k = next(i for i in range(len(grid) - 1) if dvals[i] > 0 and dvals[i + 1] <= 0)
SM = brentq(depth, grid[k], grid[k + 1], xtol=1e-12)
sdM, slM = roots(SM)
print(f"  S_M = {SM:.6f}   (S_M - S_sn)/S_sn = {(SM - Ssn) / Ssn:.4%}   lean-window top (one seizer) = 1.1903")
print(f"  at S_M: dark s = 0, saddle s = {sdM:.4f}, live s = {slM:.4f}, barrier from either side = {V(sdM, SM):.4e}")
print(f"  inside (S_sn, 1.1903)? {Ssn < SM < 1.1903}")

print("\n" + "=" * 78)
print("X2.3 Kramers check: mean live->dark escape time, simulation vs formula")
print("=" * 78)
def kramers(S, D):
    sd, sl = roots(S)
    dVl = V(sd, S) - V(sl, S)
    return 2 * np.pi / np.sqrt(abs(db(sl, S)) * abs(db(sd, S))) * np.exp(dVl / D), dVl, sd, sl

def simulate_escape(S, D, n_traj=240, dt=0.01, seed=0, tmax=5e6):
    rng = np.random.default_rng(seed)
    sd, sl = roots(S)
    s = np.full(n_traj, sl)
    t = np.zeros(n_traj); done = np.zeros(n_traj, bool); T = np.full(n_traj, np.nan)
    sig = np.sqrt(2 * D * dt)
    steps = 0
    while not done.all() and steps * dt < tmax:
        a = ~done
        s[a] = np.abs(s[a] + b(s[a], S) * dt + sig * rng.standard_normal(a.sum()))   # reflect at 0
        steps += 1
        hit = a & (s < 0.5 * sd)        # well past the saddle, on the dark side
        T[hit] = steps * dt; done |= hit
    return np.nanmean(T), done.sum()

S_test = SM
sdT, slT = roots(S_test)
dV_T = V(sdT, S_test) - V(slT, S_test)
for ratio in (4, 5, 6):
    D = dV_T / ratio
    tk, _, _, _ = kramers(S_test, D)
    ts, n = simulate_escape(S_test, D, seed=ratio)
    print(f"  S = S_M, barrier/D = {ratio}: simulated {ts:10.1f} ({n} escapes)   Kramers {tk:10.1f}   ratio {ts / tk:.3f}")

print("\n" + "=" * 78)
print("X2.4 where the coin flip is: stationary P(alive) with sigma fixed by barrier/D = 5 at S_M")
print("=" * 78)
D5 = dV_T / 5
def p_alive(S, D):
    r = roots(S)
    if not r: return 0.0
    sd, sl = r
    top = sl + 12 * np.sqrt(D / abs(db(sl, S))) + 1
    g = np.linspace(0, top, 200001)
    Vg = -np.concatenate([[0], np.cumsum(0.5 * (b(g[1:], S) + b(g[:-1], S)) * np.diff(g))])
    w = np.exp(-(Vg - Vg.min()) / D)
    return float(w[g > sd].sum() / w.sum())
for S in (1.001 * Ssn, 1.01 * Ssn, 0.5 * (Ssn + SM), SM, SM + 0.5 * (SM - Ssn), 1.1903, 1.25):
    print(f"  S = {S:.5f}  (S/S_sn = {S / Ssn:.4f}):  P(alive) = {p_alive(S, D5):.4f}")
