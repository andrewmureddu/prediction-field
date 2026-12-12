"""Batch Z diagnostics (UNREGISTERED; written after Z1-Z5 were scored).
Usage: python3 zdiag.py <d>   d in: d1 d2 d3 d4
"""
import sys, time, math
import numpy as np
from scipy.optimize import minimize, minimize_scalar, curve_fit
import ocore as o, vcore as v, zcore as zc

T0 = time.time()
def say(*a): print(*a, f"[{time.time() - T0:.0f}s]", flush=True)
d = sys.argv[1]
print(f"######## {d} (UNREGISTERED)  start {time.strftime('%H:%M:%S', time.gmtime())} UTC", flush=True)


def prof(es, nb, r, k, y=1.0):
    """min over x and nu >= 1 of delta on the line a = b = k, s = 0 (k != 1); returns (delta, x, nu)."""
    def f(z):
        x = math.sin(z[0]) ** 2; nu = 1 + z[1] ** 2
        n = nu * abs(1 - k * k)
        return zc.d_Jt(o.State(es, x, y, nb, r), k, k, n, n)
    best = min((minimize(f, [math.asin(math.sqrt(x0)), z1], method="Nelder-Mead",
                         options=dict(maxfev=3000, xatol=1e-11, fatol=1e-16, adaptive=True))
                for x0 in (0.6, 0.8, 0.95) for z1 in (0.0, 0.5, 1.5)), key=lambda res: res.fun)
    return best.fun, math.sin(best.x[0]) ** 2, 1 + best.x[1] ** 2


def prof_tau(es, nb, r, tau, y=1.0):
    """min over x of delta for Bell + symmetric noise tau."""
    f = lambda x: zc.d_Jt(o.State(es, x, y, nb, r), 1.0, 1.0, tau, tau)
    xs = np.linspace(0.05, 1, 40); vals = [f(t) for t in xs]; i = int(np.argmin(vals))
    res = minimize_scalar(f, bounds=(xs[max(i - 1, 0)], xs[min(i + 1, 39)]), method="bounded", options=dict(xatol=1e-12))
    return min(res.fun, vals[i]), res.x


if d == "d1":       # is the y = 1 optimum degenerate? profile in kappa (x, nu free) and in tau (Bell + tau, x free)
    for r, nb in ((0.25, zc.ROOTS[0.25][0]), (0.5, zc.ROOTS[0.5][0]), (1.0, zc.ROOTS[1.0][0]), (0.5, 0.1), (0.5, 1.0)):
        es = o.gain("q", 1.0, nb, r)["es"]
        say(f"D1 r = {r} n = {nb} eta*_q = {es:.12f}")
        for k in (0.5, 0.8, 0.9, 0.94, 0.97, 0.99, 1.01, 1.03, 1.06, 1.2, 1.5):
            val, x, nu = prof(es, nb, r, k)
            say(f"    kappa = {k:<5}: min_(x,nu) delta - eps = {val - o.EPS:+.10e}  x = {x:.6f}  nu = {nu:.5f}  noise = {nu * abs(1 - k * k):.5f}")
        for tau in (0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
            val, x = prof_tau(es, nb, r, tau)
            say(f"    Bell + tau = {tau:<4}: min_x delta - eps = {val - o.EPS:+.10e}  x = {x:.6f}")
elif d == "d2":     # n = 0: D+ as h -> 0 (log divergence?) at r = 0.25, 1
    for r in (0.25, 1.0):
        e0 = o.eta_empty(0.0, r); st = o.State(e0, 1.0, 1.0, 0.0, r)
        hs = [10.0 ** (-j) for j in range(2, 9)]
        Dp = [zc.one_sided(st, h)[0] for h in hs]
        for h, D in zip(hs, Dp): say(f"D2 r = {r} n = 0 h = {h:.0e}: D+ = {D:+.8e}")
        sl = np.polyfit(np.log(1 / np.array(hs[2:])), Dp[2:], 1)
        say(f"D2 r = {r}: D+ ~ {sl[0]:+.6f} ln(1/h) {sl[1]:+.6f} (fit h = 1e-4..1e-8)")
elif d == "d3":     # Z2 robustness: symmetric windows and a cubic term
    st, es = zc.root_state(0.25)
    ks = np.arange(0.900, 0.98001, 0.001); ds = np.array([zc.dk(st, k) - o.EPS for k in ks])
    k0 = ks[np.argmin(ds)]
    f = lambda k, d0, A, kk, p: d0 + A * np.abs(k - kk) ** p
    for w in (0.04, 0.02, 0.01, 0.005):
        sel = np.abs(ks - k0) <= w
        popt, _ = curve_fit(f, ks[sel], ds[sel], p0=[ds.min(), 0.1, k0, 2.0], maxfev=20000)
        c = np.polyfit(ks[sel] - k0, ds[sel], 3)
        say(f"D3 window +/-{w}: {sel.sum()} pts; power fit p = {popt[3]:.4f} k0 = {popt[2]:.6f}; cubic fit coeffs (c3, c2, c1, c0) = "
            f"{c[0]:+.4e} {c[1]:+.4e} {c[2]:+.4e} {c[3]:+.4e}")
elif d == "d4":     # Y D4 vs free x: at the r = 0.5 root, profile in kappa with x fixed (Y D4) and with x free
    for r in (0.25, 0.5, 1.0):
        nb, xf = zc.ROOTS[r]
        es = o.gain("q", 1.0, nb, r)["es"]; st = o.State(es, xf, 1.0, nb, r)
        for k in (0.9, 0.97, 1.0, 1.02, 1.05):
            fx = zc.dk(st, k) - o.EPS
            fr = (prof(es, nb, r, k)[0] if k != 1.0 else prof_tau(es, nb, r, 0.0)[0]) - o.EPS
            say(f"D4 r = {r} kappa = {k}: x fixed (nu = 1) {fx:+.4e};  x, nu free {fr:+.10e}")
say("done")
