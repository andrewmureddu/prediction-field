"""Batch Z diagnostic D5 (UNREGISTERED): along the y = 1 plateau, are the conditional (Q, S') covariances identical,
and what is invariant? Points re-optimised over (x, nu) at fixed kappa, as in zdiag.py d1."""
import math, time
import numpy as np
from scipy.optimize import minimize
import ocore as o, zcore as zc
print(f"######## d5 (UNREGISTERED)  start {time.strftime('%H:%M:%S', time.gmtime())} UTC", flush=True)
def cond(st, a, b, sx, sp):
    va = np.array([1.0, -a]); ub = np.array([1.0, b])
    cx = st.Cx @ va; cp = st.Cp @ ub
    return (st.XA - np.outer(cx, cx) / (va @ st.XB @ va + sx), st.PA - np.outer(cp, cp) / (ub @ st.PB @ ub + sp))
for r, ks in ((0.25, (0.95, 0.97, 1.0, 1.03, 1.05)), (0.5, (1.01, 1.03, 1.05))):
    nb = zc.ROOTS[r][0]; es = o.gain("q", 1.0, nb, r)["es"]
    print(f"D5 r = {r} n = {nb} eta*_q = {es:.12f}", flush=True)
    for k in ks:
        def f(z):
            x = math.sin(z[0]) ** 2
            n = z[1] ** 2 if k == 1.0 else (1 + z[1] ** 2) * abs(1 - k * k)
            return zc.d_Jt(o.State(es, x, 1.0, nb, r), k, k, n, n)
        best = min((minimize(f, [math.asin(math.sqrt(x0)), z1], method="Nelder-Mead",
                    options=dict(maxfev=4000, xatol=1e-12, fatol=1e-17, adaptive=True))
                    for x0 in (0.7, 0.85, 0.95) for z1 in (0.2, 0.6, 1.5, 3.0)), key=lambda q: q.fun)
        x = math.sin(best.x[0]) ** 2
        n = best.x[1] ** 2 if k == 1.0 else (1 + best.x[1] ** 2) * abs(1 - k * k)
        st = o.State(es, x, 1.0, nb, r)
        Xc, Pc = cond(st, k, k, n, n)
        # unconditioned (Q, S') blocks and the record's two weights
        print(f"   k = {k:<5} x = {x:.8f} noise = {n:.8f} delta - eps = {best.fun - o.EPS:+.10e}", flush=True)
        print(f"      Xc = [{Xc[0,0]:.9f} {Xc[0,1]:.9f} {Xc[1,1]:.9f}]  Pc = [{Pc[0,0]:.9f} {Pc[0,1]:.9f} {Pc[1,1]:.9f}]"
              f"  XA_SS = {st.XA[1,1]:.9f}", flush=True)
