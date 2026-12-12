"""Batch AG scoring. Usage: python agscore.py c0|ag1|ag2|ag3|ag4|ag5. Prints every scored number."""
import sys, math, time
import numpy as np
import ocore as o, agcore as A
def P(*a): print(*a, flush=True)
T0 = time.time()
PTS = ((0.25, 0.43, 1.0), (0.5, 0.4, 1.9), (1.0, 0.7, 3.0))

def c0():
    P("AG0a: exact transformed blocks vs L (relative to max(1,|L|))")
    for (r, x, rho) in PTS:
        X = A.XL(r, x, rho); errs = []
        for nb in (1e5, 1e6):
            Xe, Pe = A.exact_transformed(r, x, rho, nb)
            errs.append(max(np.max(np.abs(Xe - X) / np.maximum(1, np.abs(X))), np.max(np.abs(Pe - A.DP @ X @ A.DP) / np.maximum(1, np.abs(X)))))
        P(f"   r={r} x={x} rho={rho}: err(1e5) = {errs[0]:.3e} err(1e6) = {errs[1]:.3e} ratio {errs[0]/errs[1]:.2f} "
          f"-> value {'PASS' if errs[1] < 1e-3 else 'FAIL'}, 1/nb scaling {'PASS' if 5 < errs[0]/errs[1] < 20 else 'FAIL'}")
    P("AG0b: delta_L vs ocore d_q at nb = 1e6 (and 1e5)")
    for (r, x, rho) in PTS:
        dl = A.delta_L(r, x, rho)
        for nb in (1e5, 1e6):
            st = o.State(1 - rho / (nb + 1), x, 1.0, nb, r); dq = st.d_q()
            P(f"   r={r} x={x} rho={rho} nb={nb:.0e}: delta_L = {dl:.10f} d_q = {dq:.10f} diff {dq-dl:+.2e} -> {'PASS' if abs(dq-dl) < 1e-4 else 'FAIL'}")
    P("AG0c: x = 0 vs additive-noise I(Q:S')")
    for (r, x, rho) in PTS:
        c, s = math.cosh(2*r), math.sinh(2*r); N = 2 * rho
        X = [[c, s], [s, c + N]]; Pm = [[c, -s], [-s, c + N]]
        a, b = A.delta_L(r, 0.0, rho), o.mi2(X, Pm)
        P(f"   r={r} rho={rho}: {a:.12f} vs {b:.12f} -> {'PASS' if abs(a-b) < 1e-12 else 'FAIL'}")
    P("AG0d: physicality (smallest symplectic eigenvalue of L)")
    for (r, x, rho) in PTS:
        X = A.XL(r, x, rho); L = np.linalg.cholesky(X); ev = np.linalg.eigvalsh(L.T @ (A.DP @ X @ A.DP) @ L)
        P(f"   r={r} x={x} rho={rho}: nu_min = {math.sqrt(min(ev)):.15f} -> {'PASS' if math.sqrt(min(ev)) >= 1 - 1e-12 else 'FAIL'}")

def rstar(eps=o.EPS, lo=0.2, hi=0.3):
    f = lambda r: A.rho_inf(r, eps) - 1
    fl, fh = f(lo), f(hi); P(f"   bracket f({lo}) = {fl:+.6e}, f({hi}) = {fh:+.6e}")
    assert fl < 0 < fh
    while hi - lo > 1e-9:
        m = 0.5 * (lo + hi)
        if f(m) < 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi)

def ag1():
    rs = rstar(); P(f"AG1: r* (limit model) = {rs:.9f}")
    P(f"   AG1 -> {'HOLD' if 0.2465 <= rs <= 0.2469 else 'SNAP' if 0.245 <= rs <= 0.249 else 'KILL'}")
def ag2():
    v = A.rho_inf(0.5); P(f"AG2: rho_inf(0.5) = {v:.9f}  (x* = {A.min_x(0.5, v)[1]:.6f})")
    P(f"   AG2 -> {'HOLD' if 1.8784 <= v <= 1.8790 else 'SNAP' if 1.877 <= v <= 1.880 else 'KILL'}")
    for r in (0.1, 0.2, 0.25, 0.3, 1.0, 2.0):
        P(f"   table r = {r}: rho_inf = {A.rho_inf(r):.9f}")
def ag3():
    rs = rstar(); v, x = A.min_x(rs, 1.0, 1e-12)
    P(f"AG3: at r* = {rs:.9f}, rho = 1: min delta = {v:.12f} x* = {x:.6f}")
    P(f"   AG3 -> {'HOLD' if 0.425 <= x <= 0.440 else 'SNAP' if 0.41 <= x <= 0.46 else 'KILL'}")
def ag4():
    v = A.rho_inf(4.0); P(f"AG4: rho_inf(4) = {v:.6f}  (x* = {A.min_x(4.0, v)[1]:.6f})")
    P(f"   AG4 -> {'HOLD' if 4.2 <= v <= 4.9 else 'SNAP' if 3.9 <= v <= 5.5 else 'KILL'}")
    for r in (2.5, 3.0, 3.5, 5.0, 6.0):
        P(f"   table r = {r}: rho_inf = {A.rho_inf(r):.6f}")
def ag5():
    rs = rstar(0.01, 0.02, 0.3); P(f"AG5: r*(eps = 0.01) = {rs:.9f}")
    P(f"   AG5 -> {'HOLD' if 0.08 <= rs <= 0.14 else 'SNAP' if 0.06 <= rs <= 0.18 else 'KILL'}")

if __name__ == "__main__":
    P(f"agscore.py {sys.argv[1]} start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    globals()[sys.argv[1]](); P(f"done in {time.time()-T0:.1f} s")
