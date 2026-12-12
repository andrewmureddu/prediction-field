"""Batch AE diagnostics (UNREGISTERED; written after AE1-AE5 were scored). Usage: python aediag.py d1|d2|d3"""
import sys, math, time
import numpy as np
from scipy.optimize import minimize
import ocore as o, vcore as v, aecore as E
def P(*a): print(*a, flush=True)

def feas(eta, y, nb, n=241):
    """exact J feasibility at x = 1: max over a, b in the positive cone of g of g(a)g(b) - (1-ab)^2."""
    A, B, C = E.coeffs(eta, 1.0, y, nb); D = B * B / 4 - A * C
    if D <= 0: return -1.0, None
    r = math.sqrt(D) / C; t1, t2 = B / (2 * C) - r, B / (2 * C) + r
    ts = np.linspace(t1, t2, n); gs = -C * ts ** 2 + B * ts - A
    H = np.outer(gs, gs) - (1 - np.outer(ts, ts)) ** 2
    i, j = np.unravel_index(np.argmax(H), H.shape)
    f = lambda z: -((-C*z[0]**2+B*z[0]-A)*(-C*z[1]**2+B*z[1]-A) - (1-z[0]*z[1])**2) if t1 <= z[0] <= t2 and t1 <= z[1] <= t2 else 1e9
    res = minimize(f, [ts[i], ts[j]], method="Nelder-Mead", options=dict(xatol=1e-13, fatol=1e-16))
    return max(-res.fun, H[i, j]), res.x

def eta_true(nb, y):
    lo, hi = 1e-6, 1 - 1e-9
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if feas(m, y, nb)[0] >= 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi)

def eta_new(nb, y):
    """corrected closed form: n(1-y) <= 1: n(n+1)y X = (n+1+ny)^2; else (n+1)y X = 4(1+ny); X = (1+eta)^2/eta."""
    X = (nb + 1 + nb * y) ** 2 / (nb * (nb + 1) * y) if nb * (1 - y) <= 1 else 4 * (1 + nb * y) / ((nb + 1) * y)
    q = X - 2
    return (q - math.sqrt(q * q - 4)) / 2

def d1():
    P("D1: exact J feasibility threshold vs registered eta_D and corrected closed form")
    for nb in (0.05, 0.3, 1.0, 3.0, 10.0):
        for y in (1.0, 0.7, 0.5, 0.3, 0.1, 0.02):
            et = eta_true(nb, y); ed = E.eta_D(nb, y); en = eta_new(nb, y)
            fv, ab = feas(et * (1 - 1e-6), y, nb)
            P(f"   nb={nb:<5} y={y:<4} n(1-y)={nb*(1-y):6.3f}: eta_true={et:.10f} eta_D(reg)={ed:.10f} ({(ed/et-1)*100:+.3f}%) "
              f"eta_new={en:.10f} ({(en/et-1):+.1e})  optimum a={ab[0]:.6f} b={ab[1]:.6f}")

def d2():
    P("D2: AE5 recomputed with the exact threshold (r = 0.5, nb = 1)")
    f = lambda y: o.gain("q", y, 1.0, 0.5)["es"] - eta_true(1.0, y)
    for y in (0.2, 0.25, 0.26, 0.27, 0.3):
        P(f"   y={y}: eta*_q={o.gain('q', y, 1.0, 0.5)['es']:.9f} eta_true={eta_true(1.0, y):.9f} eta_new={eta_new(1.0, y):.9f}")
    lo, hi = 0.25, 0.3
    assert f(lo) > 0 > f(hi)
    while hi - lo > 1e-7:
        m = 0.5 * (lo + hi)
        if f(m) > 0: lo = m
        else: hi = m
    yD = 0.5 * (lo + hi); P(f"   y_D(exact) = {yD:.7f}")
    for fac in (0.98, 1.02):
        y = yD * fac; es = o.gain("q", y, 1.0, 0.5)["es"]
        fv, ab = feas(es, y, 1.0)
        A, B, C = E.coeffs(es, 1.0, y, 1.0); a, b = ab if ab is not None else (1.0, 1.0)
        ga, gb = -C*a*a+B*a-A, -C*b*b+B*b-A
        seed = []
        if fv >= 0:
            c = abs(1 - a * b); nu = max(math.sqrt(ga * gb) / c, 1.0) if c > 1e-12 else 1.0
            s = 0.25 * math.log(gb / ga) if ga > 0 and gb > 0 else 0.0
            seed = [v.pack(1.0, a, b, s, nu)]
        val, z = v.m_J(es, y, 1.0, 0.5, extra=seed)
        P(f"   {fac}*y_D: eta*_q={es:.9f} feas={fv:+.3e} (a={a:.6f}, b={b:.6f}) min_J delta={val:.4e} {v.fmt(z)}")

def d3():
    P("D3: AE0b's discrepancy: min_J delta at eta*_q near nb_0 (r = 0.5, y = 1)")
    for nb in (0.0453, 0.04534, 0.04535, 0.04538, 0.0454, 0.045405, 0.04541, 0.04545, 0.0455):
        es = o.gain("q", 1.0, nb, 0.5)["es"]
        rec = E.record(es, 1.0, nb) if E.Delta(es, 1.0, nb) > 0 else None
        val, z = v.m_J(es, 1.0, nb, 0.5, extra=[E.pack_rec(rec)] if rec else [])
        P(f"   nb={nb}: eta*_q={es:.10f} nb/(nb+1)={nb/(1+nb):.10f} min_J delta={val:.3e}")

if __name__ == "__main__":
    P(f"aediag.py {sys.argv[1]} (UNREGISTERED) start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC"); t = time.time()
    globals()[sys.argv[1]](); P(f"done in {time.time()-t:.1f} s")
