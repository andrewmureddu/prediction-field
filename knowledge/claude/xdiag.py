"""Batch X diagnostics D1-D4 (unregistered; written after X1-X5 were scored)."""
import time, mpmath as mp
import xcore as X
P = lambda *a: print(*a, flush=True)
ns = lambda v, d=12: mp.nstr(v, d)
P(f"# xdiag.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
mp.mp.dps = 80
P("== D1: formulas across eps, and the eps -> 0 limits (-5/24, -1/8, -1/12, 1/6)")
for eps in ["1e-8", "0.01", "0.2", "0.5", "1", "2", "3", "5"]:
    F = X.formulas(eps)
    P(f"  eps={eps}: c1_Q={ns(F['c_q'])} c1_SC={ns(F['c_sc'])} curvature={ns(F['c_q'] - F['c_sc'])} c1_het={ns(F['c_het'])} kappa={ns(F['kappa'])}")
P("  T D3 (r = 7): eps 0.01: -0.20862 / -0.12522 / -0.08341 / kappa 0.16725; 0.2: -0.21431 / -0.12933; 0.5: -0.22405 / -0.13580")
P("== D4: c2 in c1(N) = c1inf + c2/N, from r = 7, 8 (eps = 0.05, 1, 3)")
for eps in ["0.05", "1", "3"]:
    F = X.formulas(eps)
    cs = {}
    for r in [7, 8]:
        mp.mp.dps = 80 if r < 8 else 120
        cs[r] = X.c1_of(X.threshold("q", r, eps), r, eps)
    mp.mp.dps = 120
    c2 = [(cs[r] - F['c_q']) * X.N_of(r) for r in (7, 8)]
    P(f"  eps={eps}: (c1(N) - c1inf)*N = {ns(c2[0], 8)} (r=7), {ns(c2[1], 8)} (r=8)")
mp.mp.dps = 60
P("== D2: the onset form above r_lo (eps = 0.05)")
rl = X.r_lo("0.05")
for e in range(3, 9):
    d = mp.mpf(10) ** -e; r = rl * (1 + d)
    lo = mp.mpf("1e-50"); hi = None
    for ee in range(-40, 0):
        nb = mp.mpf(10) ** ee
        if X.slope_at("het", nb, r, "0.05")[0] > 0: hi = nb; break
        lo = nb
    n = X.het_threshold_small(r, "0.05", lo, hi)
    P(f"  delta=1e-{e}: n_c={ns(n, 10)}  n_c ln(1/n_c)/delta={ns(n * mp.log(1 / n) / d, 8)}  n_c/delta={ns(n / d, 8)}")
P("== D3: n_c^het / n_q0 across r (eps = 0.05, closed forms)")
mp.mp.dps = 80
for r in ["0.36", "0.4", "0.5", "1", "2", "3"]:
    r = mp.mpf(r)
    nq, _ = X.W.nq0(r, "0.05")
    lo = mp.mpf("1e-30"); hi = None
    for ee in range(-25, 4):
        nb = mp.mpf(10) ** ee
        if X.slope_at("het", nb, r, "0.05")[0] > 0: hi = nb; break
        lo = nb
    nh = X.het_threshold_small(r, "0.05", lo, hi)
    P(f"  r={ns(r, 3)}: n_q0={ns(nq, 10)} n_c^het={ns(nh, 10)} ratio={ns(nh / nq, 8)}")
P("# xdiag done")
