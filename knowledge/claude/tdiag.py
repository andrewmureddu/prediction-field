"""Batch T unregistered diagnostics (written after T1-T5 were scored).
D1: is the semi-classical heterodyne slope identical to the held-F slope at every nb and r?
D2: c1 decomposition at r = 7: Q held, Q het, SC.
D3: c1 and kappa across eps.
"""
import time
import mpmath as mp
import tcore as T

P = lambda *a: print(*a, flush=True)
ns = lambda v, d=12: mp.nstr(v, d)
t0 = time.time()
P(f"# tdiag.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")

P("== D1 (unregistered): SC slopes, held F vs heterodyne of F")
mp.mp.dps = 50; T.set_model("SC"); T.set_eps("0.05")
for r in ["0.3", "0.5", "1", "3"]:
    for nb in ["0.01", "0.1", "1", "10"]:
        e = T.eta_empty(mp.mpf(nb), mp.mpf(r))
        a = T.slope("q", mp.mpf(nb), mp.mpf(r), hstep=mp.mpf("1e-16"), e0=e)
        b = T.slope("het", mp.mpf(nb), mp.mpf(r), hstep=mp.mpf("1e-16"), e0=e)
        P(f"  r={r} nb={nb}: slope_q={ns(a, 14)} slope_het={ns(b, 14)} diff={ns(a - b, 3)}")
P("  finite x (SC, r = 1, nb = 0.5, eta*): delta_q vs delta_het")
e = T.eta_empty(mp.mpf("0.5"), 1)
for x in ["0.01", "0.1", "0.5"]:
    P(f"   x={x}: {ns(T.d_q(e, mp.mpf(x), mp.mpf('0.5'), 1), 14)}  {ns(T.d_het(e, mp.mpf(x), mp.mpf('0.5'), 1), 14)}")

P("== D2 (unregistered): c1 = N*(N*rho_c - n - offset) at r = 7, eps = 0.05")
mp.mp.dps = 80
for model, kind in [("Q", "q"), ("Q", "het"), ("SC", "q")]:
    T.set_model(model)
    g = T.wigner_guess(7); n = T.threshold(kind, 7, g * (1 - mp.mpf("1e-3")), g * (1 + mp.mpf("1e-3")))
    N = T.N_of(7)
    P(f"  {model}/{kind}: n={ns(n, 22)} c1={ns(N * (T.rho_c() * N - n - T.offset()), 12)}")

P("== D3 (unregistered): c1_Q, c1_SC and kappa_Q across eps at r = 7")
for eps in ["0.01", "0.05", "0.2", "0.5", "1"]:
    T.set_eps(eps); N = T.N_of(7); row = []
    for model, kind in [("Q", "q"), ("SC", "q"), ("Q", "het")]:
        T.set_model(model)
        g = T.wigner_guess(7); n = T.threshold(kind, 7, g * (1 - mp.mpf("1e-3")), g * (1 + mp.mpf("1e-3")))
        row.append(n)
    c1q = N * (T.rho_c() * N - row[0] - T.offset()); c1s = N * (T.rho_c() * N - row[1] - T.offset())
    kap = N ** 2 * (1 - row[2] / row[0])
    P(f"  eps={eps}: rho_c={ns(T.rho_c(), 10)} c1_Q={ns(c1q, 10)} c1_SC={ns(c1s, 10)} c1_Q-c1_SC={ns(c1q - c1s, 10)}"
      f" kappa_Q={ns(kap, 10)} kappa_Q*rho_c={ns(kap * T.rho_c(), 10)}  ({time.time() - t0:.0f}s)")
P(f"# done in {time.time() - t0:.1f}s")
