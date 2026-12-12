"""Batch X independent check. Imports nothing from batch X or W.
Route: tcore.py (batch T): numerical Richardson slopes of delta_q and delta_het from the explicit covariance,
eta*_empty by secant/bisection, thresholds by bisection in ln n. Pure-loss f written separately with
log2-entropies h(n) and mp.findroot.
usage: python3 indep_x.py c1 | rlo | onset
"""
import sys, time
import mpmath as mp
import tcore as T

P = lambda *a: print(*a, flush=True)
ns = lambda v, d=15: mp.nstr(v, d)


def thr(kind, r, eps, width="1e-3"):
    T.set_eps(eps); T.set_model("Q")
    mp.mp.dps = 80
    g = T.wigner_guess(r); w = mp.mpf(width)
    return T.threshold(kind, r, g * (1 - w), g * (1 + w))


def c1():
    P("== independent c1 and kappa at r = 7 (tcore numerical slopes, bisection to 1e-30)")
    for eps in ["3", "2"]:
        t0 = time.time()
        nq = thr("q", 7, eps); nh = thr("het", 7, eps)
        N = T.N_of(7)
        cq = N * (N * (T.rho_c() - nq / N) - T.offset())
        ch = N * (N * (T.rho_c() - nh / N) - T.offset())
        P(f"  eps={eps} r=7: n_q0={ns(nq, 28)} n_het={ns(nh, 28)}")
        P(f"      c1_Q(7)={ns(cq, 12)} c1_het(7)={ns(ch, 12)} kappa(7)={ns(N ** 2 * (1 - nh / nq), 12)}  ({time.time() - t0:.0f}s)")


def h(n):
    n = mp.mpf(n)
    return mp.mpf(0) if n == 0 else ((n + 1) * mp.log(n + 1) - n * mp.log(n)) / mp.log(2)


def f_pure(r, eps):
    """n = 0: heterodyne-record slope sign function, from h() (bits) and findroot for eta."""
    N = mp.sinh(r) ** 2
    F = lambda eta: h(N) + h(eta * N) - h((1 - eta) * N) - mp.mpf(eps)
    eta = mp.findroot(F, mp.mpf("0.03") if mp.mpf(eps) < 1 else mp.mpf("0.4"))
    u, v = (1 - eta) * N, eta * N
    return (1 + u) * mp.log((u + 1) / u) - v * mp.log((v + 1) / v) - (1 + N) * mp.log((N + 1) / N)


def rlo():
    mp.mp.dps = 40
    P("== independent r_lo (pure loss, findroot)")
    for eps, x0 in [("0.05", "0.36"), ("1", "0.58")]:
        rl = mp.findroot(lambda r: f_pure(r, eps), mp.mpf(x0))
        P(f"  eps={eps}: r_lo = {ns(rl, 15)}")


def onset():
    mp.mp.dps = 60
    T.set_eps("0.05"); T.set_model("Q")
    rl = mp.findroot(lambda r: f_pure(r, "0.05"), mp.mpf("0.36"))
    P(f"== independent onset check, r_lo = {ns(rl, 15)}")
    rb = rl * (1 - mp.mpf("1e-4"))
    signs = []
    for e_ in range(-12, -1):
        nb = mp.mpf(10) ** e_
        signs.append(T.slope("het", nb, rb) > 0)
    P(f"  r_lo(1 - 1e-4): tcore het slope > 0 at all n = 1e-12..1e-2: {all(signs)}")
    for d in ["1e-4", "1e-5"]:
        r = rl * (1 + mp.mpf(d))
        n = T.threshold("het", r, mp.mpf("1e-12"), mp.mpf("1e-3"), rel=mp.mpf("1e-20"))
        P(f"  delta={d}: n_c^het (tcore) = {ns(n, 15)}")


if __name__ == "__main__":
    sec = sys.argv[1]
    t0 = time.time()
    P(f"# indep_x.py {sec}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC  mpmath {mp.__version__}")
    {"c1": c1, "rlo": rlo, "onset": onset}[sec]()
    P(f"# {sec} done in {time.time() - t0:.1f}s")
