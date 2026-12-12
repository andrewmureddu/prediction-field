"""Independent check for batch AC. Imports nothing from batches W, X or AC.
Route: tcore.py (batch T) numerical Richardson slopes from the explicit 4-mode covariance and its own
secant/bisection empty threshold; thresholds by bisection in ln n; c1 constants re-typed here from X's
printed formulas (not imported). Usage: python3 indep_ac.py [c2|e|kappa]
"""
import sys, time
import mpmath as mp
import tcore as T

mp.mp.dps = 60


def consts(eps):
    eps = mp.mpf(eps)
    k = mp.power(2, -eps / 2); t = 1 + k
    KI = 1 + t * t - (3 + 2 * k) / (k * k)
    return dict(SC=-1 / (4 * t), Q=-1 / (4 * t) - t / 24 + k * KI / (48 * t * t),
                het=-1 / (4 * t) + (1 - k) * t / (24 * k) + k * KI / (48 * t * t))


def thr(model, r, eps):
    T.set_eps(eps)
    T.set_model("SC" if model == "SC" else "Q")
    kind = "het" if model == "het" else "q"
    g0 = T.wigner_guess(r)
    return T.threshold(kind, r, g0 * (1 - mp.mpf("1e-3")), g0 * (1 + mp.mpf("1e-3")), rel=mp.mpf("1e-34"))


def c2_route(model, eps):
    c1inf = consts(eps)[model]
    T.set_eps(eps)
    out = []
    for r in (7, 8):
        n = thr(model, r, eps)
        T.set_eps(eps)
        N = T.N_of(r)
        c1 = N * (T.rho_c() * N - n - T.offset())
        c2 = N * (c1 - c1inf)
        out.append((N, c2, n))
        print(f"  {model} eps={eps} r={r}: n = {mp.nstr(n, 28)}  c2(N) = {mp.nstr(c2, 12)}")
    (Na, ca, _), (Nb, cb, _) = out
    c2x = (Nb * cb - Na * ca) / (Nb - Na)
    print(f"  {model} eps={eps}: c2 (Richardson 7, 8) = {mp.nstr(c2x, 12)};  -c1_inf/2 = {mp.nstr(-c1inf / 2, 12)};  diff = {mp.nstr(c2x + c1inf / 2, 3)}")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "c2"
    t0 = time.time()
    if which == "c2":
        print("== indep c2 (AC1, AC2, AC3)")
        c2_route("Q", 5); c2_route("het", 5); c2_route("SC", 1)
    if which == "e":
        print("== indep e(N') (AC4), Q eps = 1")
        c1 = consts(1)["Q"]
        vals = []
        for r in (7, 8):
            n = thr("Q", r, 1)
            T.set_eps(1)
            Np = T.N_of(r) + mp.mpf(1) / 2
            e = Np ** 2 * (n + mp.mpf(1) / 2 - T.rho_c() * Np + c1 / Np)
            vals.append(Np * e)
            print(f"  r={r}: e = {mp.nstr(e, 12)}  N'e = {mp.nstr(Np * e, 12)}")
        print(f"  relative change of N'e: {mp.nstr(abs(vals[1] - vals[0]) / abs(vals[1]), 3)}")
    if which == "kappa":
        print("== indep kappa_1 (AC5), eps = 5")
        u = mp.power(2, mp.mpf(5) / 2); kinf = (1 + u) ** 2 / 24
        pts = []
        for r in (7, 8):
            nq = thr("Q", r, 5); nh = thr("het", r, 5)
            N = T.N_of(r)
            kap = N * N * (1 - nh / nq)
            pts.append((N, N * (kap - kinf)))
            print(f"  r={r}: kappa(N) = {mp.nstr(kap, 15)}  N(kappa - kinf) = {mp.nstr(N * (kap - kinf), 12)}")
        (Na, a), (Nb, b) = pts
        k1 = (Nb * b - Na * a) / (Nb - Na)
        print(f"  kappa_1 (Richardson) = {mp.nstr(k1, 12)};  (1+u)^2(u-1)/48 = {mp.nstr((1 + u) ** 2 * (u - 1) / 48, 12)}")
    print(f"[{which}] time {time.time() - t0:.1f} s")
