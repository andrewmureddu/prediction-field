"""Batch S scoring: S0a-S0d and S1-S5, as registered in claude/predictions_gauss_s.md
(sha256 422195f06bee6651..., frozen 2026-11-28 03:50:40 UTC).
Usage: python3 sscore.py [checks|s12|s34|s5]
"""
import sys, time, math
import mpmath as mp
import score as S

T0 = time.time()
sec = sys.argv[1] if len(sys.argv) > 1 else "checks"
print(f"=== sscore {sec} start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC; mpmath {mp.__version__} ===", flush=True)
n = lambda v, d=12: mp.nstr(v, d)


def ratio_at(r, dps):
    mp.mp.dps = dps
    r = mp.mpf(r); N = mp.sinh(r) ** 2
    nq = S.threshold("q", r, 0.3 * N, 0.7 * N)
    e0 = S.eta_empty(nq, r)
    return N, nq, nq / N, e0


def bracket(kind, r, lo, hi, fac=10):
    """first sign change of slope going up a log grid from lo to hi."""
    a = mp.mpf(lo); sa = S.slope(kind, a, r)
    if sa >= 0: raise ValueError(f"slope at lo = {n(sa)} >= 0")
    while a < hi:
        b = a * fac; sb = S.slope(kind, b, r)
        if sb > 0: return a, b
        a, sa = b, sb
    raise ValueError("no sign change")


if sec == "checks":
    mp.mp.dps = 60
    print("--- S0a: mpmath core vs double-precision values (R)")
    rm = S.r_min()
    print(f"r_min = {n(rm, 15)}   (R: 0.0497236397)   diff = {n(rm - mp.mpf('0.0497236397'), 3)}")
    nq05 = S.threshold("q", mp.mpf("0.5"), 0.03, 0.3)
    print(f"r = 0.5: n_q0 (slope) = {n(nq05)}   (R0c: 0.086444)   rel diff = {n(nq05 / mp.mpf('0.086444') - 1, 3)}")
    r = mp.mpf(3); N = mp.sinh(r) ** 2
    nq3 = S.threshold("q", r, 0.3 * N, 0.7 * N)
    print(f"r = 3: n_q0 (slope) = {n(nq3)}  ratio = {n(nq3 / N)}   (R D2b: 0.4932)   rel diff = {n(nq3 / N / mp.mpf('0.4932') - 1, 3)}")
    mp.mp.dps = 80
    r = mp.mpf(8); N = mp.sinh(r) ** 2
    print(f"--- S0b: classical closed form at r = 8 (N = {n(N)}), dps = {mp.mp.dps}")
    rc, ec = S.rho_c(), S.eta_c()
    q = S.I0(ec, rc * N, r); c = S.I_cl(0, ec, rc)
    print(f"I0(eta = {n(ec, 8)}, nb = rho_c N) = {n(q, 15)}   I_cl = {n(c, 15)}   diff = {n(q - c, 3)} bits")
    print("--- S0c: mpmath x-slope vs classical slope at r = 8")
    for rho in ("0.3", "0.45"):
        rho = mp.mpf(rho); e0 = S.eta_empty(rho * N, r)
        sq = S.slope("q", rho * N, r, e0=e0); sc = S.slope_cl(e0, rho)
        print(f"rho = {n(rho, 3)}: eta*_0 = {n(e0, 10)}  slope_q = {n(sq)}  slope_cl = {n(sc)}  rel diff = {n(sq / sc - 1, 3)}")
    print("--- S0d: eta*_0 at n_q0, r = 8")
    nq8 = S.threshold("q", r, 0.3 * N, 0.7 * N)
    e0 = S.eta_empty(nq8, r)
    print(f"n_q0 = {n(nq8)}  eta*_0 = {n(e0, 12)}  1 - 2^(-eps/2) = {n(ec, 12)}  rel diff = {n(e0 / ec - 1, 3)}")

elif sec == "s12":
    mp.mp.dps = 80
    rc = S.rho_c()
    print(f"rho_c = 1/(1 + 2^(eps/2)) = {n(rc, 15)}")
    print("--- S1 and S2: ratio n_q0 / sinh^2 r by the slope route")
    for r, dps in ((5, 60), (6, 60), (7, 80), (8, 80)):
        N, nq, ra, e0 = ratio_at(r, dps)
        # step-size sensitivity: slope at the root with a 1000x larger step
        s_alt = S.slope("q", nq, mp.mpf(r), hstep=mp.mpf(10) ** (-(mp.mp.dps // 3) + 3))
        print(f"r = {r} (dps {dps}): N = {n(N)}  n_q0 = {n(nq, 15)}  ratio = {n(ra, 15)}  "
              f"rho_c - ratio = {n(rc - ra, 6)}  N (rho_c - ratio) = {n(N * (rc - ra), 6)}  eta*_0 = {n(e0, 10)}  "
              f"slope at root with 1000x step = {n(s_alt, 3)}", flush=True)
    print("S1 criterion |ratio(8) - rho_c| < 1e-5 ; S2 criterion: below rho_c and N gap in [0.2, 0.8] at r = 6, 7, 8")

elif sec == "s34":
    mp.mp.dps = 60
    r = mp.mpf(3); N = mp.sinh(r) ** 2
    print("--- S3: heterodyne threshold vs quantum threshold at r = 3 (slope route)")
    nq = S.threshold("q", r, 0.3 * N, 0.7 * N)
    lo, hi = bracket("het", r, mp.mpf("0.01") * N, N, fac=2)
    nh = S.threshold("het", r, lo, hi)
    print(f"n_q0 = {n(nq)}  n_c^het = {n(nh)}  ratio n_c^het / n_q0 = {n(nh / nq)}   (band [0.93, 1.00))", flush=True)
    print("--- S4: full gains at r = 3, y = 0, nb = N/4 (ocore, double precision)")
    import ocore as o
    Nf = math.sinh(3.0) ** 2; nb = Nf / 4
    gq = o.gain("q", 0.0, nb, 3.0); gh = o.gain("het", 0.0, nb, 3.0)
    print(f"nb = {nb:.6f}  G_q = {gq['G']:.8f} (x* = {gq['x']:.6g})  G_het = {gh['G']:.8f} (x* = {gh['x']:.6g})  "
          f"G_het/G_q = {gh['G'] / gq['G']:.6f}   (band [0.90, 1.02])", flush=True)

elif sec == "s5":
    print("--- S5: C = n_q0 / [sinh^2 r (1 - eta*_0)] at r = r_min (1 + delta)")
    for d, dps in (("1e-3", 60), ("1e-4", 80), ("1e-5", 80)):
        mp.mp.dps = dps
        rm = S.r_min(); r = rm * (1 + mp.mpf(d)); N = mp.sinh(r) ** 2
        lo, hi = bracket("q", r, N * mp.mpf(10) ** -12, N)
        nq = S.threshold("q", r, lo, hi)
        e0 = S.eta_empty(nq, r)
        C = nq / (N * (1 - e0))
        print(f"delta = {d} (dps {dps}): r = {n(r, 15)}  N = {n(N)}  n_q0 = {n(nq)}  1 - eta*_0 = {n(1 - e0)}  "
              f"C = {n(C, 10)}  n_q0/N = {n(nq / N)}", flush=True)
    print("S5 criterion: |C(1e-5)/C(1e-4) - 1| < 0.02 and C(1e-5) in [0.84, 0.95]")

print(f"=== {sec} done in {time.time() - T0:.1f} s ===")
