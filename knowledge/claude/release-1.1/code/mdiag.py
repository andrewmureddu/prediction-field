"""
Batch M, unregistered diagnostics (written after M1-M5 were scored).
python3 mdiag.py <part>   part in: E1, E2, E3
E1  the dead-zone breaker at finite x: homodyne of x_F cos(th) - x_R sin(th) in the I model (r = 0.5); direct slope along
    the eigenvector, best angle, and the screening gain eta*_v / eta*_empty - 1 at n = 0.1 and 0.2 (y = 1, 0.5)
E2  why there is no r_c: with kappa < 0 and c_q > 0 the small-w law -|kappa| w ln(1/w) + c_q w is minimised at
    w_opt = exp(-1 - c_q/|kappa|). The lost light is only 1 - eta ~ m/n, so x* = min(1, w_opt/(1 - eta)) and x* -> 1 for
    every r once n > n_x(r) = (1 - eta) n / w_opt. Checked against direct minimisation at eta*_empty (r = 0.25, 0.3, 0.5).
E3  R(r) at larger r (2, 4, 6)
"""
import sys, time
import mpmath as mp
import kcore as k, lcore as L, mcore as M

PART = sys.argv[1]
T0 = time.time()
N_ = lambda v, d=8: mp.nstr(v, d)
def tm(): return f"[{time.time() - T0:.0f}s]"
def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

if PART == "E1":
    mp.mp.dps = 30
    hr("E1 I model, r = 0.5: joint homodyne of x_F cos(th) - x_R sin(th) on the dead zone")
    for nb, y in (("0.1", "1"), ("0.1", "0.5"), ("0.2", "1"), ("0.05", "0.25")):
        nbm, ym = mp.mpf(nb), mp.mpf(y)
        e0 = L.I_eta_empty(nbm)
        hh = mp.mpf("1e-12")
        V = M.I_full(e0, hh / (1 - e0), ym, nbm); I0 = k.I_I0(e0, nbm)
        sl = lambda th: (M.I_delta_quad(V, [mp.cos(th), 0, -mp.sin(th), 0])[0] - I0) / hh
        bmin, thb = k.golden(sl, mp.mpf(0), mp.pi / 2, mp.mpf("1e-8"))
        # finite x
        def dv(e, x, th):
            Vx = M.I_full(e, x, ym, nbm)
            return M.I_delta_quad(Vx, [mp.cos(th), 0, -mp.sin(th), 0])[0]
        def m(e, ths=None):
            ths = ths or [mp.pi / 2 * i / 8 for i in range(9)] + [thb]
            best = (mp.inf, None, None)
            for th in ths:
                v, xm = M.minx(lambda x: dv(e, x, th), mp.mpf("1e-6"))
                if v < best[0]: best = (v, xm, th)
            return best
        m0 = m(e0)
        line = f"  n {nb} y {y}: eta*_empty {N_(e0)}  best direct slope {N_(bmin, 6)} at th {N_(thb, 5)} (tan {N_(mp.tan(thb), 4)})  " \
               f"min_x,th delta_v - eps at eta*_empty {N_(m0[0] - k.EPS, 5)} (x {N_(m0[1], 4)}, th {N_(m0[2], 4)})"
        if m0[0] < k.EPS:
            es = k.H_eta_star(lambda e: m(e, [m0[2]])[0], e0 * (1 - mp.mpf("1e-9")), mp.mpf("1e-7"))
            line += f"  eta*_v {N_(es)}  G_v {N_(es / e0 - 1, 6)} (angle fixed at its eta*_empty best: a lower bound)"
        print(line + f"  {tm()}", flush=True)
        # heterodyne key at the same point, for contrast
        mh, xh = M.minx(lambda x: k.I_delta_het(e0, x, ym, nbm), mp.mpf("1e-6"))
        print(f"      heterodyne key at eta*_empty: min_x delta_het - eps {N_(mh - k.EPS, 5)} (x {N_(xh, 4)})", flush=True)

if PART == "E2":
    mp.mp.dps = 60
    hr("E2 large-n quantum best share: predicted x* = min(1, w_opt/(1 - eta)) vs direct minimisation at eta*_empty")
    W = [mp.mpf(10) ** (-p) for p in (25, 35)]
    for r in ("0.25", "0.3", "0.5"):
        rm = mp.mpf(r)
        for nb in ("1e3", "1e4", "1e5", "1e6"):
            nbm = mp.mpf(nb); e0 = L.H_eta_empty(nbm, rm); I0 = k.H_I0(e0, nbm, rm)
            f = [(k.H_delta_q(e0, w / (1 - e0), nbm, rm) - I0) / w for w in W]
            Ls = [mp.log(1 / w) for w in W]
            kap = (f[0] - f[1]) / (Ls[0] - Ls[1]); c = f[0] - kap * Ls[0]
            wopt = mp.exp(-1 - c / abs(kap))
            xpred = min(mp.mpf(1), wopt / (1 - e0))
            nx = (1 - e0) * nbm / wopt
            # direct: minimise over log x then compare endpoint x = 1
            g = lambda lx: k.H_delta_q(e0, mp.mpf(10) ** lx, nbm, rm)
            v, lx = k.golden(g, mp.mpf(-8), mp.mpf(0), mp.mpf("1e-6"))
            v1 = k.H_delta_q(e0, 1, nbm, rm)
            xd = mp.mpf(10) ** lx if v < v1 else mp.mpf(1)
            print(f"  r {r} n {nb}: 1-eta {N_(1 - e0, 5)}  kappa {N_(kap, 6)}  c_q {N_(c, 6)}  w_opt {N_(wopt, 5)}  "
                  f"x* predicted {N_(xpred, 5)}  direct {N_(xd, 5)}  n_x(r) {N_(nx, 5)}  {tm()}", flush=True)

if PART == "E3":
    mp.mp.dps = 30
    hr("E3 quantum fraction R(r) at larger r (n = 0)")
    for r in ("2", "4", "6"):
        rm = mp.mpf(r)
        Gq, xq, e0, _ = M.gain_pl(rm, "q"); Gh, xh, _, _ = M.gain_pl(rm, "het")
        print(f"  r {r}: eta*_empty {N_(e0, 6)}  G(0) {N_(Gq, 8)}  G_het(0) {N_(Gh, 8)} (x* {N_(xh, 5)})  R {N_(Gh / Gq, 6)}  {tm()}", flush=True)

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
