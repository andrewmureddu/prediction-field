"""Batch AE scoring. Prints every scored number. Usage: python aescore.py <section>
Sections: c0 (AE0a-AE0d), ae1, ae2, ae3, ae4, ae5."""
import sys, math, time
import numpy as np
import ocore as o
import vcore as v
import aecore as E

ZERO, POS = 1e-10, 1e-9
T0 = time.time()
def P(*a): print(*a, flush=True)


def sign_at(eta, y, nb, r):
    rec = E.record(eta, y, nb)
    pk = E.pack_rec(rec) if rec else None
    extra = [pk] if pk else []
    val, z = E.minJ(eta, y, nb, r, extra=extra)
    return val, z


def c0():
    rng = np.random.default_rng(5)
    P("AE0c: g coefficients vs ocore.State blocks")
    worst = 0
    for _ in range(3):
        eta, x, y, nb, r = rng.uniform(0.02, 0.6), rng.uniform(0.1, 1), rng.uniform(0.1, 1), rng.uniform(0.01, 3), rng.uniform(0.2, 1.2)
        st = o.State(eta, x, y, nb, r)
        A, B, C = E.coeffs(eta, x, y, nb)
        for t in (0.3, 1.0, 2.2):
            vv = np.array([1.0, -t]); cx = st.Cx @ vv
            f = st.XA[0, 1] * (vv @ st.XB @ vv) - cx[0] * cx[1]
            gt = -f / st.XA[0, 1]
            err = abs(gt - E.g(t, A, B, C)) / max(1, abs(gt)); worst = max(worst, err)
            P(f"   eta={eta:.4f} x={x:.4f} y={y:.4f} nb={nb:.4f} r={r:.4f} t={t}: g direct {gt:+.15e} closed {E.g(t, A, B, C):+.15e}")
    P(f"   AE0c worst rel err {worst:.2e} -> {'PASS' if worst < 1e-12 else 'FAIL'}")
    P("AE0a: closed-form record at eta_D(1 - 1e-3)")
    ok = True
    for (nb, y, r) in ((0.05, 1, 0.5), (0.3, 1, 0.25), (1, 1, 1), (0.3, 0.5, 0.5), (1, 0.5, 0.5), (3, 0.3, 0.5)):
        eD = E.eta_D(nb, y); eta = eD * (1 - 1e-3)
        rec = E.record(eta, y, nb)
        d, x12, p12 = E.d_record(eta, y, nb, r, rec)
        ok &= (d < 1e-10)
        P(f"   nb={nb} y={y} r={r}: eta_D={eD:.10f} rec a={rec[0]:.6f} b={rec[1]:.6f} sx={rec[2]:.3e} sp={rec[3]:.3e} "
          f"ab={rec[0]*rec[1]:.6f} AK slack sx*sp-(1-ab)^2={rec[2]*rec[3]-(1-rec[0]*rec[1])**2:+.3e} delta={d:.3e} Xc12={x12:+.2e} Pc12={p12:+.2e}")
    P(f"   AE0a -> {'PASS' if ok else 'FAIL'}")
    P("AE0d: y = 1 double root at eta_D(1 - 1e-6)")
    for nb in (0.05, 0.3, 1.0):
        rec = E.record(E.eta_D(nb, 1) * (1 - 1e-6), 1.0, nb)
        P(f"   nb={nb}: roots {rec[0]:.6f}, {rec[1]:.6f} -> {'PASS' if abs(rec[0]-1) < 1e-2 and abs(rec[1]-1) < 1e-2 else 'FAIL'}")
    P("AE0b: root of eta*_q(nb) - nb/(nb+1) at r = 0.5, y = 1")
    n0 = nb0(1.0, 0.5, 0.04, 0.05)
    P(f"   nb_0 = {n0:.7f} -> {'PASS' if 0.04533 <= n0 <= 0.04536 else 'FAIL'} (AD bracket [0.04534, 0.04535] +- 1e-5)")


def nb0(y, r, lo, hi, tol=1e-8):
    f = lambda n: o.gain("q", y, n, r)["es"] - E.eta_D(n, y)
    fl, fh = f(lo), f(hi)
    P(f"   bracket: f({lo}) = {fl:+.6e}, f({hi}) = {fh:+.6e}  (f = eta*_q - eta_D)")
    assert fl > 0 > fh
    while hi - lo > tol:
        m = 0.5 * (lo + hi); fm = f(m)
        if fm > 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi)


def signs(pts, extra_eta=()):
    res = []
    for (nb, y, r) in pts:
        eD = E.eta_D(nb, y)
        for fac, want in ((0.98, "zero"), (1.05, "pos")):
            t = time.time(); val, z = sign_at(eD * fac, y, nb, r)
            got = "zero" if val < ZERO else ("pos" if val > POS else "gray")
            res.append(got == want)
            P(f"   nb={nb} y={y} r={r}: eta_D={eD:.10f} eta={fac}*eta_D: min_J delta = {val:.4e} ({got}, want {want}) {v.fmt(z)} [{time.time()-t:.1f} s]")
    for (nb, y, r, eta, want) in extra_eta:
        val, z = sign_at(eta, y, nb, r)
        got = "zero" if val < ZERO else ("pos" if val > POS else "gray")
        res.append(got == want)
        P(f"   nb={nb} y={y} r={r}: eta={eta}: min_J delta = {val:.4e} ({got}, want {want}) {v.fmt(z)}")
    return res


def ae1():
    P("AE1: y = 1, eta_D = nb/(nb+1)")
    res = signs([(0.05, 1.0, 0.5), (0.3, 1.0, 0.25), (1.0, 1.0, 1.0)])
    wrong = res.count(False)
    P(f"   AE1 wrong signs: {wrong} -> {'HOLD' if wrong == 0 else 'SNAP' if wrong == 1 else 'KILL'}")


def ae2():
    P("AE2: y < 1, both branches")
    res = signs([(0.3, 0.5, 0.5), (1.0, 0.5, 0.5), (3.0, 0.3, 0.5)], extra_eta=[(3.0, 0.3, 0.5, 0.28, "pos")])
    wrong = res.count(False)
    P(f"   eta_D(3, 0.3) = {E.eta_D(3, 0.3):.6f}; first branch alone would give "
      f"{(lambda K, T: ((T/K-2) - math.sqrt((T/K-2)**2-4))/2)(3*4*0.3, 7*(1+1.8)):.6f}")
    verdict = 'HOLD' if wrong == 0 else ('KILL' if wrong >= 2 or not res[-1] else 'SNAP')
    P(f"   AE2 wrong signs: {wrong} (eta = 0.28 point {'ok' if res[-1] else 'WRONG'}) -> {verdict}")


def ae3():
    P("AE3: nb_0(y = 1, r = 1)")
    n0 = nb0(1.0, 1.0, 0.012, 0.03)
    P(f"   nb_0(r = 1) = {n0:.7f}  eta*_q there = {o.gain('q', 1.0, n0, 1.0)['es']:.9f}, nb/(nb+1) = {n0/(1+n0):.9f}")
    P(f"   AE3 -> {'HOLD' if 0.018 <= n0 <= 0.0215 else 'SNAP' if 0.016 <= n0 <= 0.024 else 'KILL'}")
    for fac in (0.99, 1.01):
        n = n0 * fac; es = o.gain("q", 1.0, n, 1.0)["es"]; val, z = sign_at(es, 1.0, n, 1.0)
        P(f"   confirm at {fac}*nb_0: eta*_q = {es:.9f}, min_J delta = {val:.4e} {v.fmt(z)}")


def ae4():
    P("AE4: nb_0(y = 1, r = 0.25)")
    grid = (0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0)
    prev = None; br = None
    for n in grid:   # run 2: grid extended past 0.2 (run 1 found no sign change on [0.06, 0.2]; criteria unchanged)
        es = o.gain("q", 1.0, n, 0.25)["es"]
        P(f"   scan nb = {n}: eta*_q = {es:.9f}  nb/(nb+1) = {n/(1+n):.9f}")
        if prev is not None and prev[1] > prev[0] / (1 + prev[0]) and es <= n / (1 + n) and br is None: br = (prev[0], n)
        prev = (n, es)
    if br is None:
        P("   no sign change on the grid: no nb_0 up to 10 -> AE4 KILL"); return
    n0 = nb0(1.0, 0.25, br[0], br[1])
    P(f"   nb_0(r = 0.25) = {n0:.7f}")
    P(f"   AE4 -> {'HOLD' if 0.09 <= n0 <= 0.135 else 'SNAP' if 0.08 <= n0 <= 0.15 else 'KILL'}")
    for fac in (0.99, 1.01):
        n = n0 * fac; es = o.gain("q", 1.0, n, 0.25)["es"]; val, z = sign_at(es, 1.0, n, 0.25)
        P(f"   confirm at {fac}*nb_0: eta*_q = {es:.9f}, min_J delta = {val:.4e} {v.fmt(z)}")


def ae5():
    P("AE5: y_D at r = 0.5, nb = 1")
    grid = (0.1, 0.15, 0.2, 0.25, 0.3, 0.5, 1.0)
    f = lambda y: o.gain("q", y, 1.0, 0.5)["es"] - E.eta_D(1.0, y)
    vals = []
    for y in grid:
        es = o.gain("q", y, 1.0, 0.5)["es"]; vals.append(es - E.eta_D(1.0, y))
        P(f"   y = {y}: eta*_q = {es:.9f}  eta_D = {E.eta_D(1.0, y):.9f}  decoupled at threshold: {vals[-1] <= 0}")
    ch = sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    i = next(i for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    lo, hi = grid[i], grid[i + 1]
    while hi - lo > 1e-7:
        m = 0.5 * (lo + hi)
        if (f(m) > 0) == (vals[i] > 0): lo = m
        else: hi = m
    yD = 0.5 * (lo + hi)
    P(f"   changes on grid: {ch};  y_D = {yD:.7f}")
    for fac in (0.98, 1.02):
        y = yD * fac; es = o.gain("q", y, 1.0, 0.5)["es"]; val, z = sign_at(es, y, 1.0, 0.5)
        P(f"   confirm at {fac}*y_D: eta*_q = {es:.9f}, eta_D = {E.eta_D(1.0, y):.9f}, min_J delta = {val:.4e} {v.fmt(z)}")
    P(f"   AE5 -> {'HOLD' if (0.22 <= yD <= 0.25 and ch == 1) else 'SNAP' if (0.20 <= yD <= 0.27 and ch == 1) else 'KILL'}")


if __name__ == "__main__":
    sec = sys.argv[1]
    P(f"aescore.py {sec}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    globals()[sec]()
    P(f"done in {time.time() - T0:.1f} s")
