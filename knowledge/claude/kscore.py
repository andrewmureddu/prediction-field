"""
Addendum K: checks K0a-K0d and lines K1-K7 of claude/predictions_gauss_k.md
(sha256 536fe7b82a23faad..., frozen 2026-11-21 07:50 UTC).
python3 kscore.py <part>     part in: checks, K1, K3, K4, K5, K6, K7
"""
import sys, time
import numpy as np
import mpmath as mp
import kcore as k
from scipy.optimize import minimize, brentq

PART = sys.argv[1] if len(sys.argv) > 1 else "checks"
T0 = time.time()
EPSf = 0.05


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)


XG = [mp.mpf(v) for v in ("0", "1e-4", "1e-3", "3e-3", "0.01")] + [mp.mpf(i) / 40 for i in range(1, 41)]


def minx(fn, tol):
    vals = [fn(x) for x in XG]
    i = min(range(len(XG)), key=lambda j: vals[j])
    lo, hi = XG[max(i - 1, 0)], XG[min(i + 1, len(XG) - 1)]
    v, xm = k.golden(fn, lo, hi, tol)
    for j in (0, len(XG) - 1):
        if vals[j] <= v: v, xm = vals[j], XG[j]
    return v, xm


def m_het(e, nb, tol): return minx(lambda x: k.H_delta_M(e, x, nb, 1, 1), tol)
def m_q(e, nb, tol): return minx(lambda x: k.H_delta_q(e, x, nb), tol)


def gain(nb, kind, etol, xtol):
    e0 = k.H_eta_empty(nb)
    mf = (lambda e: m_het(e, nb, xtol)[0]) if kind == "het" else (lambda e: m_q(e, nb, xtol)[0])
    es = k.H_eta_star(mf, e0 * (1 - mp.mpf("1e-9")), etol)
    xs = (m_het if kind == "het" else m_q)(es, nb, xtol)[1]
    return es / e0 - 1, xs, e0, es


# ====================================================================== checks
if PART == "checks":
    mp.mp.dps = 30
    import gauss_core as gc
    hr("K0a conditional-covariance code vs gauss_core.condition(..., 'het') (100 random points)")
    rng = np.random.default_rng(21)
    worst = 0.0
    for _ in range(100):
        r = rng.uniform(0.1, 1.5); eta = rng.uniform(0.01, 0.99); x = rng.uniform(0.01, 1); nb = rng.uniform(0, 3)
        V = gc.loss_coll(eta, x * (1 - eta), (1 - x) * (1 - eta), r)
        V[np.ix_(gc.idx([1]), gc.idx([1]))] += 2 * nb * (1 - eta) * np.eye(2)
        Vc = gc.condition(V, [0, 1], [2], "het")
        a = gc.I(Vc, [0], [1])
        b = float(k.H_delta_M(eta, x, nb, 1, 1, mp.mpf(r)))
        worst = max(worst, abs(a - b))
    print(f"  worst |kcore - gauss_core| = {worst:.2e} bits   K0a {'PASS' if worst < 1e-12 else 'FAIL'}")
    # quantum delta also against H's published vacuum gain (bring-up sanity, reported)
    print("  (registered second identity I(Q:S'|rec) = I(Q:S' rec) - I(Q:rec) not run: a continuous classical record has")
    print("   no finite entropy; replaced by the beam-splitter-plus-two-homodynes route in indep_k.py.)")

    hr("K0b nbar = 0: conditional QS' (heterodyne) has one unit symplectic eigenvalue (100 random points)")
    worst = mp.mpf(0); minnon = mp.mpf(10)
    for _ in range(100):
        eta = rng.uniform(0.01, 0.99); x = rng.uniform(0.01, 1); r = rng.uniform(0.1, 1.5)
        sp = k.H_cond_spec(eta, x, 0, 1, 1, mp.mpf(r))
        worst = max(worst, abs(sp[0] - 1)); minnon = min(minnon, sp[1] - 1)
    print(f"  max |lambda_min - 1| = {mp.nstr(worst, 3)};  min (lambda_max - 1) = {mp.nstr(minnon, 4)}   "
          f"K0b {'PASS' if worst < 1e-20 and minnon > 1e-6 else 'FAIL'}")
    for nu in ("1e-10", "1e-20"):
        X, P = k.H_XP(0.03, 0.5, 0, nu=mp.mpf(nu))
        Xc, Pc = k.condition(X, P, [0, 1], [2], 1, 1)
        lam = k.spec(Xc, Pc)[0]
        print(f"  lift at nu = {nu}: alpha_het = (lambda - 1)/(2 nu) = {mp.nstr((lam - 1) / (2 * mp.mpf(nu)), 8)}")

    hr("K0c hand value J_het(eta 0.03, x 0.5, nbar 0) = -0.00171 +- 0.00005")
    Jh = k.H_delta_M(0.03, 0.5, 0) - k.H_I0(0.03, 0)
    Jq = k.H_delta_q(0.03, 0.5, 0) - k.H_I0(0.03, 0)
    print(f"  J_het = {mp.nstr(Jh, 8)};  J_quantum = {mp.nstr(Jq, 6)} (H: -0.0367)   "
          f"K0c {'PASS' if abs(Jh + mp.mpf('0.00171')) <= mp.mpf('0.00005') else 'FAIL'}")

    hr("K0d I model: heterodyne of R (y = 1) leaves E's conditional covariance vacuum")
    ok = True
    for nb in ("0.1", "0.5", "1", "2", "7"):
        a = 2 * mp.mpf(nb) + 1; sa = mp.sqrt(a * a - 1)
        cv = a - sa * sa / (a + 1)
        ok &= abs(cv - 1) < 1e-25
        print(f"  nbar {nb}: conditional var(x_E) = {mp.nstr(cv, 12)}")
    print(f"  K0d {'PASS' if ok else 'FAIL'}")

    hr("bring-up: quantum code reproduces H's G(0) = 0.881414528 (J, 9 dp)")
    G0, x0, e0, es = gain(0, "q", mp.mpf("1e-18"), mp.mpf("1e-12"))
    print(f"  G(0) = {mp.nstr(G0, 10)}  x* = {mp.nstr(x0, 6)}  eta*_empty = {mp.nstr(e0, 8)}  eta*_any = {mp.nstr(es, 8)}")

# ====================================================================== K1 / K2
if PART == "K1":
    mp.mp.dps = 30
    hr("K1 / K2 vacuum: heterodyne-record gain and its best share")
    G0, xq, e0, eq = gain(0, "q", mp.mpf("1e-18"), mp.mpf("1e-12"))
    Gh, xh, _, eh = gain(0, "het", mp.mpf("1e-18"), mp.mpf("1e-12"))
    R = Gh / G0
    print(f"  eta*_empty {mp.nstr(e0, 9)};  quantum eta*_any {mp.nstr(eq, 9)} G(0) {mp.nstr(G0, 8)} x* {mp.nstr(xq, 5)}")
    print(f"  heterodyne eta*_het {mp.nstr(eh, 9)}  G_het(0) {mp.nstr(Gh, 8)}  x*_het {mp.nstr(xh, 6)}")
    print(f"  R_het = G_het(0)/G(0) = {mp.nstr(R, 6)}")
    k1 = "HOLDS" if 0.01 <= R <= 0.06 else ("SNAPS" if 0.003 <= R <= 0.12 else "KILLED")
    k2 = "HOLDS" if xh >= 0.9 else ("SNAPS" if xh >= 0.6 else "KILLED")
    print(f"  K1: {k1}    K2: {k2}")
    # interval check of the heterodyne screened set
    es_ = [mp.mpf(v) for v in np.linspace(0.002, 0.9, 60)]
    okk = [m_het(e, 0, mp.mpf("1e-8"))[0] <= k.EPS for e in es_]
    print(f"  heterodyne screened set is an interval from 0 at nbar 0: {all(not okk[i + 1] or okk[i] for i in range(len(okk) - 1))}")
    print("  delta_het - I0 against x at eta = eta*_empty:")
    for x in ("0.1", "0.25", "0.5", "0.75", "0.9", "1"):
        print(f"    x {x:>4}: {mp.nstr(k.H_delta_M(e0, x, 0) - k.H_I0(e0, 0), 6)}")

# ====================================================================== K3 / K5
if PART in ("K3", "K5"):
    mp.mp.dps = 25
    grid = ["0", "0.01"] if PART == "K3" else ["0.1", "0.3", "1", "3", "10", "30", "100"]
    hr(f"{PART}: quantum and heterodyne gains against nbar")
    out = {}
    for nb in grid:
        Gq, xq, e0, _ = gain(mp.mpf(nb), "q", mp.mpf("1e-14"), mp.mpf("1e-9"))
        Gh, xh, _, _ = gain(mp.mpf(nb), "het", mp.mpf("1e-14"), mp.mpf("1e-9"))
        out[nb] = (Gq, Gh)
        print(f"  nbar {nb:>5}: eta*_empty {mp.nstr(e0, 7)}  G {mp.nstr(Gq, 6)} (x* {mp.nstr(xq, 4)})   "
              f"G_het {mp.nstr(Gh, 6)} (x* {mp.nstr(xh, 4)})   G_het/G {mp.nstr(Gh / Gq, 5)}   [{time.time() - T0:.0f}s]", flush=True)
    if PART == "K3":
        ratio = out["0.01"][1] / out["0"][1]
        print(f"  G_het(0.01)/G_het(0) = {mp.nstr(ratio, 6)}   (quantum {mp.nstr(out['0.01'][0] / out['0'][0], 6)})")
        print(f"  K3: {'HOLDS' if ratio >= 0.75 else ('SNAPS' if ratio >= 0.54 else 'KILLED')}")
    else:
        cross = [nb for nb in grid if out[nb][1] > out[nb][0]]
        print(f"  nbar with G_het > G: {cross}")
        print(f"  K5: {'HOLDS' if cross else 'KILLED'}")

# ====================================================================== K4
if PART == "K4":
    mp.mp.dps = 50
    hr("K4 heterodyne onset: D_het = G_het(0) - G_het(nbar), nbar = 1e-12 .. 1e-8")
    etol, xtol = mp.mpf("1e-40"), mp.mpf("1e-22")
    G0, x0, _, _ = gain(0, "het", etol, xtol)
    print(f"  G_het(0) = {mp.nstr(G0, 25)}  x* {mp.nstr(x0, 8)}", flush=True)
    nbs = [mp.mpf(10) ** (-p) for p in (12, 11, 10, 9, 8)]
    D = []
    for nb in nbs:
        Gv, xv, _, _ = gain(nb, "het", etol, xtol)
        D.append(G0 - Gv)
        print(f"  nbar {mp.nstr(nb, 2)}: G_het {mp.nstr(Gv, 20)}  D {mp.nstr(G0 - Gv, 10)}  D/(nbar ln 1/nbar) "
              f"{mp.nstr((G0 - Gv) / (nb * mp.log(1 / nb)), 8)}  x* {mp.nstr(xv, 8)}   [{time.time() - T0:.0f}s]", flush=True)
    s = mp.log(abs(D[1]) / abs(D[0])) / mp.log(10)
    L = np.array([float(mp.log(1 / n)) for n in nbs]); y = np.array([float(d / n) for d, n in zip(D, nbs)])
    A, B = np.polyfit(L, y, 1)
    rms = np.sqrt(np.mean(((A * L + B) - y) ** 2 / y ** 2))
    rms_c = np.sqrt(np.mean((y.mean() - y) ** 2 / y ** 2))
    print(f"  local slope s (1e-12..1e-11) = {mp.nstr(s, 8)};  fit D/nbar = A ln(1/nbar) + B: A = {A:.5f}, B = {B:.4f}, "
          f"rel RMS {rms:.2e} (constant fit {rms_c:.2e})")
    print(f"  K4: {'HOLDS' if 0.90 <= s <= 0.99 else ('KILLED' if 0.995 <= s <= 1.005 else 'SNAPS')}")

# ====================================================================== K6
if PART == "K6":
    mp.mp.dps = 25
    hr("K6 heterodyne key: m_het(y) = min_x I(Q:S'|het(F R_F^y)) at eta*_empty, nbar 0.5, 1, 2")
    YS = [mp.mpf(i) / 20 for i in range(21)]
    verdicts = []
    for nb in ("0.5", "1", "2"):
        nbm = mp.mpf(nb)
        e0 = k.root_bisect(lambda e: k.I_I0(e, nbm) - k.EPS, mp.mpf("1e-4"), mp.mpf("0.99"), mp.mpf("1e-20"))
        prof, xs = [], []
        for y in YS:
            v, xm = minx(lambda x: k.I_delta_het(e0, x, y, nbm), mp.mpf("1e-9"))
            prof.append(v); xs.append(xm)
        span = prof[-1] - prof[0]
        incs = [prof[i + 1] - prof[i] for i in range(20)]
        dec = [-d for d in incs if d < -mp.mpf("1e-15")]
        below = min(prof[1:]) < prof[0] - mp.mpf("1e-9")
        print(f"  nbar {nb}: eta*_empty {mp.nstr(e0, 8)}  I0 {mp.nstr(k.I_I0(e0, nbm), 8)}")
        print("    m_het - eps at y = 0, 0.1, ..., 1: " + " ".join(mp.nstr(prof[i] - k.EPS, 4) for i in range(0, 21, 2)))
        print("    best x at y = 0, 0.1, ..., 1:      " + " ".join(mp.nstr(xs[i], 3) for i in range(0, 21, 2)))
        print(f"    m_het(1) - m_het(0) = {mp.nstr(span, 6)};  decreases > 1e-15: {len(dec)}"
              + (f", largest {mp.nstr(max(dec), 4)} ({mp.nstr(max(dec) / abs(span), 3)} of span)" if dec else "")
              + f";  some y with m_het(y) < m_het(0) - 1e-9: {below}   [{time.time() - T0:.0f}s]", flush=True)
        if below: verdicts.append("KILLED")
        elif not dec and span > 0: verdicts.append("HOLDS")
        elif span > 0 and all(d < 0.1 * abs(span) for d in dec): verdicts.append("SNAPS")
        else: verdicts.append("KILLED")
    v = "KILLED" if "KILLED" in verdicts else ("SNAPS" if "SNAPS" in verdicts else "HOLDS")
    print(f"  per nbar {verdicts}   K6: {v}")

# ====================================================================== K7
if PART == "K7":
    hr("K7 best general-dyne record of F at nbar = 0 (double precision; theta irrelevant, checked below)")
    import gauss_core as gc
    r = 0.5; c = np.cosh(2 * r); s = np.sqrt(c * c - 1)

    def gq(nu):
        t = max((nu - 1) / 2, 0.0)
        return (1 + t) * np.log2(1 + t) - (t * np.log2(t) if t > 0 else 0.0)

    def mi2(X, P):
        e1 = gq(np.sqrt(X[0, 0] * P[0, 0])) + gq(np.sqrt(X[1, 1] * P[1, 1]))
        L = np.linalg.cholesky(X); ev = np.linalg.eigvalsh(L.T @ P @ L)
        return e1 - sum(gq(np.sqrt(max(v, 0))) for v in ev)

    def d_gd(eta, x, u, nb=0.0):
        w = x * (1 - eta); nu = 2 * nb * (1 - eta)
        sf = np.sqrt(eta * w) * (c - 1)
        X = np.array([[c, np.sqrt(eta) * s, np.sqrt(w) * s], [np.sqrt(eta) * s, 1 + eta * (c - 1) + nu, sf],
                      [np.sqrt(w) * s, sf, 1 + w * (c - 1)]])
        D = np.diag([-1.0, 1, 1]); P = D @ X @ D
        z = np.exp(u)
        Xc = X[:2, :2] - np.outer(X[:2, 2], X[:2, 2]) / (X[2, 2] + z)
        Pc = P[:2, :2] - np.outer(P[:2, 2], P[:2, 2]) / (P[2, 2] + 1 / z)
        return mi2(Xc, Pc)

    # agreement with kcore (mpmath) at random points
    mp.mp.dps = 30
    rng = np.random.default_rng(5); wa = 0.0
    for _ in range(30):
        eta, x, u = rng.uniform(0.01, 0.9), rng.uniform(0.01, 1), rng.uniform(-6.9, 6.9)
        wa = max(wa, abs(d_gd(eta, x, u) - float(k.H_delta_M(eta, x, 0, mp.exp(u), mp.exp(-u)))))
    print(f"  numpy general-dyne vs kcore: worst {wa:.1e}")
    # theta: full covariance with rotated measurement seed
    wt = 0.0
    for _ in range(10):
        eta, x, u = rng.uniform(0.01, 0.9), rng.uniform(0.05, 1), rng.uniform(-4, 4)
        V = gc.loss_coll(eta, x * (1 - eta), (1 - x) * (1 - eta), r)
        vals = []
        for th in (0.0, 0.4, 1.1, np.pi / 2, 2.5):
            Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            sig = Rm @ np.diag([np.exp(u), np.exp(-u)]) @ Rm.T
            ia, im = gc.idx([0, 1]), gc.idx([2])
            Vc = V[np.ix_(ia, ia)] - V[np.ix_(ia, im)] @ np.linalg.solve(V[np.ix_(im, im)] + sig, V[np.ix_(im, ia)])
            vals.append(gc.I(Vc, [0], [1]))
        wt = max(wt, max(vals) - min(vals))
    print(f"  spread over theta in {{0, 0.4, 1.1, pi/2, 2.5}} at 10 random points: {wt:.1e}")

    U = np.linspace(-6.9, 6.9, 29); XX = np.linspace(0.0, 1.0, 21)

    def m_gd(eta):
        best = []
        for x in XX:
            for u in U:
                best.append((d_gd(eta, x, u), x, u))
        best.sort()
        out = best[0]
        for v0, x0, u0 in best[:4]:
            res = minimize(lambda p: d_gd(eta, p[0], p[1]), [x0, u0], method="L-BFGS-B",
                           bounds=[(0, 1), (-6.9078, 6.9078)], options={"ftol": 1e-15, "gtol": 1e-12})
            if res.fun < out[0]: out = (res.fun, res.x[0], res.x[1])
        return out

    i0 = lambda e: d_gd(e, 0.0, 0.0)
    e0 = brentq(lambda e: i0(e) - EPSf, 1e-5, 0.5, xtol=1e-15)
    a = e0
    b = e0 * 1.5
    while m_gd(b)[0] <= EPSf: a, b = b, b * 1.3
    es = brentq(lambda e: m_gd(e)[0] - EPSf, a, b, xtol=1e-13)
    v, xg, ug = m_gd(es)
    Ggd = es / e0 - 1
    G0 = 0.881414528
    Rgd = Ggd / G0
    print(f"  eta*_empty {e0:.8f}  eta*_gd {es:.8f}  G_gd(0) {Ggd:.6f}  best x {xg:.4f}  best z {np.exp(ug):.4g}")
    print(f"  at the gd threshold: heterodyne (z = 1) at its best x gives {min(d_gd(es, x, 0.0) for x in np.linspace(0, 1, 401)):.6f};"
          f" x-homodyne-like (z = 1e-3) {min(d_gd(es, x, -6.9078) for x in np.linspace(0, 1, 401)):.6f};"
          f" p-homodyne-like (z = 1e3) {min(d_gd(es, x, 6.9078) for x in np.linspace(0, 1, 401)):.6f}")
    print(f"  R_gd = G_gd(0)/G(0) = {Rgd:.5f}")
    print(f"  K7: {'HOLDS' if Rgd <= 0.15 else ('SNAPS' if Rgd <= 0.40 else 'KILLED')}")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
