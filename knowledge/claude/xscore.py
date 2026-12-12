"""Batch X scoring: X0a-X0d checks and X1-X5.
Predictions: claude/predictions_gauss_x.md (sha256 2203329cb3e5b31c..., frozen 2026-12-01 07:57:24 UTC).
usage: python3 xscore.py checks | x12 | x3 | x4 | x5
"""
import sys, time
import mpmath as mp
import xcore as X

P = lambda *a: print(*a, flush=True)
ns = lambda v, d=15: mp.nstr(v, d)


def verdict(dev, hold, snap):
    return "HOLD" if dev < mp.mpf(hold) else ("SNAP" if dev < mp.mpf(snap) else "KILL")


def thr_line(tag, kind, r, eps, model="Q"):
    t0 = time.time()
    mp.mp.dps = 80 if r < 8 else 120
    n = X.threshold(kind, r, eps, model)
    s = X.slope_at(kind, n, r, eps, model)[0]
    c1 = X.c1_of(n, r, eps)
    P(f"  {tag} r={r} eps={eps} {kind}/{model} dps={mp.mp.dps}: N={ns(X.N_of(r), 15)} n={ns(n, 30)}")
    P(f"      c1={ns(c1, 12)}  slope@root={ns(s, 3)}  ({time.time() - t0:.1f}s)")
    return n, c1


def checks():
    import tcore as T
    P("== X0a: slope_het closed form vs tcore.slope('het') (numerical Richardson), eps = 0.05")
    T.set_eps("0.05"); T.set_model("Q")
    for r, nb in [("0.5", "0.02"), ("3", "2"), ("8", None)]:
        mp.mp.dps = 60 if r != "8" else 80
        r = mp.mpf(r)
        nb = X.rho_c("0.05") * X.N_of(r) if nb is None else mp.mpf(nb)
        e = T.eta_empty(nb, r); k = X.k_empty(nb, r, "0.05")
        a = X.slope_het(k, nb, r); b = T.slope("het", nb, r, e0=e)
        P(f"  r={ns(r, 3)} nb={ns(nb, 12)}: closed={ns(a, 25)} numerical={ns(b, 25)} rel={ns(abs((a - b) / b), 3)}"
          f"  |k diff|={ns(abs(k - (1 - e)), 3)}")
    P("== X0b: semi-classical identity slope_het_SC/slope_q_SC = a/(a+1); classical reduction; tcore SC")
    mp.mp.dps = 80
    for r, nb, k in [("0.5", "0.05", "0.9"), ("2", "3", "0.7"), ("6", "1000", "0.98")]:
        r, nb, k = mp.mpf(r), mp.mpf(nb), mp.mpf(k)
        a = 2 * nb + 1
        ratio = X.slope_het_sc(k, nb, r) / X.slope_q_sc(k, nb, r)
        _, f1, f2 = X.sc_form(k, nb, r)
        P(f"  r={ns(r, 3)} nb={ns(nb, 6)} k={ns(k, 3)}: ratio - a/(a+1) = {ns(ratio - a / (a + 1), 3)};"
          f"  normal-mode form - classical reduction = {ns(f1 - f2, 3)} (form {ns(f1, 12)})")
    mp.mp.dps = 60; T.set_model("SC")
    r, nb = mp.mpf(3), mp.mpf(2)
    e = T.eta_empty(nb, r); k = X.k_empty(nb, r, "0.05", "SC")
    for kind, fn in [("q", X.slope_q_sc), ("het", X.slope_het_sc)]:
        a_ = fn(k, nb, r); b_ = T.slope(kind, nb, r, e0=e)
        P(f"  tcore SC {kind} at (3, 2): closed={ns(a_, 25)} numerical={ns(b_, 25)} rel={ns(abs((a_ - b_) / b_), 3)}")
    T.set_model("Q")
    P("== X0c: xcore reproduces T; formulas vs T's measured values (code sign convention)")
    n8, c8 = thr_line("X0c", "q", 8, "0.05")
    ref = mp.mpf("1101139.520800821382453")
    P(f"  n_q0(8) rel diff vs T = {ns(abs(n8 - ref) / ref, 3)};  c1_Q(8) = {ns(c8, 10)} (T: -0.2097899)")
    n6q, _ = thr_line("X0c", "q", 6, "0.05")
    n6h, _ = thr_line("X0c", "het", 6, "0.05")
    N6 = X.N_of(6)
    P(f"  kappa(6) = {ns(N6 ** 2 * (1 - n6h / n6q), 10)} (T: 0.1695927)")
    for eps, tq, tsc, th, tk in [("0.05", "-0.2097899", "-0.126083", "-0.125728", "0.1695927"),
                                 ("1", "-0.24242", "-0.14645", None, "0.24285")]:
        F = X.formulas(eps)
        P(f"  eps={eps}: formula c1_Q={ns(F['c_q'], 10)} (T {tq}), c1_SC={ns(F['c_sc'], 10)} (T {tsc}),"
          f" c1_het={ns(F['c_het'], 10)} (T {th}), kappa={ns(F['kappa'], 10)} = {ns(F['kappa_from_c'], 10)} (T {tk})")
    P("== X0d: r_lo from the n = 0 function f vs M's 0.3558131824; f vs slope_het at nb = 1e-30")
    mp.mp.dps = 60
    rl = X.r_lo("0.05")
    P(f"  r_lo(0.05) = {ns(rl, 15)}  |diff vs M| = {ns(abs(rl - mp.mpf('0.3558131824')), 3)}")
    for r in ["0.3", "0.5", "1"]:
        r = mp.mpf(r); nb = mp.mpf("1e-30")
        s, k = X.slope_at("het", nb, r, "0.05")
        N = X.N_of(r)
        pred = k / (2 * mp.log(2) * 2) * 4 * N * X.f0(r, "0.05")
        P(f"  r={ns(r, 3)}: f0={ns(X.f0(r, '0.05'), 12)} slope_het(1e-30)={ns(s, 12)} predicted from f0={ns(pred, 12)}")


def x12():
    eps = "3"
    F = X.formulas(eps)
    P(f"== X1/X2: eps = 3 bits; formulas c1_Q={ns(F['c_q'], 12)} c1_het={ns(F['c_het'], 12)} c1_SC={ns(F['c_sc'], 12)}")
    out = {}
    for r in [6, 7, 8]:
        for kind in ["q", "het"]:
            out[(kind, r)] = thr_line("X12", kind, r, eps)
    for kind, reg, tag in [("q", "-0.348942", "X1"), ("het", "-0.189424", "X2")]:
        cinf = X.richardson(X.N_of(7), out[(kind, 7)][1], X.N_of(8), out[(kind, 8)][1])
        c678 = X.richardson(X.N_of(6), out[(kind, 6)][1], X.N_of(7), out[(kind, 7)][1])
        dev = abs(cinf - mp.mpf(reg))
        fdev = abs(cinf - (F['c_q'] if kind == "q" else F['c_het']))
        P(f"{tag}: c1(6,7,8) = {[ns(out[(kind, r)][1], 10) for r in (6, 7, 8)]}; c1inf(7,8) = {ns(cinf, 12)}"
          f" (from 6,7: {ns(c678, 12)});  |c1inf - registered {reg}| = {ns(dev, 3)};  |c1inf - exact formula| = {ns(fdev, 3)}")
        P(f"{tag} verdict: {verdict(dev, '2e-5', '1e-2')}")


def x3():
    eps = "2"
    F = X.formulas(eps)
    P(f"== X3: eps = 2 bits; kappa formula = {ns(F['kappa'], 12)}")
    kap = {}
    for r in [6, 7, 8]:
        nq, _ = thr_line("X3", "q", r, eps)
        nh, _ = thr_line("X3", "het", r, eps)
        N = X.N_of(r)
        kap[r] = N ** 2 * (1 - nh / nq)
        P(f"  r={r}: kappa(N) = {ns(kap[r], 12)}")
    kinf = X.richardson(X.N_of(7), kap[7], X.N_of(8), kap[8])
    dev = abs(kinf - mp.mpf("0.375"))
    P(f"X3: kappa_inf(7,8) = {ns(kinf, 12)}; |kappa_inf - 0.375| = {ns(dev, 3)}")
    P(f"X3 verdict: {verdict(dev, '1e-4', '1e-2')}")


def x4():
    mp.mp.dps = 60
    P("== X4: r_lo at eps = 1 bit (n = 0 record function f)")
    for r in ["0.45", "0.5", "0.55", "0.58", "0.6", "0.7"]:
        P(f"  f0({r}) = {ns(X.f0(mp.mpf(r), '1'), 10)}")
    rl = X.r_lo("1", "0.4", "1.0")
    P(f"  r_min(1) = {ns(X.W.r_min('1'), 12)}")
    s, _ = X.slope_at("het", mp.mpf("1e-30"), rl * (1 + mp.mpf("1e-6")), "1")
    s2, _ = X.slope_at("het", mp.mpf("1e-30"), rl * (1 - mp.mpf("1e-6")), "1")
    P(f"  slope_het(nb=1e-30) at r_lo(1 +- 1e-6): {ns(s, 4)}, {ns(s2, 4)}")
    v = "HOLD" if mp.mpf("0.570") <= rl <= mp.mpf("0.584") else ("SNAP" if mp.mpf("0.55") <= rl <= mp.mpf("0.61") else "KILL")
    P(f"X4: r_lo(eps=1) = {ns(rl, 12)} (registered [0.570, 0.584], hand 0.577)")
    P(f"X4 verdict: {v}")


def x5():
    mp.mp.dps = 60
    eps = "0.05"
    rl = X.r_lo(eps)
    P(f"== X5: onset of n_c^het above r_lo = {ns(rl, 15)} (eps = 0.05)")
    r_below = rl * (1 - mp.mpf("1e-4"))
    grid = [mp.mpf(10) ** (-12 + i * mp.mpf(11) / 44) * 1 for i in range(45)]
    grid = [g for g in grid if g <= mp.mpf("0.05")] + [mp.mpf("0.05")]
    neg = []
    smin = None
    for nb in grid:
        s, _ = X.slope_at("het", nb, r_below, eps)
        smin = s if smin is None or s < smin else smin
        if s < 0: neg.append(nb)
    P(f"  r = r_lo(1 - 1e-4): {len(grid)} grid points n in [1e-12, 0.05]; slope_het < 0 at {len(neg)} of them;"
      f" min slope = {ns(smin, 4)}")
    nc = {}
    for d in ["1e-3", "1e-4", "1e-5"]:
        r = rl * (1 + mp.mpf(d))
        s0, _ = X.slope_at("het", mp.mpf("1e-40"), r, eps)
        # bracket: scan upward for the sign change
        lo = mp.mpf("1e-40"); hi = None
        for e_ in range(-30, 0):
            nb = mp.mpf(10) ** e_
            s, _ = X.slope_at("het", nb, r, eps)
            if s > 0: hi = nb; break
            lo = nb
        n = X.het_threshold_small(r, eps, lo, hi)
        nc[d] = n
        P(f"  delta={d}: slope_het(1e-40)={ns(s0, 4)}  n_c^het={ns(n, 15)}  n_c/delta={ns(n / mp.mpf(d), 8)}"
          f"  n_c ln(1/delta)/delta={ns(n * mp.log(1 / mp.mpf(d)) / mp.mpf(d), 8)}"
          f"  slope@root={ns(X.slope_at('het', n, r, eps)[0], 3)}")
    p45 = mp.log(nc["1e-4"] / nc["1e-5"]) / mp.log(10)
    p34 = mp.log(nc["1e-3"] / nc["1e-4"]) / mp.log(10)
    P(f"X5: local exponent p(1e-4, 1e-5) = {ns(p45, 8)} (p(1e-3, 1e-4) = {ns(p34, 8)}); help below r_lo: {len(neg) > 0}")
    if len(neg) > 0 or not (mp.mpf("0.8") <= p45 <= mp.mpf("2.5")): v = "KILL"
    elif mp.mpf("1.0") <= p45 <= mp.mpf("1.2"): v = "HOLD"
    else: v = "SNAP"
    P(f"X5 verdict: {v}")


if __name__ == "__main__":
    sec = sys.argv[1]
    t0 = time.time()
    P(f"# xscore.py {sec}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC  mpmath {mp.__version__}")
    {"checks": checks, "x12": x12, "x3": x3, "x4": x4, "x5": x5}[sec]()
    P(f"# {sec} done in {time.time() - t0:.1f}s")
