"""Batch T scoring: T0a-T0d checks and T1-T5.
Predictions: claude/predictions_gauss_t.md (sha256 76f710d25982e42c..., frozen 2026-11-29 03:50:13 UTC).
usage: python3 tscore.py checks | t12 | t3 | t45
"""
import sys, time
import mpmath as mp
import tcore as T

P = lambda *a: print(*a, flush=True)
ns = lambda v, d=15: mp.nstr(v, d)


def thr(kind, r, model="Q", eps="0.05", width="1e-3", dps=None):
    T.set_model(model); T.set_eps(eps)
    if dps is None: dps = 60 if r < 7 else 80
    mp.mp.dps = dps
    g = T.wigner_guess(r)
    w = mp.mpf(width)
    n = T.threshold(kind, r, g * (1 - w), g * (1 + w))
    s1 = T.slope(kind, n, r)
    s2 = T.slope(kind, n, r, hstep=T.hdefault() * 1000)
    return n, s1, s2


def gapline(tag, kind, r, model="Q", eps="0.05"):
    t0 = time.time()
    n, s1, s2 = thr(kind, r, model, eps)
    N = T.N_of(r)
    gap = T.rho_c() - n / N
    Ng = N * gap
    R = Ng - T.offset()
    P(f"{tag} r={r} model={model} kind={kind} eps={eps} dps={mp.mp.dps}: N={ns(N, 12)} n={ns(n, 25)}")
    P(f"    ratio={ns(n / N, 15)} rho_c={ns(T.rho_c(), 15)} N*gap={ns(Ng, 15)} offset={ns(T.offset(), 15)}")
    P(f"    R=N*gap-offset={ns(R, 10)}  c1=N*R={ns(N * R, 10)}  slope@root h={ns(s1, 3)} h*1000={ns(s2, 3)}  ({time.time() - t0:.1f}s)")
    return n, N, Ng, R, N * R


def checks():
    import score as S
    P("== T0a: tcore reproduces score.py (eps = 0.05, model Q)")
    T.set_model("Q"); T.set_eps("0.05")
    mp.mp.dps = 60; S.mp.mp.dps = 60
    for r, sval in [(5, "2728.953267"), (8, "1101139.521")]:
        mp.mp.dps = 60 if r < 7 else 80
        nS = S.threshold("q", r, mp.mpf(sval) * (1 - mp.mpf("1e-4")), mp.mpf(sval) * (1 + mp.mpf("1e-4")))
        n, _, _ = thr("q", r)
        P(f"  r={r}: tcore n={ns(n, 20)}  score.threshold(rel 1e-12) n={ns(nS, 20)}  rel diff={ns((n - nS) / nS, 3)}"
          f"  vs S printed {sval}: rel diff={ns((n - mp.mpf(sval)) / n, 3)}")
    mp.mp.dps = 60
    nb, r = mp.mpf(25), 3
    a = T.slope("q", nb, r); b = S.slope("q", nb, r, hstep=T.hdefault())
    P(f"  slope at (r=3, nb=25): tcore {ns(a, 30)}  score {ns(b, 30)}  diff {ns(a - b, 3)}")
    P("== T0b: g(nu) - log2(e nu/2) + 1/(6 nu^2 ln2) is O(nu^-4)")
    for nu in [10, 100, 1000]:
        nu = mp.mpf(nu)
        d = T.g_q(nu) - T.g_sc(nu) + 1 / (6 * nu ** 2 * mp.log(2))
        P(f"  nu={ns(nu, 5)}: remainder={ns(d, 6)}  nu^4*remainder={ns(nu ** 4 * d, 6)}")
    P("== T0c: SC vs Q delta_q at r = 8, nb = rho_c N, eta = eta*_empty, x = 1e-3")
    mp.mp.dps = 80; T.set_eps("0.05")
    r = 8; N = T.N_of(r); nb = T.rho_c() * N
    T.set_model("Q"); e = T.eta_empty(nb, r); dq = T.d_q(e, mp.mpf("1e-3"), nb, r)
    T.set_model("SC"); dsc = T.d_q(e, mp.mpf("1e-3"), nb, r)
    P(f"  Q={ns(dq, 25)} SC={ns(dsc, 25)} diff={ns(dq - dsc, 4)} bits  (1/N^2 = {ns(1 / N ** 2, 3)})")
    P("== T0d: smallest symplectic eigenvalue, r = 8, on the threshold (Wigner guess), x = 1e-3 and x = 0")
    T.set_model("Q")
    nb = T.wigner_guess(r); e = T.eta_empty(nb, r)
    for x in ["0", "1e-3"]:
        X, Pm = T.XP(e, mp.mpf(x), nb, r)
        for idx in ([0, 2], [1, 2], [2], [0, 1, 2], [0, 1], [0], [1]):
            nu = T.sympl(X, Pm, idx)
            P(f"  x={x} block {idx}: min nu = {ns(min(nu), 8)}")
    T.set_model("Q")


def t12():
    P("== T1 / T2: quantum model, eps = 0.05, r = 5 (reference), 6, 7, 8")
    out = {}
    for r in [5, 6, 7, 8]:
        out[r] = gapline("T12", "q", r)
    r8 = out[8]
    dev = abs(r8[2] - mp.mpf("0.2521660615"))
    P(f"T1: |N*gap(8) - 0.2521660615| = {ns(dev, 4)}  (offset exact {ns(T.offset(), 15)}; |N*gap-offset| = {ns(abs(r8[3]), 4)})")
    v = HOLD = "HOLD" if dev < mp.mpf("1e-6") else ("SNAP" if dev < mp.mpf("1e-4") else "KILL")
    P(f"T1 verdict: {v}")
    cs = [out[r][4] for r in (6, 7, 8)]
    mean = mp.fsum(cs) / 3; spread = (max(cs) - min(cs)) / abs(mean)
    P(f"T2: c1(6,7,8) = {[ns(c, 8) for c in cs]}  mean={ns(mean, 8)}  spread={ns(spread, 4)}  (c1(5) = {ns(out[5][4], 8)})")
    if spread >= mp.mpf("0.1"): v = "KILL"
    elif -1 <= mean < 0: v = "HOLD"
    else: v = "SNAP"
    P(f"T2 verdict: {v}")


def t3():
    P("== T3: eps = 0.2, r = 7, quantum model")
    n, N, Ng, R, c1 = gapline("T3", "q", 7, eps="0.2")
    d1 = abs(n / N - T.rho_c()); d2 = abs(Ng - T.offset())
    P(f"T3: rho_c(0.2)={ns(T.rho_c(), 10)} offset(0.2)={ns(T.offset(), 10)}  |ratio-rho_c|={ns(d1, 4)}  |N*gap-offset|={ns(d2, 4)}")
    if d1 < mp.mpf("1e-5") and d2 < mp.mpf("1e-4"): v = "HOLD"
    elif d1 < mp.mpf("1e-5") and d2 < mp.mpf("1e-2"): v = "SNAP"
    else: v = "KILL"
    P(f"T3 verdict: {v}")
    T.set_eps("0.05")


def t45():
    P("== T4: heterodyne shortfall kappa = N^2 (1 - n_het/n_q0), Q and SC, r = 5, 6")
    k = {}
    for model in ["Q", "SC"]:
        for r in [5, 6]:
            nq, _, _ = thr("q", r, model)
            nh, _, _ = thr("het", r, model)
            N = T.N_of(r)
            k[(model, r)] = N ** 2 * (1 - nh / nq)
            P(f"  {model} r={r}: n_q0={ns(nq, 22)} n_het={ns(nh, 22)} kappa={ns(k[(model, r)], 10)}"
              f"  (n_q0 - n_het = {ns(nq - nh, 8)})")
    kq, ksc = k[("Q", 6)], k[("SC", 6)]
    rel = abs(ksc - kq) / abs(kq)
    # patched after run 1 crashed here (kappa_SC = 0 exactly): guard the division; criteria unchanged.
    stab = abs(k[("SC", 6)] - k[("SC", 5)]) / abs(k[("SC", 6)]) if k[("SC", 6)] != 0 else mp.mpf(0)
    P(f"T4: kappa_Q(6)={ns(kq, 8)} kappa_SC(6)={ns(ksc, 8)} rel diff={ns(rel, 4)}; SC change r=5->6 {ns(stab, 4)}")
    if ksc == 0:
        P("T4 note: SC shortfall is exactly zero at r = 5 and 6, i.e. not a 1/N^2 shortfall (registered KILL clause)")
        v = "KILL"
    elif ksc < 0 or stab > mp.mpf("0.1"): v = "KILL"
    elif rel <= mp.mpf("0.05"): v = "HOLD"
    elif 0 < ksc < 10: v = "SNAP"
    else: v = "KILL"
    P(f"T4 verdict: {v}")
    P("== T5: c1 at r = 7, SC vs Q")
    _, _, _, _, cq = gapline("T5", "q", 7, "Q")
    _, _, _, _, csc = gapline("T5", "q", 7, "SC")
    rel = abs(csc - cq) / abs(cq)
    P(f"T5: c1_Q(7)={ns(cq, 10)} c1_SC(7)={ns(csc, 10)} |diff|/|c1_Q| = {ns(rel, 4)}")
    v = "HOLD" if rel > mp.mpf("0.05") else ("SNAP" if rel >= mp.mpf("0.01") else "KILL")
    P(f"T5 verdict: {v}")


if __name__ == "__main__":
    sec = sys.argv[1]
    t0 = time.time()
    P(f"# tscore.py {sec}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC  mpmath {mp.__version__}")
    {"checks": checks, "t12": t12, "t3": t3, "t45": t45}[sec]()
    P(f"# {sec} done in {time.time() - t0:.1f}s")
