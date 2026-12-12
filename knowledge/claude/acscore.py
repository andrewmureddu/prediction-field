"""Batch AC scoring: checks AC0a-AC0d and forecasts AC1-AC5.
Predictions: claude/predictions_gauss_ac.md (sha256 13f7d74865051308..., frozen 2026-12-04 03:50:11 UTC).
Usage: python3 acscore.py [checks|ac1|ac2|ac3|ac4|ac5|all]
"""
import sys, time
import mpmath as mp
import wcore as W
import xcore as X
import accore as A

mp.mp.dps = 80
RS = (6, 7, 8)


def c2_table(model, eps, label):
    rows = {}
    for r in RS:
        c2, c1, n = A.c2_N(model, r, eps)
        rows[r] = (X.N_of(r), c2, c1, n)
        print(f"  {label} eps={eps} r={r}: n = {mp.nstr(n, 30)}  c1(N) = {mp.nstr(c1, 15)}  c2(N) = {mp.nstr(c2, 12)}")
    (Na, ca), (Nb, cb) = (rows[7][0], rows[7][1]), (rows[8][0], rows[8][1])
    c2x = X.richardson(Na, ca, Nb, cb)
    c3p = (ca - c2x) * Na
    print(f"  {label} eps={eps}: Richardson(7, 8) c2 = {mp.nstr(c2x, 15)}   implied c3'/N slope = {mp.nstr(c3p, 8)}")
    return c2x, rows


def verdict(dev, hold, snap):
    return "HOLD" if dev <= hold else ("SNAP" if dev <= snap else "KILL")


def checks():
    print("== AC0a: reproduce X D4, c2 = -c1,Q/2 at eps = 0.05, 1, 3")
    for eps in ("0.05", "1", "3"):
        c2x, rows = c2_table("Q", eps, "Q")
        f = A.c2_formula(eps, "Q")
        print(f"  eps={eps}: formula -c1/2 = {mp.nstr(f, 15)}  |c2 - formula| = {mp.nstr(abs(c2x - f), 3)}  "
              f"pass(<=1e-6): {abs(c2x - f) <= mp.mpf('1e-6')}")
    print("== AC0b: R^2 closed form vs wcore.parts R")
    for (k, rho, Np) in (("0.3", "0.4", "1000.5"), ("0.6", "0.2", "50000.5"), ("0.177", "0.15", "2.5e6")):
        k, rho, Np = mp.mpf(k), mp.mpf(rho), mp.mpf(Np)
        N = Np - mp.mpf(1) / 2; nb = rho * Np - mp.mpf(1) / 2
        p = W.parts(k, nb, mp.asinh(mp.sqrt(N)))
        rel = abs(p["R"] ** 2 - A.R2_closed(k, rho, Np)) / p["R"] ** 2
        print(f"  k={k} rho={rho} N'={mp.nstr(Np, 8)}: rel diff = {mp.nstr(rel, 3)}  pass(<=1e-60): {rel <= mp.mpf('1e-60')}")
    print("== AC0c: g(nu) - [log2(e nu/2) - (1/(6nu^2) + 1/(20nu^4))/ln2] ~ nu^-6")
    prev = None
    for nu in (mp.mpf(100), mp.mpf(1000)):
        d = W.g(nu) - (mp.log(mp.e * nu / 2) - (1 / (6 * nu ** 2) + 1 / (20 * nu ** 4))) / mp.log(2)
        print(f"  nu={nu}: residual = {mp.nstr(d, 6)}  residual*nu^6 = {mp.nstr(d * nu ** 6, 8)}")
        prev = d
    print("== AC0d: parity at fixed (rho, k) = (0.4, 0.6): odd lambda coefficients")
    mp.mp.dps = 140
    rho, k = mp.mpf("0.4"), mp.mpf("0.6")
    h = mp.mpf("5e-4"); m = 14
    lams = [h * (j + 1) for j in range(m)]
    vals = {key: [] for key in ("I0", "slope_q", "het_br", "sc_f1", "slope_q_sc")}
    for l in lams:
        fv = A.fixed_rho_funcs(1 / (2 * l), rho, k)
        for key in vals: vals[key].append(fv[key])
    ok_all = True
    for key in vals:
        c = A.poly_coeffs(vals[key], lams)
        scale = max(abs(c[0]), abs(c[2]))
        r1, r3 = abs(c[1]) / scale, abs(c[3]) / scale
        ok = r1 <= mp.mpf("1e-20") and r3 <= mp.mpf("1e-20")
        ok_all = ok_all and ok
        print(f"  {key:10s}: c0 = {mp.nstr(c[0], 12)}  c2 = {mp.nstr(c[2], 12)}  |c1|/s = {mp.nstr(r1, 3)}  "
              f"|c3|/s = {mp.nstr(r3, 3)}  c4 = {mp.nstr(c[4], 8)}  pass: {ok}")
    print(f"  AC0d overall pass: {ok_all}")
    mp.mp.dps = 80


def ac_c2(model, eps, reg_value, label):
    c2x, rows = c2_table(model, eps, model)
    f = A.c2_formula(eps, model)
    dev = abs(c2x - f)
    print(f"  {label}: formula -c1_inf/2 = {mp.nstr(f, 15)}  (registered hand value {reg_value})")
    print(f"  {label}: |c2 - formula| = {mp.nstr(dev, 3)}  |c2 - hand| = {mp.nstr(abs(c2x - mp.mpf(reg_value)), 3)}")
    print(f"  {label} verdict: {verdict(dev, mp.mpf('1e-6'), mp.mpf('1e-3'))}")


def ac4():
    print("== AC4: e(N') = N'^2 [n + 1/2 - rho_c N' + c1_inf/N'] (Q, eps = 1)")
    es = {}
    for r in RS:
        n = A.thr("Q", r, 1)
        e, Np = A.e_resid(n, r, 1, "Q")
        es[r] = (e, Np)
        print(f"  r={r}: N' = {mp.nstr(Np, 15)}  e = {mp.nstr(e, 12)}  N'*e = {mp.nstr(Np * e, 12)}")
    e7, N7 = es[7]; e8, N8 = es[8]
    rel = abs(N8 * e8 - N7 * e7) / abs(N8 * e8)
    print(f"  |e(8)| = {mp.nstr(abs(e8), 4)} (<= 1e-5: {abs(e8) <= mp.mpf('1e-5')});  |e(8)|/|e(7)| = {mp.nstr(abs(e8 / e7), 6)}")
    print(f"  N'e relative change 7 -> 8 = {mp.nstr(rel, 4)} (<= 5%: {rel <= mp.mpf('0.05')})")
    if abs(e8) <= mp.mpf("1e-5") and rel <= mp.mpf("0.05"):
        v = "HOLD"
    elif abs(e8) > abs(e7) / 2:
        v = "KILL"
    else:
        v = "SNAP"
    print(f"  AC4 verdict: {v}")


def ac5():
    eps = 5
    print("== AC5: kappa_1 at eps = 5")
    kinf = X.formulas(eps)["kappa"]
    rows = {}
    for r in RS:
        kap, nq, nh = A.kappa_N(r, eps)
        N = X.N_of(r)
        k1 = N * (kap - kinf)
        rows[r] = (N, k1)
        print(f"  r={r}: n_q0 = {mp.nstr(nq, 28)}  n_het = {mp.nstr(nh, 28)}  kappa(N) = {mp.nstr(kap, 15)}  N(kappa - kinf) = {mp.nstr(k1, 12)}")
    k1x = X.richardson(rows[7][0], rows[7][1], rows[8][0], rows[8][1])
    f = A.kappa1_formula(eps)
    print(f"  kappa_inf = {mp.nstr(kinf, 15)}; Richardson(7, 8) kappa_1 = {mp.nstr(k1x, 15)}; formula = {mp.nstr(f, 15)}")
    d_reg = abs(k1x - mp.mpf("4.29921")); d_f = abs(k1x - f)
    print(f"  |k1 - 4.29921| = {mp.nstr(d_reg, 3)}  |k1 - formula| = {mp.nstr(d_f, 3)}  rel dev = {mp.nstr(d_reg / f, 3)}")
    v = "HOLD" if (d_reg <= mp.mpf("1e-3") and d_f <= mp.mpf("1e-6")) else ("SNAP" if d_reg / f <= mp.mpf("0.05") else "KILL")
    print(f"  AC5 verdict: {v}")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    if which in ("checks", "all"): checks()
    if which in ("ac1", "all"):
        print("== AC1: c2,Q at eps = 5"); ac_c2("Q", 5, "0.2702665", "AC1")
    if which in ("ac2", "all"):
        print("== AC2: c2,het at eps = 5"); ac_c2("het", 5, "0.131582", "AC2")
    if which in ("ac3", "all"):
        print("== AC3: c2,SC at eps = 1"); ac_c2("SC", 1, "0.0732233", "AC3")
    if which in ("ac4", "all"): ac4()
    if which in ("ac5", "all"): ac5()
    print(f"[{which}] time {time.time() - t0:.1f} s")
