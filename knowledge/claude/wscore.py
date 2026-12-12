"""Batch W scoring. Usage: python3 wscore.py [checks|w1|w23|w45]
Predictions: claude/predictions_gauss_w.md (sha256 296c0fbb1762abd6..., frozen 2026-12-01 03:54:20 UTC).
"""
import sys, time
import mpmath as mp
import wcore as W

sec = sys.argv[1]
T0 = time.time()
nstr = mp.nstr


def checks():
    import score as S
    mp.mp.dps = 60
    print("== W0a: closed-form slope vs score.slope (Richardson), eps = 0.05 ==")
    worst = 0
    for r, nb in [("0.5", "0.1"), ("0.06", "1e-4"), ("3", "40")]:
        r, nb = mp.mpf(r), mp.mpf(nb)
        k = W.k_empty(nb, r, "0.05")
        e0 = S.eta_empty(nb, r)
        a = W.slope_cf(k, nb, r); b = S.slope("q", nb, r, e0=e0)
        rel = abs(a / b - 1); worst = max(worst, rel)
        print(f" r={nstr(r,4)} nb={nstr(nb,4)}: 1-eta*: W {nstr(k,18)} S {nstr(1-e0,18)}; slope W {nstr(a,22)} S {nstr(b,22)} rel {nstr(rel,3)}")
    print(" W0a:", "PASS" if worst < mp.mpf("1e-15") else "FAIL", "worst rel", nstr(worst, 3))

    print("== W0b: reproduce S ==")
    mp.mp.dps = 60
    nb, k = W.nq0(mp.mpf("0.5"), "0.05")
    e1 = abs(nb / mp.mpf("0.08644393") - 1)
    print(f" n_q0(0.5) = {nstr(nb, 14)} (S 0.08644393) rel {nstr(e1,3)}")
    mp.mp.dps = 80
    r = mp.mpf(8); N = mp.sinh(r) ** 2
    nb, k = W.nq0(r, "0.05", lo=N * mp.mpf("0.49"), hi=N * mp.mpf("0.50"))
    e2 = abs(nb / N - mp.mpf("0.4956678250"))
    print(f" ratio(8) = {nstr(nb/N, 14)} (S 0.4956678250) abs {nstr(e2,3)}")
    p = W.law_point("0.05", "1e-5")
    e3 = abs(p["C"] - mp.mpf("0.999763"))
    print(f" C(delta=1e-5) = {nstr(p['C'], 12)} (S 0.999763) abs {nstr(e3,3)}; k = {nstr(p['k'],8)}")
    ok = e1 < 1e-7 and e2 < 1e-9 and e3 < 1e-6
    print(" W0b:", "PASS" if ok else "FAIL")

    print("== W0c: r = 8, rho = 0.3: closed form vs slope_cl ==")
    mp.mp.dps = 60
    r = mp.mpf(8); N = mp.sinh(r) ** 2; nb = mp.mpf("0.3") * N
    k = W.k_empty(nb, r, "0.05")
    a = W.slope_cf(k, nb, r); b = S.slope_cl(1 - k, mp.mpf("0.3"))
    rel = abs(a / b - 1)
    print(f" slope_cf {nstr(a,15)} slope_cl {nstr(b,15)} rel {nstr(rel,3)}  W0c:", "PASS" if rel < 1e-5 else "FAIL")

    print("== W0d: leading-order identity at eps = 0.05, delta = 1e-7 ==")
    mp.mp.dps = 80
    rm = W.r_min("0.05"); r = rm * (1 + mp.mpf("1e-7")); N = mp.sinh(r) ** 2
    nb0, k0 = W.nq0(r, "0.05")
    ok = True
    for fac in ["0.9", "1.1"]:
        nb = mp.mpf(fac) * k0 * N
        k = W.k_empty(nb, r, "0.05")
        p = W.parts(k, nb, r)
        lhs = 2 * mp.log(2) * W.slope_cf(k, nb, r) / (2 * N * k)
        d1 = W.G(p["nu1"]) - W.G(p["a"])
        diff = lhs - d1; bound = 100 * k * mp.log(1 / k)
        ok = ok and abs(diff) < bound
        print(f" nb = {fac} kN: lhs {nstr(lhs,12)} Delta1 {nstr(d1,12)} diff {nstr(diff,4)} bound {nstr(bound,4)}")
    print(" W0d:", "PASS" if ok else "FAIL")


def verdict2(Rs, ys, Ls, al):
    if all(abs(R) < mp.mpf("1e-3") for R in Rs): return "HOLD"
    rise = (ys[1] - ys[0]) / (Ls[1] - Ls[0])
    print(f"   rise per ln(1/k) = {nstr(rise,8)} vs alpha {nstr(al,8)} rel {nstr(abs(rise/al-1),3)}")
    if abs(rise / al - 1) < mp.mpf("0.02"): return "SNAP"
    return "KILL"


def show(p, eps, d):
    print(f" eps={eps} delta={d}: r={nstr(p['r'],14)} N={nstr(p['N'],12)} k={nstr(p['k'],12)} nb_q0={nstr(p['nb'],14)}")
    print(f"   C={nstr(p['C'],20)} (1-C)/k={nstr(p['y'],14)} alpha={nstr(p['alpha'],10)} beta={nstr(p['beta'],10)} "
          f"law={nstr(p['alpha']*mp.log(1/p['k'])+p['beta'],14)} R={nstr(p['R'],6)} slope@root={nstr(p['slope_root'],3)}")


def w1():
    mp.mp.dps = 150
    print("== W1: eps = 0.05, delta = 1e-9, 1e-11 ==")
    Rs = []
    for d in ["1e-7", "1e-9", "1e-11"]:
        p = W.law_point("0.05", d); show(p, "0.05", d)
        if d != "1e-7": Rs.append(p["R"])
    v = "HOLD" if all(abs(R) < 1e-3 for R in Rs) else ("SNAP" if all(abs(R) < 0.05 for R in Rs) else "KILL")
    print(" W1:", v, "R =", [nstr(R, 4) for R in Rs])


def w23():
    mp.mp.dps = 150
    for eps, name in [("1", "W2"), ("3", "W3")]:
        print(f"== {name}: eps = {eps} bits ==")
        rm = W.r_min(eps); print(f" r_min = {nstr(rm,16)}, N_min = {nstr(mp.sinh(rm)**2,12)}, alpha(N_min) = {nstr(W.alpha(mp.sinh(rm)**2),8)}, beta(N_min) = {nstr(W.beta(mp.sinh(rm)**2),8)}")
        Rs, ys, Ls = [], [], []
        for d in ["1e-8", "1e-10"]:
            p = W.law_point(eps, d); show(p, eps, d)
            Rs.append(p["R"]); ys.append(p["y"]); Ls.append(mp.log(1 / p["k"])); al = p["alpha"]
        print(f" {name}:", verdict2(Rs, ys, Ls, al), "R =", [nstr(R, 4) for R in Rs])


def golden_min(f, a, b, tol):
    gr = (mp.sqrt(5) - 1) / 2
    c = b - gr * (b - a); d = a + gr * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = f(d)
    x = (a + b) / 2
    return x, f(x)


def w45():
    mp.mp.dps = 40
    for eps, name, span in [("0.05", "W4", None), ("1", "W5", 2)]:
        rm = W.r_min(eps)
        top = mp.mpf(1) if span is None else rm + span
        print(f"== {name}: dip at eps = {eps}, r in (r_min, {nstr(top,6)}], r_min = {nstr(rm,10)} ==")
        grid = [rm * (1 + mp.mpf(10) ** e) for e in [-3, -2]] + [rm + (top - rm) * mp.mpf(i) / 40 for i in range(1, 41)]
        vals = []
        for r in grid:
            D, nb, k = W.dip(r, eps); vals.append((D, r))
            print(f"  r={nstr(r,8)} D={nstr(D,8)} nb_q0={nstr(nb,8)} k={nstr(k,8)}")
        Dm, rm0 = min(vals)
        i = [v[1] for v in vals].index(rm0)
        lo = grid[max(i - 1, 0)]; hi = grid[min(i + 1, len(grid) - 1)]
        rstar, Dstar = golden_min(lambda r: W.dip(r, eps)[0], lo, hi, mp.mpf("1e-6"))
        print(f"  min: r* = {nstr(rstar,8)}, D* = {nstr(Dstar,10)}")
        if name == "W4":
            a = mp.mpf("0.615") <= Dstar <= mp.mpf("0.622"); b = mp.mpf("0.07") <= rstar <= mp.mpf("0.10")
            v = "HOLD" if a and b else ("SNAP" if a or b else "KILL")
        else:
            if mp.mpf("0.55") <= Dstar <= mp.mpf("0.80"): v = "HOLD"
            elif mp.mpf("0.50") <= Dstar <= mp.mpf("0.85"): v = "SNAP"
            else: v = "KILL"
        print(f" {name}:", v)


{"checks": checks, "w1": w1, "w23": w23, "w45": w45}[sec]()
print(f"[{sec}] {time.time() - T0:.1f} s")
