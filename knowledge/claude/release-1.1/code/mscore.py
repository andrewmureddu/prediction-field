"""
Batch M: checks M0a-M0d and lines M1-M5 of claude/predictions_gauss_m.md
(sha256 b5093c4a47589226..., frozen 2026-11-22 07:51:54 UTC).
python3 mscore.py <part>     part in: M0ab, M0c, M0d, M1, M23, M4, M5
"""
import sys, time
import numpy as np
import mpmath as mp
import kcore as k, lcore as L, mcore as M

PART = sys.argv[1]
T0 = time.time()
N_ = lambda v, d=8: mp.nstr(v, d)
def tm(): return f"[{time.time() - T0:.0f}s]"
def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78, flush=True)

R_LO_L = mp.mpf("0.3558132")

# ====================================================================== M0a, M0b
if PART == "M0ab":
    mp.mp.dps = 50
    hr("M0a n = 0 closed forms (I0, delta_het, delta_q) against kcore at 20 random (r, eta, x); dps 50")
    rng = np.random.default_rng(22)
    wI = wh = wq = mp.mpf(0)
    for _ in range(20):
        r = mp.mpf(rng.uniform(0.1, 2.0)); e = mp.mpf(rng.uniform(0.001, 0.9)); x = mp.mpf(rng.uniform(0.01, 1.0))
        w = x * (1 - e)
        wI = max(wI, abs(M.I0_pl(e, r) - k.H_I0(e, 0, r)))
        wh = max(wh, abs(M.dhet_pl(e, w, r) - k.H_delta_M(e, x, 0, r=r)))
        wq = max(wq, abs(M.dq_pl(e, w, r) - k.H_delta_q(e, x, 0, r)))
    print(f"  worst |diff|: I0 {N_(wI, 3)}  delta_het {N_(wh, 3)}  delta_q {N_(wq, 3)}   "
          f"M0a {'PASS' if max(wI, wh, wq) < mp.mpf('1e-20') else 'FAIL'}  {tm()}", flush=True)

    mp.mp.dps = 40
    hr("M0b closed-form a_het(n = 0) vs lcore.H_slope_cf; r_lo; gains at r = 0.5, 1; dps 40")
    wd = mp.mpf(0)
    for r in ("0.25", "0.3558", "0.5", "1", "1.5"):
        rm = mp.mpf(r); e0 = M.eta_empty_pl(rm)
        a1 = M.a_pl(e0, rm); a2 = L.H_slope_cf(e0, 0, rm)
        wd = max(wd, abs(a1 - a2))
        print(f"  r {r:>6}: eta*_empty {N_(e0, 12)}  a_het(0) closed {N_(a1, 14)}  lcore {N_(a2, 14)}")
    rlo = k.root_bisect(M.a0_cf, mp.mpf("0.3"), mp.mpf("0.4"), mp.mpf("1e-30"))
    print(f"  worst |diff| {N_(wd, 3)};  r_lo = {N_(rlo, 25)}  (L: 0.3558132; |diff| {N_(abs(rlo - R_LO_L), 3)})")
    print(f"  N(r_lo) = sinh^2 r_lo = {N_(M.Nof(rlo), 20)};  eta*_empty(r_lo) = {N_(M.eta_empty_pl(rlo), 20)};  "
          f"N eta* = {N_(M.Nof(rlo) * M.eta_empty_pl(rlo), 15)}")
    okb = wd < mp.mpf("1e-20") and abs(rlo - R_LO_L) < mp.mpf("1e-7")
    for r, Gq_ref, Gh_ref in (("0.5", "0.881414528", "0.0334"), ("1", "2.815", "0.654")):
        Gq = M.gain_pl(mp.mpf(r), "q"); Gh = M.gain_pl(mp.mpf(r), "het")
        print(f"  r {r}: G(0) {N_(Gq[0], 12)} (ref {Gq_ref}) x* {N_(Gq[1], 6)};  G_het(0) {N_(Gh[0], 10)} (ref {Gh_ref}) x*_het {N_(Gh[1], 6)}  {tm()}", flush=True)
        okb &= abs(Gq[0] - mp.mpf(Gq_ref)) < 10 ** (-len(Gq_ref.split('.')[1])) and abs(Gh[0] - mp.mpf(Gh_ref)) < 10 ** (-len(Gh_ref.split('.')[1]))
    print(f"  M0b {'PASS' if okb else 'FAIL'}")

# ====================================================================== M0c
if PART == "M0c":
    mp.mp.dps = 40
    hr("M0c n -> infinity: a_het(n) -> a_inf like 1/n; r_hi = root of a_inf; divergence of n_c near r_hi")
    ok = True
    for r in ("0.5", "1"):
        rm = mp.mpf(r); ai = M.a_inf(rm)
        d = []
        for nb in ("1e3", "1e4", "1e5"):
            a = L.H_a_cf(mp.mpf(nb), rm)[0]; d.append(a - ai)
            print(f"  r {r}: n {nb}: a_het {N_(a, 14)}  a_inf {N_(ai, 14)}  diff {N_(a - ai, 6)}  n*diff {N_((a - ai) * mp.mpf(nb), 8)}", flush=True)
        s = mp.log(abs(d[2] / d[0])) / mp.log(100)
        ok &= -1.05 <= s <= -0.95
        print(f"    log-slope of |a - a_inf| (1e3 -> 1e5) = {N_(s, 6)};  nu_inf = {N_(M.nu_inf(rm), 12)}")
    for r in ("0.55", "0.6", "0.62", "0.7"):
        print(f"  a_inf(r = {r}) = {N_(M.a_inf(mp.mpf(r)), 10)}", flush=True)
    rhi = k.root_bisect(M.a_inf, mp.mpf("0.55"), mp.mpf("0.7"), mp.mpf("1e-25"))
    print(f"  r_hi = {N_(rhi, 20)}  (L proxy 0.6013; diff {N_(rhi - mp.mpf('0.6013'), 3)})  {tm()}", flush=True)
    ok &= abs(rhi - mp.mpf("0.6013")) < mp.mpf("1e-4")
    # L's proxy recomputed at full precision
    rpx = k.root_bisect(lambda r: L.H_a_cf(mp.mpf("1e4"), r)[0], mp.mpf("0.55"), mp.mpf("0.7"), mp.mpf("1e-14"))
    print(f"  L's proxy root (a_het(1e4) = 0) at full precision: {N_(rpx, 14)};  r_hi - proxy = {N_(rhi - rpx, 4)}")
    nc = {}
    for dr in ("1e-3", "1e-4"):
        rm = rhi - mp.mpf(dr)
        f = lambda lg: L.H_a_cf(mp.mpf(10) ** lg, rm)[0]
        lg = k.root_bisect(f, mp.mpf(0), mp.mpf(9), mp.mpf("1e-12"))
        nc[dr] = mp.mpf(10) ** lg
        print(f"  r_hi - r = {dr}: n_c = {N_(nc[dr], 10)};  n_c (r_hi - r) = {N_(nc[dr] * mp.mpf(dr), 8)}  {tm()}", flush=True)
    p = mp.log(nc["1e-4"] / nc["1e-3"]) / mp.log(10)
    ok &= 0.95 <= p <= 1.05
    print(f"  divergence exponent p = {N_(p, 8)}")
    print(f"  M0c {'PASS' if ok else 'FAIL'}")

# ====================================================================== M0d
if PART == "M0d":
    mp.mp.dps = 30
    hr("M0d I model: b(v) = v^T A v / (v^T V_K v) for generalized-quadrature homodyne; Tr[A (V_K + sigma)^-1] for any seed")
    rng = np.random.default_rng(7)
    worst = mp.mpf(0); wh = mp.mpf(0); ws = mp.mpf(0)
    for nb, y in (("0.1", "0.5"), ("1", "0.25"), ("0.03", "1")):
        nbm, ym = mp.mpf(nb), mp.mpf(y)
        e0 = L.I_eta_empty(nbm)
        A, VK, V, I0, hh = M.key_A(e0, ym, nbm)
        for _ in range(10):
            v = [mp.mpf(t) for t in rng.normal(size=4)]
            d, den = M.I_delta_quad(V, v)
            bd = (d - I0) / hh; bp = M.quad_form_pred(A, VK, v)
            worst = max(worst, abs(bd - bp) / abs(bp))
        bh = (A * mp.inverse(VK + mp.eye(4)))
        bh = mp.fsum(bh[i, i] for i in range(4))
        bL = L.I_slope_fd(e0, ym, nbm)
        wh = max(wh, abs(bh - bL) / abs(bL))
        for _ in range(3):   # random pure two-mode seeds: rotated squeezing on each mode, then a random beam splitter
            z1, z2, t1, t2, th = rng.uniform(-2, 2), rng.uniform(-2, 2), rng.uniform(0, 3), rng.uniform(0, 3), rng.uniform(0, 1.5)
            S1 = L.seed(mp.exp(z1), t1); S2 = L.seed(mp.exp(z2), t2)
            sg = mp.zeros(4)
            for i in range(2):
                for j in range(2): sg[i, j] = S1[i, j]; sg[2 + i, 2 + j] = S2[i, j]
            cb, sb = mp.cos(th), mp.sin(th)
            B = mp.matrix([[cb, 0, sb, 0], [0, cb, 0, sb], [-sb, 0, cb, 0], [0, -sb, 0, cb]])
            sg = B * sg * B.T
            bd = (M.I_delta_sig(V, sg) - I0) / hh
            W = mp.inverse(VK + sg); bp = mp.fsum((A * W)[i, i] for i in range(4))
            ws = max(ws, abs(bd - bp) / abs(bp))
        print(f"  n {nb}, y {y}: eta*_empty {N_(e0)}  het slope Tr[A(V_K+I)^-1] {N_(bh, 12)}  L's b(y) {N_(bL, 12)}  {tm()}", flush=True)
    print(f"  worst rel. error: random quadratures {N_(worst, 3)};  heterodyne {N_(wh, 3)};  random two-mode seeds {N_(ws, 3)}")
    print(f"  M0d {'PASS' if max(worst, wh, ws) < mp.mpf('1e-8') else 'FAIL'}")

# ====================================================================== M1
if PART == "M1":
    mp.mp.dps = 50
    hr("M1 heterodyne gain onset just above r_lo (n = 0, closed forms, dps 50)")
    rlo = k.root_bisect(M.a0_cf, mp.mpf("0.3"), mp.mpf("0.4"), mp.mpf("1e-40"))
    print(f"  r_lo = {N_(rlo, 30)}")
    out = {}
    for dr in ("1e-4", "1e-3", "3e-3", "1e-2"):
        rm = rlo + mp.mpf(dr)
        G, xs, e0, es = M.gain_pl(rm, "het")
        a = M.a_pl(e0, rm)
        out[dr] = (G, xs)
        print(f"  r - r_lo = {dr:>5}: a_het(0) {N_(a, 8)}  G_het(0) {N_(G, 10)}  x*_het {N_(xs, 8)}  G/(dr)^2 {N_(G / mp.mpf(dr) ** 2, 8)}  {tm()}", flush=True)
    q = mp.log(out["1e-2"][0] / out["1e-3"][0]) / mp.log(10)
    x0 = all(out[a][1] < out[b][1] for a, b in (("1e-4", "1e-3"), ("1e-3", "1e-2"))) and out["1e-4"][1] < mp.mpf("0.05")
    print(f"  local exponent q (1e-3 -> 1e-2) = {N_(q, 8)};  x* falls towards 0 as r -> r_lo+: {x0}")
    v = "HOLDS" if (1.8 <= q <= 2.2 and x0) else ("SNAPS" if ((1.5 <= q < 1.8 or 2.2 < q <= 2.6) and x0) else "KILLED")
    # curvature of delta_het - I0 in w at r_lo (reading aid for the onset)
    e0 = M.eta_empty_pl(rlo)
    f = lambda w: M.dhet_pl(e0, w, rlo) - M.I0_pl(e0, rlo)
    for w in ("1e-6", "1e-4", "1e-2"):
        wm = mp.mpf(w); print(f"    at r_lo: (delta_het - I0)/w^2 at w = {w}: {N_(f(wm) / wm ** 2, 10)}")
    print(f"  M1: {v}")

# ====================================================================== M2 / M3
if PART == "M23":
    mp.mp.dps = 30
    hr("M2 / M3 quantum fraction R(r) = G_het(0)/G(0) (n = 0, closed forms)")
    R = {}
    for r in ("0.4", "0.5", "0.6", "0.75", "1", "1.25", "1.5", "3"):
        rm = mp.mpf(r)
        Gq, xq, e0, _ = M.gain_pl(rm, "q"); Gh, xh, _, _ = M.gain_pl(rm, "het")
        R[r] = Gh / Gq
        print(f"  r {r:>4}: eta*_empty {N_(e0, 8)}  G(0) {N_(Gq, 8)} (x* {N_(xq, 5)})  G_het(0) {N_(Gh, 8)} (x* {N_(xh, 5)})  R {N_(R[r], 6)}  {tm()}", flush=True)
    grid = ["0.4", "0.5", "0.6", "0.75", "1", "1.25", "1.5"]
    inc = all(R[a] < R[b] for a, b in zip(grid, grid[1:]))
    r15 = R["1.5"]
    v2 = "HOLDS" if inc and 0.30 <= r15 <= 0.55 else ("SNAPS" if inc and (0.24 <= r15 < 0.30 or 0.55 < r15 <= 0.70) else "KILLED")
    r3 = R["3"]
    v3 = "HOLDS" if r15 < r3 < 1 else ("SNAPS" if r15 - mp.mpf("0.05") < r3 <= r15 else "KILLED")
    print(f"  R strictly increasing on the grid: {inc};  R(1.5) = {N_(r15, 6)};  R(3) = {N_(r3, 6)}")
    print(f"  M2: {v2}    M3: {v3}")

# ====================================================================== M4
if PART == "M4":
    mp.mp.dps = 30
    hr("M4 I model (r = 0.5): eigenvalues of the key matrix A on L's dead zone")
    neg = {}
    for nb in ("0.05", "0.1", "0.2", "0.3"):
        nbm = mp.mpf(nb); e0 = L.I_eta_empty(nbm)
        for y in ("0", "0.25", "0.5", "0.75", "1"):
            A, VK, V, I0, hh = M.key_A(e0, mp.mpf(y), nbm)
            ev, Q = mp.eigsy(A)
            ev = [ev[i] for i in range(4)]
            i = min(range(4), key=lambda j: ev[j]); vmin = [Q[j, i] for j in range(4)]
            bh = mp.fsum((A * mp.inverse(VK + mp.eye(4)))[j, j] for j in range(4))
            bmin = M.quad_form_pred(A, VK, vmin)
            neg[(nb, y)] = min(ev) < -mp.mpf("1e-10") * max(abs(e) for e in ev)
            print(f"  n {nb:>4} y {y:>4}: eig(A) {[N_(e, 5) for e in sorted(ev)]}  het b {N_(bh, 6)}  best-quadrature b {N_(bmin, 6)}  "
                  f"v_min (xF,pF,xR,pR) {[N_(t, 3) for t in vmin]}  {tm()}", flush=True)
    bad_mid = any(neg[(nb, y)] for nb in ("0.1", "0.2") for y in ("0", "0.25", "0.5", "0.75", "1"))
    bad_any = any(neg.values())
    v = "HOLDS" if not bad_any else ("SNAPS" if not bad_mid else "KILLED")
    print(f"  negative eigenvalue anywhere: {bad_any};  at n = 0.1 or 0.2: {bad_mid}")
    print(f"  M4: {v}")

# ====================================================================== M5
if PART == "M5":
    mp.mp.dps = 80
    hr("M5 quantum linear coefficient c_q at large n (eta = eta*_empty), (delta_q - I0)/w = kappa ln(1/w) + c_q")
    W = [mp.mpf(10) ** (-p) for p in (30, 40, 50)]

    def cq(r, nb):
        e0 = L.H_eta_empty(nb, r)
        I0 = k.H_I0(e0, nb, r)
        f = [(k.H_delta_q(e0, w / (1 - e0), nb, r) - I0) / w for w in W]
        Ls = [mp.log(1 / w) for w in W]
        kap = (f[0] - f[1]) / (Ls[0] - Ls[1]); c = f[0] - kap * Ls[0]
        c3 = f[2] - kap * Ls[2]
        return c, kap, c3 - c

    for nb in ("1e4", "1e6"):
        nbm = mp.mpf(nb)
        for r in ("0.2", "0.25", "0.3", "0.35", "0.4", "0.45", "0.5", "0.6"):
            c, kap, res = cq(mp.mpf(r), nbm)
            print(f"  n {nb} r {r:>4}: kappa {N_(kap, 10)}  c_q {N_(c, 10)}  (3rd-point residual {N_(res, 3)})  {tm()}", flush=True)
    rc = {}
    for nb in ("1e4", "1e6"):
        nbm = mp.mpf(nb)
        rc[nb] = k.root_bisect(lambda r: cq(r, nbm)[0], mp.mpf("0.2"), mp.mpf("0.6"), mp.mpf("1e-9"))
        print(f"  r_c (n = {nb}) = {N_(rc[nb], 10)}  {tm()}", flush=True)
    r_c = rc["1e6"]
    print(f"  r_c = {N_(r_c, 10)};  r_c - r_lo = {N_(r_c - R_LO_L, 6)}")
    held = 0.30 <= r_c <= 0.45 and abs(r_c - R_LO_L) > 0.005
    snap = (0.25 <= r_c < 0.30 or 0.45 < r_c < 0.50) and abs(r_c - R_LO_L) > 0.005
    print(f"  M5: {'HOLDS' if held else ('SNAPS' if snap else 'KILLED')}")

print(f"\n[{PART} done in {time.time() - T0:.1f}s]")
