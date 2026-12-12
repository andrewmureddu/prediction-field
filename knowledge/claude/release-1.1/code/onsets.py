"""
Addendum J: onsets at the vacuum, and the best share at high noise.
Checks J0a-J0d and lines J1-J6 of predictions_gauss_j.md (sha256 07c68975351ff9f9..., frozen 2026-11-21 03:52 UTC).
python3 onsets.py [part]     part in {checks, H, I, big, all}; needs onset_core.py, cw_ref.py, op_ref.py, gauss_core.py
"""
import sys, time
import numpy as np
import mpmath as mp
import onset_core as oc
import cw_ref, op_ref
from gauss_core import hr

PART = sys.argv[1] if len(sys.argv) > 1 else "all"
R = mp.mpf("0.5")
LN2 = mp.log(2)
T0 = time.time()


def lift_alpha(X, P, modes, nu):
    """sum of (lambda - 1) over eigenvalues within 1e-6 of 1, divided by 2 nu."""
    sp = oc.spec(X, P, modes)
    return mp.fsum(l - 1 for l in sp if abs(l - 1) < mp.mpf("1e-6")) / (2 * nu)


# =====================================================================================================  checks
if PART in ("checks", "all"):
    mp.mp.dps = 50
    hr("J0a vacuum structure (H model, nbar = 0) and first-order lifts")
    rng = np.random.default_rng(21)
    worst = mp.mpf(0); counts = set()
    for _ in range(100):
        eta, x = rng.uniform(0.01, 0.95), rng.uniform(0.01, 0.99)
        X, P = oc.H_XP(eta, x, 0)
        for modes in ([0, 1], [1, 2], [0, 1, 2]):
            sp = oc.spec(X, P, modes)
            nontriv = [l for l in sp if abs(l - 1) > mp.mpf("1e-12")]
            counts.add((tuple(modes), len(nontriv)))
            for l in sp:
                if abs(l - 1) <= mp.mpf("1e-12"): worst = max(worst, abs(l - 1))
    print(f"  (subset, number of non-unit eigenvalues) seen on 100 random points: {sorted(counts)}")
    print(f"  largest |lambda - 1| among the unit ones: {mp.nstr(worst, 3)}")
    for (eta, x) in ((0.03, 0.5), (0.1, 0.3)):
        row = []
        for modes in ([0, 1], [1, 2], [0, 1, 2]):
            al = [lift_alpha(*oc.H_XP(eta, x, 0, nu=mp.mpf(10) ** -k), modes, mp.mpf(10) ** -k) for k in (10, 20, 30)]
            row.append(f"{modes}: " + ", ".join(mp.nstr(a, 10) for a in al))
        print(f"  eta {eta}, x {x}: alpha at nu = 1e-10, 1e-20, 1e-30 ->  " + "   ".join(row))
    # I model: F R_F^y at x = 0
    wi = mp.mpf(0)
    for _ in range(30):
        y, nb, eta = rng.uniform(0.01, 0.99), rng.uniform(0.1, 3), rng.uniform(0.01, 0.9)
        X, P = oc.I_XP(eta, 0, y, nb)
        sp = oc.spec(X, P, [2, 4])
        wi = max(wi, abs(sp[0] - 1))
    print(f"  I model, x = 0: smallest symplectic eigenvalue of F R_F^y, worst |lambda_min - 1| over 30 points = {mp.nstr(wi, 3)}"
          f"   {'PASS' if wi < 1e-30 else 'FAIL'}")

    hr("J0b high-precision code against the registered double-precision implementations")
    wh = 0.0
    for _ in range(200):
        r = rng.uniform(0.1, 1.5); eta = rng.uniform(0.01, 0.99); x = rng.uniform(0.01, 1); nb = rng.uniform(0, 3)
        wh = max(wh, abs(float(oc.H_delta(eta, x, nb, mp.mpf(r))) - cw_ref.delta(eta, x, r, nb)))
    wI = 0.0
    for _ in range(60):
        eta, x, y, nb = rng.uniform(0.01, 0.9), rng.uniform(0, 1), rng.uniform(0, 1), rng.uniform(0, 3)
        wI = max(wI, abs(float(oc.I_delta(eta, x, y, nb)) - op_ref.delta(eta, x, y, nb)))
    print(f"  H model: worst |mp - copy_worth| on 200 points = {wh:.1e}   {'PASS' if wh < 1e-12 else 'FAIL'}")
    print(f"  I model: worst |mp - own_purifier| on 60 points = {wI:.1e}   {'PASS' if wI < 1e-12 else 'FAIL'}")


# =====================================================================================================  H onset
def G_mp(nb, seed):
    e0 = oc.H_eta_empty(nb, R, seed[0])
    ea, xs = oc.H_eta_any(nb, R, seed[1], seed[2])
    return ea / e0 - 1, e0, ea, xs


if PART in ("H", "all"):
    mp.mp.dps = 50
    hr("H onset (r = 0.5): G(nbar) in high precision")
    e0d, ead, xd = cw_ref.eta_any(0.5, 0.0)
    seed0 = (e0d, ead, xd)
    G0, e00, ea0, x0 = G_mp(mp.mpf(0), seed0)
    print(f"  nbar 0: eta*_empty {mp.nstr(e00, 15)}  eta*_any {mp.nstr(ea0, 15)}  x* {mp.nstr(x0, 12)}  G(0) {mp.nstr(G0, 15)}")
    NBS = [mp.mpf(10) ** -k for k in (12, 11, 10, 9, 8, 7, 6, 5, 4)] + [mp.mpf("0.01")]
    Dv = {}
    for nb in NBS:
        if nb >= mp.mpf("1e-4"):
            a, b, c = cw_ref.eta_any(0.5, float(nb)); seed = (a, b, c)
        else:
            seed = (float(e00), float(ea0), float(x0))
        G, e0, ea, xs = G_mp(nb, seed)
        Dv[nb] = G0 - G
        print(f"  nbar {mp.nstr(nb, 2):>6}: G {mp.nstr(G, 15)}  D {mp.nstr(G0 - G, 10)}  D/(nbar ln 1/nbar) "
              f"{mp.nstr((G0 - G) / (nb * mp.log(1 / nb)), 8)}  x* {mp.nstr(xs, 8)}   [{time.time() - T0:.0f}s]")
    print(f"  J0b: G(1e-4) = {mp.nstr(G0 - Dv[NBS[8]] , 6)} (H: 0.855),  G(1e-2) = {mp.nstr(G0 - Dv[NBS[9]], 6)} (H: 0.474)")
    ks = list(range(4, 13))
    loc = []
    for k in range(12, 4, -1):
        a, b = mp.mpf(10) ** -k, mp.mpf(10) ** -(k - 1)
        loc.append((k, float(mp.log(Dv[b] / Dv[a]) / mp.log(10))))
    print("  local log-slopes of D: " + ", ".join(f"1e-{k}..1e-{k-1}: {s:.4f}" for k, s in loc))

    hr("J1 / J2 fit D/nbar = A ln(1/nbar) + B over nbar = 1e-12 .. 1e-8")
    pts = [mp.mpf(10) ** -k for k in (12, 11, 10, 9, 8)]
    Lx = np.array([float(mp.log(1 / n)) for n in pts]); Yv = np.array([float(Dv[n] / n) for n in pts])
    A, B = np.polyfit(Lx, Yv, 1)
    res = (A * Lx + B - Yv) / Yv
    rms = float(np.sqrt(np.mean(res ** 2)))
    slope = loc[0][1]
    print(f"  A = {A:.5f}, B = {B:.5f}; relative residuals {np.array2string(res, precision=2)}; RMS {rms:.2e}")
    # alternatives
    A2, B2, C2 = np.polyfit(Lx, Yv, 2)
    print(f"  (reading) quadratic-in-ln fit: ln^2 coefficient {A2:.3e} (vs linear coefficient {B2:.3f})")
    print(f"  local slope 1e-12..1e-11 = {slope:.4f}")
    j1 = "HOLDS" if (A > 0 and rms <= 5e-3 and 0.93 <= slope <= 0.98) else ("KILLED" if (slope <= 0.85 or slope > 1.02) else "SNAPS")
    j2 = "HOLDS" if 50 <= A <= 65 else ("SNAPS" if 40 <= A <= 80 else "KILLED")
    print(f"  J1: {j1}    J2 (A in [50, 65]): {j2}")

    hr("J0d coefficient A from first-order lifts of vacuum normal modes")
    nu = mp.mpf("1e-30")
    Xe, Pe = oc.H_XP(e00, 0, 0, nu=nu)
    a_QS = lift_alpha(Xe, Pe, [0, 1], nu)
    Xa, Pa = oc.H_XP(ea0, x0, 0, nu=nu)
    a_SF = lift_alpha(Xa, Pa, [1, 2], nu); a_QSF = lift_alpha(Xa, Pa, [0, 1, 2], nu)
    kI = -a_QS / LN2; kd = (a_SF - a_QSF) / LN2
    dI0 = mp.diff(lambda e: oc.H_I0(e, 0), e00)
    dm = mp.diff(lambda e: oc.H_delta(e, x0, 0), ea0)
    c_e = -kI * 2 * (1 - e00) / dI0
    c_a = -kd * 2 * (1 - ea0) / dm
    A_th = -(c_a / e00 - ea0 * c_e / e00 ** 2)
    print(f"  alpha(QS') at eta*_empty {mp.nstr(a_QS, 10)};  alpha(S'F) {mp.nstr(a_SF, 10)}, alpha(QS'F) {mp.nstr(a_QSF, 10)} at (eta*_any, x*)")
    print(f"  nu ln(1/nu) coefficients: I0 {mp.nstr(kI, 8)}, delta {mp.nstr(kd, 8)};  dI0/deta {mp.nstr(dI0, 8)}, dm/deta {mp.nstr(dm, 8)}")
    print(f"  threshold shifts per nbar ln(1/nbar): eta*_empty {mp.nstr(c_e, 8)}, eta*_any {mp.nstr(c_a, 8)}")
    print(f"  A (perturbative) = {mp.nstr(A_th, 8)};  A (fit) = {A:.5f};  relative difference {float(A / A_th - 1):+.2e}   "
          f"J0d {'PASS' if abs(A / float(A_th) - 1) < 0.02 else 'FAIL'}")


# =====================================================================================================  I onset
def I_min(eta, y, nb, i0):
    """min over x of delta - I0. Coarse grid in s = ln x on [-90, 0] plus a linear grid, then golden in s."""
    best = (mp.mpf(0), mp.mpf("-inf"))   # x = 0 gives exactly 0
    cand = [mp.mpf(s) / 2 for s in range(-180, 1)]
    vals = []
    for s in cand:
        v = oc.I_delta(eta, mp.e ** s, y, nb) - i0
        vals.append(v)
    for xl in np.linspace(0.05, 1, 20):
        v = oc.I_delta(eta, mp.mpf(xl), y, nb) - i0
        if v < best[0]: best = (v, mp.log(mp.mpf(xl)))
    j = int(np.argmin([float(v) for v in vals]))
    if vals[j] < best[0]:
        lo, hi = cand[max(j - 1, 0)], cand[min(j + 1, len(cand) - 1)]
        v, s = oc.golden(lambda s: oc.I_delta(eta, mp.e ** s, y, nb) - i0, lo, hi, tol=mp.mpf("1e-12"))
        best = min(best, (v, s), key=lambda t: t[0])
    return -best[0], (mp.e ** best[1] if best[1] != mp.mpf("-inf") else mp.mpf(0))


if PART in ("I", "all"):
    mp.mp.dps = 60
    hr("I onset (F-last, r = 0.5): gain(y) = eps - min_x delta at eta*_empty")
    E3 = {}
    for nb in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)):
        e = oc.I_eta_empty(nb, {0.5: 0.065, 1: 0.095, 2: 0.149}[float(nb)])
        i0 = oc.I_I0(e, nb)
        gn, xs = I_min(e, mp.mpf("0.03"), nb, i0)
        E3[float(nb)] = (e, i0)
        print(f"  J0b: nbar {nb}: eta*_empty {mp.nstr(e, 10)};  gain at y = 0.03: {mp.nstr(gn, 5)}  (I E3: 5-9e-4)  x* {mp.nstr(xs, 5)}")
    e, i0 = E3[1.0]
    YG = ["0.002", "0.003", "0.004", "0.005", "0.007", "0.01", "0.014", "0.02"]
    gains, ws, xsl = [], [], []
    for ys in YG:
        y = mp.mpf(ys)
        gn, xs = I_min(e, y, mp.mpf(1), i0)
        w = xs * (1 - e)
        gains.append(gn); ws.append(w); xsl.append(xs)
        print(f"  y {ys:>6}: gain {mp.nstr(gn, 8):>14}  x* {mp.nstr(xs, 6):>12}  ln gain {float(mp.log(gn)) if gn > 0 else float('nan'):9.4f}  "
              f"ln(y w*) {float(mp.log(y * w)) if w > 0 else float('nan'):9.4f}  gain/(y w*) {mp.nstr(gn / (y * w), 6) if w > 0 else '-'}   [{time.time() - T0:.0f}s]")
    pos = all(gn > 0 for gn in gains)
    yv = np.array([float(s) for s in YG])
    if pos:
        lg = np.array([float(mp.log(gn)) for gn in gains])
        p1 = np.polyfit(1 / yv, lg, 1); r1 = float(np.sqrt(np.mean((np.polyval(p1, 1 / yv) - lg) ** 2)))
        p2 = np.polyfit(np.log(yv), lg, 1); r2 = float(np.sqrt(np.mean((np.polyval(p2, np.log(yv)) - lg) ** 2)))
        kg = -p1[0]
        lw = np.array([float(mp.log(mp.mpf(s) * w)) for s, w in zip(YG, ws)])
        pw = np.polyfit(1 / yv, lw, 1); kw = -pw[0]
        rw = float(np.sqrt(np.mean((np.polyval(pw, 1 / yv) - lw) ** 2)))
        print(f"  fit ln gain = a - k/y: k = {kg:.5f}, a = {p1[1]:.4f}, RMS {r1:.4f};   power law: p = {p2[0]:.3f}, RMS {r2:.4f};  ratio {r1 / r2:.4f}")
        print(f"  fit ln(y w*) = b - k_w/y: k_w = {kw:.5f}, b = {pw[1]:.4f}, RMS {rw:.4f};  k_w/k_gain = {kw / kg:.4f}")
        j3 = "HOLDS" if r1 <= r2 / 3 else "SNAPS"
        r = kw / kg
        j4 = "HOLDS" if 0.85 <= r <= 1.15 else ("SNAPS" if 0.5 <= r <= 2 else "KILLED")
    else:
        j3, j4 = "KILLED", "KILLED"
    print(f"  gain > 0 at every y: {pos}")
    print(f"  J3: {j3}    J4: {j4}")


# =====================================================================================================  large nbar
def H_best_global(eta, nb, r):
    """double-precision grid seed, then mp golden; endpoints checked."""
    e = float(eta)
    xs = np.linspace(0, 1, 201)
    vals = [cw_ref.delta(e, x, float(r), float(nb)) for x in xs]
    i = int(np.argmin(vals))
    if i == len(xs) - 1:
        v1 = oc.H_delta(eta, 1, nb, r)
        v2, x2 = oc.golden(lambda x: oc.H_delta(eta, x, nb, r), mp.mpf("0.99"), mp.mpf(1))
        return (v1, mp.mpf(1)) if v1 <= v2 else (v2, x2)
    return oc.H_best(eta, nb, r, xs[i], half=mp.mpf("0.006"))


if PART in ("big", "all"):
    mp.mp.dps = 40
    hr("J0c / J5 / J6 large nbar (H model)")
    for rr in ("0.5", "0.25", "1"):
        r = mp.mpf(rr); c = mp.cosh(2 * r)
        # u*: I0 at eta = 1 with noise 2u = eps
        ustar = mp.findroot(lambda u: oc.H_delta(1, 0, 0, r, nu=2 * u) - oc.EPS, mp.mpf(10))
        print(f"  r = {rr}: u* = {mp.nstr(ustar, 10)}")
        Gs = {}
        for nb in ([100, 1000, 10000] if rr == "0.5" else [1000, 10000]):
            nbm = mp.mpf(nb)
            e0 = mp.findroot(lambda e: oc.H_I0(e, nbm, r) - oc.EPS, (1 - 5 * ustar / nbm, 1 - ustar / (5 * nbm)), solver="anderson")
            # eta*_any: m(eta) - eps; bracket from e0 upward, bisection in mp
            a = e0; b = e0 + (1 - e0) * mp.mpf("0.5")
            fb = H_best_global(b, nbm, r)[0] - oc.EPS
            while fb <= 0:
                a, b = b, b + (1 - b) / 2; fb = H_best_global(b, nbm, r)[0] - oc.EPS
            for _ in range(70):
                mid = (a + b) / 2
                if H_best_global(mid, nbm, r)[0] - oc.EPS <= 0: a = mid
                else: b = mid
            ea = a
            v, xs = H_best_global(ea, nbm, r)
            G = ea / e0 - 1
            w = xs * (1 - ea)
            Gs[nb] = G
            print(f"    nbar {nb:>6}: eta*_empty {mp.nstr(e0, 12)}  nbar(1-eta*_empty) {mp.nstr(nbm * (1 - e0), 8)} "
                  f"(/u* {mp.nstr(nbm * (1 - e0) / ustar, 6)})  eta*_any {mp.nstr(ea, 14)}  G {mp.nstr(G, 6)}  x* {mp.nstr(xs, 6)}  "
                  f"w* {mp.nstr(w, 6)}  nbar w* {mp.nstr(nbm * w, 6)}  bound ok {bool(w <= 1 - ea <= 1 - e0)}   [{time.time() - T0:.0f}s]")
            if rr == "0.5": globals().setdefault("X5", {})[nb] = xs
            else: globals().setdefault("XR", {})[(rr, nb)] = xs
        if rr == "0.5":
            q = float(-mp.log(Gs[10000] / Gs[1000]) / mp.log(10))
            q2 = float(-mp.log(Gs[1000] / Gs[100]) / mp.log(10))
            print(f"    local log-slope of G: 100..1e3 {q2:.4f}, 1e3..1e4 {q:.4f}")
            Q = q
    j5a = X5[1000] >= mp.mpf("0.95") and X5[10000] >= mp.mpf("0.97")
    j5b = all(XR[(rr, 10000)] >= mp.mpf("0.9") for rr in ("0.25", "1"))
    j5 = "HOLDS" if (j5a and j5b) else ("SNAPS" if j5a else ("KILLED" if X5[10000] < mp.mpf("0.9") else "SNAPS"))
    j6 = "HOLDS" if 1.5 <= Q <= 2.05 else ("SNAPS" if 1.2 <= Q < 1.5 else "KILLED")
    print(f"  J5: {j5}    J6 (q in [1.5, 2.05]): {j6}")

print(f"\n[total {time.time() - T0:.0f}s]")
