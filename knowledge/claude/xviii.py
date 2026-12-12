"""
Part XVIII: looking is pricing.  Every registered number (K0-K4, F1-F5).
Registered predictions: claude/predictions_xviii.md (sha256 f3fb490abff12df8..., frozen 2026-11-21 08:47 UTC).

python3 xviii.py K      (checks K0-K2, seconds)
python3 xviii.py DP     (checks K3-K4, dynamic programming, a few minutes)
python3 xviii.py F      (forecasts F1-F5, world B, under a minute)
"""
import sys, math
import numpy as np
from scipy.optimize import minimize_scalar, brentq

# ------------------------------------------------------------------ Kalman harvest
def u_from(s, oma2):
    """u = r*Pi (prior variance times precision), given s = r*q and oma2 = 1 - a^2.
    Stable form of Part XIV's closed form u = 1/2[(s - 1 + a^2) + sqrt((1 - a^2 - s)^2 + 4s)]."""
    Bp = oma2 - s
    D = np.sqrt(Bp * Bp + 4.0 * s)
    return np.where(Bp > 0, 2.0 * s / (Bp + D), 0.5 * (D - Bp))

def hA(r, R, f, a=0.0):
    """World A (shrink): innovation f(R), fixed persistence a."""
    return 0.5 * np.log1p(u_from(r * f(R), 1.0 - a * a))

def hB(r, R, f):
    """World B (slow): innovation f(R), persistence a(R) = sqrt(1 - f(R)), so 1 - a^2 = f(R) exactly."""
    q = f(R)
    return 0.5 * np.log1p(u_from(r * q, q))

FORMS = {
    "EXP": lambda R: np.exp(-2.0 * R),
    "GAU": lambda R: np.exp(-R * R),
    "POW5": lambda R: (1.0 + R) ** -5.0,
}
EINV = {"EXP": lambda k: k / 2.0, "GAU": lambda k: math.sqrt(k / 2.0), "POW5": lambda k: k / (5.0 - k)}

# ------------------------------------------------------------------ robust 1-D maximiser
def argmax_log(obj, lo, hi, n=2001):
    """Global max of obj(x) for x in [lo, hi] (log grid, then bounded refine around the best cell)."""
    xs = np.logspace(np.log10(lo), np.log10(hi), n)
    v = np.array([obj(x) for x in xs])
    j = int(np.argmax(v))
    a, b = xs[max(j - 1, 0)], xs[min(j + 1, n - 1)]
    res = minimize_scalar(lambda lx: -obj(math.exp(lx)), bounds=(math.log(a), math.log(b)),
                          method="bounded", options={"xatol": 1e-13})
    return math.exp(res.x)

def social_R(n, h, f):
    return argmax_log(lambda R: n * h(R / n, R, f), 1e-4, 50.0)

def best_resp(Rm, h, f):
    return argmax_log(lambda x: h(x, x + Rm, f), 1e-5, 50.0)

def nash_R(n, h, f):
    """Symmetric Nash: root of log br((n-1) r) - log r on a log grid."""
    g = lambda lr: math.log(best_resp((n - 1) * math.exp(lr), h, f)) - lr
    grid = np.linspace(math.log(1e-3), math.log(20.0), 121)
    vals = [g(x) for x in grid]
    for x0, x1, v0, v1 in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if v0 > 0 and v1 <= 0:
            return n * math.exp(brentq(g, x0, x1, xtol=1e-12))
    return float("nan")

hA0 = lambda r, R, f: hA(r, R, f, 0.0)
hA9 = lambda r, R, f: hA(r, R, f, 0.9)

def hr(t):
    print("\n" + "=" * 86 + "\n" + t + "\n" + "=" * 86)

# ------------------------------------------------------------------ K0-K2
def run_K():
    hr("K0. Reproduction of Part XIV E1 (EXP) and world B with back-action switched off")
    f = FORMS["EXP"]
    worst = 0.0
    for a, h in ((0.0, hA0), (0.9, hA9)):
        for n in (2, 3):
            Rs, Rn = social_R(n, h, f), nash_R(n, h, f)
            th = Rn / Rs
            worst = max(worst, abs(th / n - 1))
            print(f"  a={a:.1f} n={n}: R_soc={Rs:.6f} (0.5)  R_nash={Rn:.6f} ({n / 2:.1f})  Theta={th:.6f}")
    one = lambda R: np.ones_like(np.asarray(R, dtype=float))
    rr = np.logspace(-4, 3, 400)
    dB = np.max(np.abs(hB(rr, rr, one) - hA0(rr, rr, one)))
    print(f"  worst Theta relative error {worst:.2e}   K0 Theta {'PASS' if worst < 1e-4 else 'FAIL'}")
    print(f"  max |hB - hA| with f = 1: {dB:.2e}   K0 B=A {'PASS' if dB < 1e-12 else 'FAIL'}")

    hr("K1. Floors in crowds: phi_c(n) = K/(1+K), K = (k/n) e^{-(1+n/k)}")
    fam = {"EXP": (2.0, 1.0), "GAU": (1.0, 2.0)}       # g = exp(-c R^k)
    registered = {"EXP": [0.119203, 0.024289, 0.006068, 0.0004955],
                  "GAU": [0.308562, 0.119203, 0.051884, 0.011935]}
    ok_i, ok_ii = True, True
    for name, (c, k) in fam.items():
        g = lambda R, c=c, k=k: np.exp(-c * R ** k)
        for j, n in enumerate((1, 2, 3, 5)):
            K = (k / n) * math.exp(-(1 + n / k))
            pc = K / (1 + K)
            # (i) numeric max of eps_phi at phi_c
            eps = lambda R, phi: (1 - phi) * g(R) * c * k * R ** k / (phi + (1 - phi) * g(R))
            Rpk = ((1 + n / k) / c) ** (1 / k)
            res = minimize_scalar(lambda R: -eps(R, pc), bounds=(0.5 * Rpk, 2 * Rpk), method="bounded",
                                  options={"xatol": 1e-12})
            emax = -res.fun
            ok_i &= abs(emax - n) < 1e-7
            # (ii) Kalman harvest derivative on the symmetric ray, a = 0 and 0.9
            rgrid = np.logspace(-3, 3, 601)
            flags = []
            for a in (0.0, 0.9):
                for fac in (0.97, 1.03):
                    phi = fac * pc
                    fphi = lambda R, phi=phi: phi + (1 - phi) * g(R)
                    hstep = 1e-5
                    up = hA(rgrid * math.exp(hstep), rgrid * math.exp(hstep) + (n - 1) * rgrid, fphi, a)
                    dn = hA(rgrid * math.exp(-hstep), rgrid * math.exp(-hstep) + (n - 1) * rgrid, fphi, a)
                    d = up - dn
                    plus_to_minus = bool(np.any((d[:-1] > 0) & (d[1:] < 0)))
                    allpos = bool(np.all(d > 0))
                    good = plus_to_minus if fac < 1 else allpos
                    flags.append(good)
            ok_ii &= all(flags)
            print(f"  {name} n={n}: phi_c={pc:.7f} (registered {registered[name][j]})  max eps at phi_c={emax:.10f}  "
                  f"Kalman sign test (a=0: 0.97,1.03; a=0.9: 0.97,1.03) {flags}")
    print(f"  K1(i) {'PASS' if ok_i else 'FAIL'}   K1(ii) {'PASS' if ok_ii else 'FAIL'}")

    hr("K2. Crowd-steepness duality: phi_c(n; k) = phi_c(1; k/n), g = exp(-R^k), numeric root in phi")
    def phic_num(n, k):
        # search over x = R^k (log grid), so the grid covers every steepness k; eps = k x g/(phi+(1-phi)g)(1-phi)
        def emax(phi):
            def e(lx):
                x = math.exp(lx)
                gx = math.exp(-x)
                return -((1 - phi) * gx * k * x / (phi + (1 - phi) * gx))
            grid = np.linspace(-8, 7, 3001)
            v = [e(x) for x in grid]
            j = int(np.argmin(v))
            r = minimize_scalar(e, bounds=(grid[max(j - 1, 0)], grid[min(j + 1, 3000)]), method="bounded",
                                options={"xatol": 1e-13})
            return -r.fun
        return brentq(lambda phi: emax(phi) - n, 1e-300 if n / k > 30 else 1e-200, 0.999999, xtol=1e-16,
                      rtol=1e-14)
    worst = 0.0
    for k in (1, 2, 4, 8):
        for n in (1, 2, 4):
            a_, b_ = phic_num(n, k), phic_num(1, k / n)
            rel = abs(a_ - b_) / b_
            worst = max(worst, rel)
            print(f"  k={k} n={n}: phi_c(n;k)={a_:.12e}  phi_c(1;k/n)={b_:.12e}  rel diff {rel:.1e}")
    print(f"  K2 worst relative difference {worst:.1e}   {'PASS' if worst < 1e-9 else 'FAIL'}")

# ------------------------------------------------------------------ K3-K4: dynamic programming
def solve_dp(f, rho, T=1.0, Rm=0.0, M=4.0, Nm=401, rmax=4.0, Nr=801, dt=0.005, V0=None, tol=1e-11,
             maxit=200000):
    """Discounted DP for one watcher at rate r while others add a constant Rm.
    Memory: m' = m + (dt/T)(r + Rm - m).  Reward 1/2 ln(1 + r f(m)) dt.  Discount exp(-rho dt)."""
    m = np.linspace(0.0, M, Nm)
    r = np.linspace(0.0, rmax, Nr)
    mm, rr = np.meshgrid(m, r, indexing="ij")
    mp = np.clip(mm + (dt / T) * (rr + Rm - mm), 0.0, M)
    pos = mp / (M / (Nm - 1))
    i0 = np.minimum(np.floor(pos).astype(int), Nm - 2)
    w = pos - i0
    rew = 0.5 * np.log1p(rr * f(mm)) * dt
    beta = math.exp(-rho * dt)
    V = np.zeros(Nm) if V0 is None else V0.copy()
    for it in range(maxit):
        Q = rew + beta * (V[i0] * (1 - w) + V[i0 + 1] * w)
        Vn = Q.max(axis=1)
        if np.max(np.abs(Vn - V)) < tol:
            V = Vn
            break
        V = Vn
    pol = r[np.argmax(Q, axis=1)]
    return m, pol, V, it

def path_from(m, pol, Rm=0.0, T=1.0, dt=0.005, steps=40000):
    x, xs = 0.0, []
    for _ in range(steps):
        rx = np.interp(x, m, pol)
        x = x + (dt / T) * (rx + Rm - x)
        xs.append(x)
    return np.array(xs)

def run_DP():
    hr("K3. Lag with impatience, one watcher: eps(m*) = 1 + rho T  (T = 1, grid step 0.01 in m)")
    cases = [("EXP", 0.5, 0.75), ("EXP", 2.0, 1.5), ("GAU", 0.5, math.sqrt(0.75)), ("GAU", 2.0, math.sqrt(1.5))]
    step = 4.0 / 400
    allok = True
    for name, rhoT, mstar in cases:
        m, pol, V, it = solve_dp(FORMS[name], rhoT)
        xs = path_from(m, pol)
        mss = xs[-1]
        mono = bool(np.all(np.diff(xs) >= -1e-12))
        ok = abs(mss - mstar) <= 2 * step and mono
        allok &= ok
        print(f"  {name} rhoT={rhoT}: m_ss={mss:.4f}  predicted {mstar:.4f}  |diff|={abs(mss - mstar):.4f} "
              f"(<= {2 * step:.3f}?)  monotone={mono}  VI iterations={it}")
    print(f"  K3 {'PASS' if allok else 'FAIL'}")

    hr("K4. Lag with impatience, two watchers (open-loop Nash): eps(m) = n(1 + rho T); EXP, rho T = 0.5 -> m = 1.5")
    f = FORMS["EXP"]
    warm = {"V": None}
    def br_ss(r_other):
        m, pol, V, it = solve_dp(f, 0.5, Rm=r_other, V0=warm["V"])   # warm start: same fixed point, faster
        warm["V"] = V
        xs = path_from(m, pol, Rm=r_other)
        return xs[-1] - r_other           # own steady-state rate
    lo, hi = 0.5, 1.0
    glo, ghi = br_ss(lo) - lo, br_ss(hi) - hi
    print(f"  bracket: BR(0.5)-0.5 = {glo:+.4f}, BR(1.0)-1.0 = {ghi:+.4f}")
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        gm = br_ss(mid) - mid
        if (gm > 0) == (glo > 0):
            lo, glo = mid, gm
        else:
            hi, ghi = mid, gm
    rsym = 0.5 * (lo + hi)
    msym = 2 * rsym
    print(f"  symmetric steady state: r_i = {rsym:.4f}, m = {msym:.4f}  predicted 1.5000  "
          f"|diff| = {abs(msym - 1.5):.4f}  K4 {'PASS' if abs(msym - 1.5) <= 2 * step else 'FAIL'}")

# ------------------------------------------------------------------ F1-F5: world B
def run_F():
    f = FORMS["EXP"]
    hr("F1. Single watcher, world B vs world A (EXP)")
    RA = argmax_log(lambda r: hA0(r, r, f), 1e-4, 50)
    RB = argmax_log(lambda r: hB(r, r, f), 1e-4, 50)
    uB = float(u_from(RB * f(RB), f(RB)))
    print(f"  A: R* = {RA:.6f} (0.5)   B: R* = {RB:.6f}, u* = {uB:.6f}   band [0.74, 0.82]: "
          f"{'HOLDS' if 0.74 <= RB <= 0.82 else 'KILLED'}")

    hr("F2-F4. The commons in world B (EXP); world A alongside")
    out = {}
    for n in (1, 2, 3, 5):
        RsA = social_R(n, hA0, f)
        RsB = social_R(n, hB, f)
        if n > 1:
            RnA, RnB = nash_R(n, hA0, f), nash_R(n, hB, f)
        else:
            RnA, RnB = RsA, RsB
        out[n] = (RsA, RnA, RsB, RnB)
        print(f"  n={n}: A R_soc={RsA:.5f} R_nash={RnA:.5f} Theta_A={RnA / RsA:.4f} | "
              f"B R_soc={RsB:.5f} R_nash={RnB:.5f} Theta_B={RnB / RsB:.4f}")
    th = {n: out[n][3] / out[n][2] for n in (2, 3, 5)}
    below = [th[n] < n for n in (2, 3, 5)]
    v2 = "KILLED" if th[2] >= 2.0 else ("HOLDS" if all(below) else "SNAPS")
    print(f"  F2: Theta_B = {th[2]:.4f}, {th[3]:.4f}, {th[5]:.4f} (below n: {below})  -> {v2}")
    in2, in3 = 1.35 <= th[2] <= 1.75, 2.00 <= th[3] <= 2.45
    v3 = "HOLDS" if (in2 and in3) else ("SNAPS" if (in2 or in3) else "KILLED")
    print(f"  F3: Theta_B(2) in [1.35,1.75]: {in2};  Theta_B(3) in [2.00,2.45]: {in3}  -> {v3}")
    ratio = out[3][2] / out[1][2]
    v4 = "HOLDS" if ratio >= 1.2 else ("DRAGS" if ratio > 1.0 else "KILLED")
    print(f"  F4: R_soc,B(3)/R_soc,B(1) = {ratio:.4f}  -> {v4}")

    hr("F5. Exchange ratio kappa = b/alpha in world B at R = R*_B, own share 0.25 vs 1.0")
    def kappa(share, R, hfun, d=1e-5):
        r = share * R
        lh = lambda rr, RR: math.log(float(hfun(rr, RR, f)))
        alpha = (lh(r * math.exp(d), R) - lh(r * math.exp(-d), R)) / (2 * d)
        b = -(lh(r, R * math.exp(d)) - lh(r, R * math.exp(-d))) / (2 * d)
        return b / alpha, alpha, b
    kq, aq, bq = kappa(0.25, RB, hB)
    k1, a1, b1 = kappa(1.0, RB, hB)
    kAq, _, _ = kappa(0.25, RB, hA0)
    kA1, _, _ = kappa(1.0, RB, hA0)
    rel = abs(k1 - kq) / min(abs(k1), abs(kq))
    if rel < 0.05:
        v5 = "KILLED"
    elif rel > 0.20 and k1 > kq:
        v5 = "HOLDS"
    elif rel > 0.20:
        v5 = "SNAPS"
    else:
        v5 = "between 5% and 20%: not covered by the registered criteria"
    print(f"  B: share 0.25: kappa={kq:.5f} (alpha={aq:.5f}, b={bq:.5f});  share 1.0: kappa={k1:.5f} "
          f"(alpha={a1:.5f}, b={b1:.5f})")
    print(f"  A at the same R (separable control): kappa = {kAq:.6f} and {kA1:.6f}; eps(R) = {2 * RB:.6f}")
    print(f"  relative difference {100 * rel:.1f}%  -> F5 {v5}")

if __name__ == "__main__":
    SECT = sys.argv[1] if len(sys.argv) > 1 else "all"
    if SECT in ("all", "K"): run_K()
    if SECT in ("all", "F"): run_F()
    if SECT in ("all", "DP"): run_DP()
