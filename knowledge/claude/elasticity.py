"""
Part XIV: Elasticity.  E1 (Theorem 2') and E2 (general ignition law).
Registered predictions: predictions_xiv.md (sha256 d0e7887c...).
python3 elasticity.py      (about a minute)
"""
import math, sys
import numpy as np
from scipy.optimize import minimize_scalar, brentq

# ---------- back-action forms --------------------------------------------------
FORMS = {
    "EXP":   (lambda R: np.exp(-2 * R),        lambda k: k / 2),
    "GAU":   (lambda R: np.exp(-R ** 2),       lambda k: np.sqrt(k / 2)),
    "POW5":  (lambda R: (1 + R) ** -5.0,       lambda k: k / (5 - k) if k < 5 else np.nan),
    "POW10": (lambda R: (1 + R) ** -10.0,      lambda k: k / (10 - k) if k < 10 else np.nan),
}

# ---------- E1: Kalman harvest, Theorem 2' --------------------------------------
def u_of_s(s, a):
    """Section 28.1 closed form: u = r*Pi given s = r*q."""
    return 0.5 * ((s - 1 + a * a) + np.sqrt((1 - a * a - s) ** 2 + 4 * s))

def harvest(r_own, R_tot, f, a):
    return 0.5 * np.log1p(u_of_s(r_own * f(R_tot), a))

def best_response(r_others_total, f, a, hi=1e4):
    """Numerically maximise own Kalman harvest over own rate (log-scale bounded search)."""
    obj = lambda lx: -harvest(np.exp(lx), np.exp(lx) + r_others_total, f, a)
    res = minimize_scalar(obj, bounds=(np.log(1e-6), np.log(hi)), method="bounded",
                          options={"xatol": 1e-12})
    return np.exp(res.x)

def social_R(n, f, a):
    obj = lambda lR: -n * harvest(np.exp(lR) / n, np.exp(lR), f, a)
    res = minimize_scalar(obj, bounds=(np.log(1e-6), np.log(1e3)), method="bounded",
                          options={"xatol": 1e-12})
    return np.exp(res.x)

def nash_R(n, f, a):
    """Symmetric Nash: root of br((n-1) r) - r = 0."""
    h = lambda lr: np.log(best_response((n - 1) * np.exp(lr), f, a)) - lr
    grid = np.linspace(np.log(1e-3), np.log(1e3), 241)
    vals = [h(x) for x in grid]
    for x0, x1, v0, v1 in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if v0 > 0 and v1 <= 0:
            return n * np.exp(brentq(h, x0, x1, xtol=1e-12)), True
    return np.nan, False

def no_nash_grid(n, f, a):
    grid = np.logspace(-3, 3, 61)
    return all(best_response((n - 1) * r, f, a, hi=1e7) > r for r in grid)

def run_E1():
    print("=" * 80)
    print("E1. Theorem 2': Theta(n) = eps^-1(n) / eps^-1(1), Kalman harvest, a in {0, 0.9}")
    print("=" * 80)
    E1 = {"EXP": [2, 3, 5], "GAU": [2, 3, 5], "POW5": [2, 3, 4]}
    worst1, worst2 = 0.0, 0.0
    print(f"{'form':5} {'n':>2} {'a':>4} | {'R_soc':>8} {'pred':>8} | {'R_nash':>8} {'pred':>8} | {'Theta':>8} {'pred':>8} {'err%':>7}")
    for name, ns in E1.items():
        f, einv = FORMS[name]
        for n in ns:
            for a in (0.0, 0.9):
                Rs, Rn = social_R(n, f, a), nash_R(n, f, a)[0]
                th, thp = Rn / Rs, einv(n) / einv(1)
                e = 100 * (th / thp - 1)
                worst1 = max(worst1, abs(e))
                worst2 = max(worst2, abs(Rs / einv(1) - 1) * 100, abs(Rn / einv(n) - 1) * 100)
                print(f"{name:5} {n:2d} {a:4.1f} | {Rs:8.5f} {einv(1):8.5f} | {Rn:8.5f} {einv(n):8.5f} | "
                      f"{th:8.4f} {thp:8.4f} {e:+7.3f}")
    print(f"  E1.1 worst Theta error {worst1:.4f}%   E1.2 worst rate error {worst2:.4f}%")
    for n in (5, 6):
        for a in (0.0, 0.9):
            ok = no_nash_grid(n, FORMS["POW5"][0], a)
            print(f"  E1.3 POW5 n={n} a={a}: br(r) > r on whole grid: {ok}")


# ---------- E2: ignition law, general f, two-type reduced solver -----------------
K, GAM = 0.05, 0.25

def two_type_steady(N, r_s, r_c, f, S, s_init, iters=200000):
    """Player 0 at rate r_s on every target; players 1..N-1 at r_c (symmetric among themselves).
    s = (s_0, s_c).  Exact reduction of the N-player section 30 field when capped players stay symmetric.
    Plain floats for speed; stops when converged or when both s fall below 1e-9 (dark)."""
    s0, sc = float(s_init[0]), float(s_init[1])
    f0 = float(f((N - 1) * r_c))            # back-action on player 0
    fc = float(f((N - 2) * r_c + r_s))      # back-action on a capped player
    K2 = K * K
    for _ in range(iters):
        q0, qc = s0 * f0, sc * fc
        H0 = (N - 1) * 0.5 * math.log1p(r_s * qc)
        Hc = 0.5 * math.log1p(r_c * q0) + (N - 2) * 0.5 * math.log1p(r_c * qc)
        n0 = s0 + GAM * (S * H0 * H0 / (H0 * H0 + K2) - s0)
        nc = sc + GAM * (S * Hc * Hc / (Hc * Hc + K2) - sc)
        if max(abs(n0 - s0), abs(nc - sc)) < 1e-13 * max(1.0, S):
            s0, sc = n0, nc
            break
        s0, sc = n0, nc
        if s0 < 1e-9 and sc < 1e-9:
            break
    return np.array([s0, sc])

def S_crit(N, r_s, r_c, f, lo=1e-3, hi=1e5):
    live = lambda S: two_type_steady(N, r_s, r_c, f, S, [S, S]).min() > 1e-6
    for _ in range(45):
        mid = np.sqrt(lo * hi)
        if live(mid): hi = mid
        else: lo = mid
    return hi

def run_E21():
    print("\n" + "=" * 80)
    print("E2.1 S_crit(myopic Nash) / S_crit(cap) = g(eps^-1(1)) / g(eps^-1(N-1))")
    print("=" * 80)
    worst = 0.0
    for name in ("EXP", "GAU", "POW5"):
        f, einv = FORMS[name]
        g = lambda R: R * f(R)
        for N in (3, 4, 5):
            rc, rm = einv(1) / (N - 1), einv(N - 1) / (N - 1)
            a_, b_ = S_crit(N, rc, rc, f), S_crit(N, rm, rm, f)
            pred = g(einv(1)) / g(einv(N - 1))
            e = 100 * (b_ / a_ / pred - 1)
            worst = max(worst, abs(e))
            print(f"  {name:5} N={N}: S_cap={a_:9.4f}  S_myopic={b_:9.4f}  ratio={b_ / a_:8.4f}  pred={pred:8.4f}  err={e:+.3f}%")
    print(f"  E2.1 worst error {worst:.4f}%")

    print("\nE2.3 reproduction: EXP, N = 3, one seizer at 1/2, others 1/4")
    f = FORMS["EXP"][0]
    print(f"  S_cap = {S_crit(3, 0.25, 0.25, f):.4f} (section 30: 1.1146)   "
          f"S_one_seizer = {S_crit(3, 0.5, 0.25, f):.4f} (section 30: 1.1903)")

def run_E22():
    print("\n" + "=" * 80)
    print("E2.2 one static-best-response seizer among N-1 capped players")
    print("=" * 80)
    pred22 = {"EXP": 2.718, "GAU": 2.246, "POW5": 3.052, "POW10": 2.868}
    for N in (3, 10, 40, 200, 2000):
        row = []
        for name in ("EXP", "GAU", "POW5", "POW10"):
            f, einv = FORMS[name]
            rc = einv(1) / (N - 1)
            Rm = (N - 2) * rc
            rs = minimize_scalar(lambda x: -x * f(x + Rm), bounds=(0, 20), method="bounded",
                                 options={"xatol": 1e-12}).x
            ratio = S_crit(N, rs, rc, f) / S_crit(N, rc, rc, f)
            row.append(f"{name} r_s={rs:.4f} ratio={ratio:.4f}" +
                       (f" (pred {pred22[name]}, err {100 * (ratio / pred22[name] - 1):+.2f}%)" if N == 2000 else ""))
        print(f"  N={N:5d}: " + " | ".join(row))

SECT = sys.argv[1] if len(sys.argv) > 1 else "all"
if SECT in ("all", "E1"): run_E1()
if SECT in ("all", "E21"): run_E21()
if SECT in ("all", "E22"): run_E22()
