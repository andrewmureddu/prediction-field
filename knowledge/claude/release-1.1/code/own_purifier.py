"""
Addendum I: light plus its own purifier.
Checks I0a–I0f and lines I1–I4 of predictions_gauss_i.md (sha256 476f4fb8..., frozen 2026-11-20 07:50 UTC).
python3 own_purifier.py   (needs gauss_core.py)

Modes: 0 Q, 1 S (-> S'), 2 E_F (-> F), 3 E_Fbar (-> Fbar), 4 R_F, 5 R_Fbar, 6 A (vacuum; after the purifier
splitter mode 4 is R_F^y, mode 6 is A').
order "last":  S meets E_Fbar (t1 = 1 - wFb), then E_F (t2 = eta/t1)      (D4's order)
order "first": S meets E_F (t1 = 1 - wF), then E_Fbar (t2 = eta/t1)
"""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from gauss_core import *

EPS, R0 = 0.05, 0.5


def build(eta, x, y, nb, r=R0, order="last"):
    wF = x * (1 - eta); wFb = (1 - x) * (1 - eta)
    V = np.eye(14)
    V[:4, :4] = tmsv(np.cosh(2 * r))
    for e, rr in ((2, 4), (3, 5)):
        ii = idx([e, rr]); V[np.ix_(ii, ii)] = tmsv(2 * nb + 1)
    first, second, wfirst = ((3, 2, wFb) if order == "last" else (2, 3, wF))
    t1 = 1 - wfirst
    M = bs(7, 1, first, t1); V = M @ V @ M.T
    M = bs(7, 1, second, eta / t1 if t1 > 0 else 1.0); V = M @ V @ M.T
    M = bs(7, 4, 6, y); V = M @ V @ M.T
    return V


def delta(eta, x, y, nb, r=R0, order="last"): return CMI(build(eta, x, y, nb, r, order), [0], [1], [2, 4])
def deltaR(eta, x, y, nb, r=R0): return CMI(build(eta, x, y, nb, r), [0], [1], [4])
def I0(eta, nb, r=R0): return I(build(eta, 0.0, 0.0, nb, r), [0], [1])


XS = np.linspace(0, 1, 101)


def m(eta, y, nb, order="last"):
    fn = lambda x: delta(eta, x, y, nb, order=order)
    vals = [fn(x) for x in XS]
    i = int(np.argmin(vals))
    res = minimize_scalar(fn, bounds=(XS[max(i - 1, 0)], XS[min(i + 1, 100)]), method="bounded", options={"xatol": 1e-10})
    return (res.fun, res.x) if res.fun < vals[i] else (vals[i], XS[i])


def eta_empty(nb): return brentq(lambda e: I0(e, nb) - EPS, 1e-4, 0.99, xtol=1e-12)


def eta_any(y, nb, order="last"):
    coarse = np.linspace(0.005, 0.95, 190)
    ok = np.array([m(e, y, nb, order)[0] <= EPS for e in coarse])
    interval = bool(ok[0] and np.all(np.diff(ok.astype(int)) <= 0))
    i = np.where(ok)[0].max()
    a, b = coarse[i], coarse[min(i + 1, len(coarse) - 1)]
    for _ in range(40):
        mid = (a + b) / 2
        if m(mid, y, nb, order)[0] <= EPS: a = mid
        else: b = mid
    return a, m(a, y, nb, order)[1], interval


rng = np.random.default_rng(11)
# ---------------------------------------------------------------- checks
hr("I0b / I0c light only (y = 0) and vacuum rows, eta = 0.03")
for nb in (0.0, 0.5):
    print(f"  nbar {nb}: " + "  ".join(f"x={x}: {delta(0.03, x, 0.0, nb):.4f}" for x in (0, 0.5, 1)))
wc = 0.0
for _ in range(50):
    eta, x, y = rng.uniform(0.01, 0.9), rng.uniform(0, 1), rng.uniform(0, 1)
    wc = max(wc, abs(delta(eta, x, y, 0.0) - delta(eta, x, 0.0, 0.0)))
print(f"  I0c nbar = 0, max |delta(y) - delta(0)| over 50 random points = {wc:.1e}   {'PASS' if wc < 1e-10 else 'FAIL'}")

hr("I0d duality  I(Q:S'|F R_F^y) = I(Q:S'|Fbar R_Fbar A')")
wd = 0.0
for _ in range(100):
    eta, x, y, nb, r = rng.uniform(0.01, 0.9), rng.uniform(0, 1), rng.uniform(0, 1), rng.uniform(0, 3), rng.uniform(0.1, 1.5)
    for order in ("last", "first"):
        V = build(eta, x, y, nb, r, order)
        wd = max(wd, abs(CMI(V, [0], [1], [2, 4]) - CMI(V, [0], [1], [3, 5, 6])))
print(f"  100 random points x 2 orders: worst {wd:.1e}   {'PASS' if wd < 1e-10 else 'FAIL'}")

hr("I0e purifier only, x = 1, y = 1 (K0b)")
v = deltaR(0.03, 1.0, 1.0, 0.5)
print(f"  deltaR = {v:.4f}  (all the light: {delta(0.03, 1.0, 0.0, 0.5):.4f}; addendum G 0.2142)   "
      f"{'PASS' if abs(v - 0.2142) < 5e-5 else 'FAIL'}")

hr("I0f order is irrelevant without purifiers (y = 0)")
wo = 0.0
for _ in range(100):
    eta, x, nb, r = rng.uniform(0.01, 0.9), rng.uniform(0, 1), rng.uniform(0, 3), rng.uniform(0.1, 1.5)
    wo = max(wo, abs(delta(eta, x, 0.0, nb, r, "last") - delta(eta, x, 0.0, nb, r, "first")))
print(f"  worst {wo:.1e}   {'PASS' if wo < 1e-10 else 'FAIL'}")

hr("I0a / I0b thresholds at y = 1 and y = 0 (order 'last')")
EE = {nb: eta_empty(nb) for nb in (0.5, 1.0, 2.0)}
EA1 = {}
for nb in (0.5, 1.0, 2.0):
    a1, s1, iv1 = eta_any(1.0, nb)
    a0, s0, iv0 = eta_any(0.0, nb)
    EA1[nb] = a1
    print(f"  nbar {nb}: eta*_empty {EE[nb]:.4f}   y=1: eta*_any {a1:.4f} (share {s1:.3f}, interval {iv1})   "
          f"y=0: ratio {a0 / EE[nb]:.4f} (interval {iv0})")
print("  (D4: 0.1732 / 0.274, 0.3012 / 0.313, 0.4795 / 0.347)")

# ---------------------------------------------------------------- I1
hr("I1 critical purifier share y_c: smallest y with m(1.01 eta*_empty, y) <= eps")
YS = np.linspace(0, 1, 21)
yc = {}
for nb in (0.5, 1.0, 2.0):
    e1 = 1.01 * EE[nb]
    prof = np.array([m(e1, y, nb)[0] for y in YS])
    ok = prof <= EPS
    if not ok.any():
        yc[nb] = np.nan; print(f"  nbar {nb}: no y <= 1 gives the 1% gain"); continue
    j = int(np.argmax(ok))
    lo, hi = YS[j - 1], YS[j]
    yy = brentq(lambda y: m(e1, y, nb)[0] - EPS, lo, hi, xtol=1e-6)
    yc[nb] = yy
    print(f"  nbar {nb}: y_c = {yy:.4f}  best share there {m(e1, yy, nb)[1]:.3f}   "
          f"(set of good y is an upper interval: {bool(np.all(np.diff(ok.astype(int)) >= 0))})")
    print("     m(1.01 eta*_empty, y) on y = 0..1 step 0.1: " + " ".join(f"{v:.4f}" for v in prof[::2]))
v = np.array(list(yc.values()))
p_band = bool(np.all((v >= 0.50) & (v <= 0.85))); p_spread = bool(np.nanmax(v) - np.nanmin(v) <= 0.15)
kill = bool(np.any(np.isnan(v)) or np.any(v < 0.35) or np.any(v > 0.95))
print(f"  band [0.50, 0.85]: {p_band}; spread {np.nanmax(v) - np.nanmin(v):.3f} <= 0.15: {p_spread}")
print(f"  I1: {'KILLED' if kill else ('HOLDS' if p_band and p_spread else 'SNAPS')}")

# ---------------------------------------------------------------- I2
hr("I2 m(eta, y) non-increasing in y")
worst_rel, any_inc = 0.0, False
for nb in (0.5, 1.0, 2.0):
    for eta in (0.03, EE[nb]):
        prof = np.array([m(eta, y, nb)[0] for y in YS])
        inc = np.diff(prof).max()
        span = prof[0] - prof[-1]
        if inc > 1e-9: any_inc = True; worst_rel = max(worst_rel, inc / span)
        print(f"  nbar {nb}, eta {eta:.4f}: m(0) {prof[0]:.4f}, m(0.5) {prof[10]:.4f}, m(1) {prof[-1]:.4f}; "
              f"largest increase {max(inc, 0):.2e}" + (f" at y = {YS[np.diff(prof).argmax()]:.2f}" if inc > 1e-9 else ""))
print(f"  I2: {'HOLDS' if not any_inc else ('SNAPS' if worst_rel < 0.1 else 'KILLED')}  (worst relative increase {worst_rel:.3f})")

# ---------------------------------------------------------------- I3
hr("I3 purifier share alone: deltaR >= I0, and non-decreasing in x and y")
G21 = np.linspace(0, 1, 21)
mina, worst_y, worst_x, npts = np.inf, 0.0, 0.0, 0
wa = wy = wx = None
for nb in (0.1, 0.5, 1.0, 2.0):
    for eta in (0.03, 0.1, 0.3):
        i0 = I0(eta, nb)
        T = np.array([[deltaR(eta, x, y, nb) for y in G21] for x in G21]) - i0
        npts += T.size
        if T.min() < mina: mina, wa = T.min(), (nb, eta, np.unravel_index(T.argmin(), T.shape))
        dy = -np.diff(T, axis=1).max(); dx = -np.diff(T, axis=0).max()
        if dy > worst_y: worst_y, wy = dy, (nb, eta)
        if dx > worst_x: worst_x, wx = dx, (nb, eta)
        print(f"  nbar {nb}, eta {eta}: I0 {i0:.4f}; deltaR - I0 at (x, y) = (0.5, 0.5) {T[10, 10]:+.4f}, (1, 1) {T[-1, -1]:+.4f}; "
              f"min {T.min():+.1e}")
pa = mina >= -1e-9; pb = worst_y <= 1e-9 and worst_x <= 1e-9
print(f"  {npts} points: min(deltaR - I0) = {mina:+.2e} at {wa};  largest decrease in y {worst_y:.1e} {wy}, in x {worst_x:.1e} {wx}")
print(f"  I3: {'KILLED' if not pa else ('HOLDS' if pb else 'SNAPS')}")

# ---------------------------------------------------------------- I4
hr("I4 order: F first vs F last, y = 1")
rel = []
for nb in (0.5, 1.0, 2.0):
    af, sf, ivf = eta_any(1.0, nb, "first")
    rel.append(af / EA1[nb] - 1)
    print(f"  nbar {nb}: F last {EA1[nb]:.4f}   F first {af:.4f} (share {sf:.3f}, interval {ivf})   relative {af / EA1[nb] - 1:+.3f}")
rel = np.array(rel)
print(f"  I4: {'HOLDS' if np.all(rel <= -0.05) else ('KILLED' if np.all(rel >= 0) else 'SNAPS')}")
