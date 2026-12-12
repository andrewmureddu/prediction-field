"""
Prediction field, Part VI, section 30: endogenous novelty and the self-quarantine of seizing.

Three players; each watches both others.  r[i][j] = rate at which i measures j  (a = 0).
  innovation of j      q_j = s_j * exp(-2 beta R_j),     R_j = sum_i r[i][j]
  harvest of i         H_i = sum_{j != i} 0.5 ln(1 + r[i][j] q_j)
  creative output of j s_j = s0 + S * H_j^2 / (H_j^2 + K^2)
The new assumption is the last line: a player's raw novelty is made from what it learns.
Quadratic onset = recombination: a new idea needs at least two learned pieces (Kauffman).
Steady states are fixed points of s -> F(s).  s = s0 (~0) is always one ("dark").
"""
import numpy as np
from scipy.optimize import minimize_scalar, brentq

BETA, K, S0 = 1.0, 0.05, 0.0

def harvests(r, s):
    R = r.sum(axis=0)
    q = s * np.exp(-2 * BETA * R)
    H = np.array([sum(0.5 * np.log1p(r[i, j] * q[j]) for j in range(3) if j != i) for i in range(3)])
    return H

def F(s, r, S):
    H = harvests(r, s)
    return S0 + S * H**2 / (H**2 + K**2)

def steady(r, S, s_init, iters=6000, gamma=0.25):
    """Relax ds/dt = F(s) - s (Euler, step gamma).  Same fixed points as s -> F(s);
    the damping makes basins of attraction those of the continuous-time flow."""
    s = np.array(s_init, float)
    for _ in range(iters):
        s_new = s + gamma * (F(s, r, S) - s)
        if np.max(np.abs(s_new - s)) < 1e-13: break
        s = s_new
    return s, harvests(r, s)

def profile(rates):
    """rates[i] = per-target rate of player i (applied to both its targets)."""
    r = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            if i != j: r[i, j] = rates[i]
    return r

def live(r, S):
    s, H = steady(r, S, [S] * 3)
    return s.min() > 1e-6, s, H

def bisect_S(r, lo=1e-3, hi=1e3):
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if live(r, mid)[0]: hi = mid
        else: lo = mid
    return hi

CONT, MYOP = 0.25, 0.5          # continuation rate (R_j = 1/(2 beta)) and static-dominant rate
profiles = {
    "all continuation (1/4,1/4,1/4)": [CONT] * 3,
    "one seizer       (1/2,1/4,1/4)": [MYOP, CONT, CONT],
    "two seizers      (1/2,1/2,1/4)": [MYOP, MYOP, CONT],
    "all myopic       (1/2,1/2,1/2)": [MYOP] * 3,
}
print("=" * 78)
print("1. Ignition threshold: minimum creative gain S for a live steady state")
print("=" * 78)
Sc = {}
for name, rates in profiles.items():
    Sc[name] = bisect_S(profile(rates))
    print(f"  {name}:  S_crit = {Sc[name]:.4f}")

print("\n" + "=" * 78)
print("2. Payoffs across gain S  (seizer = player 0 in the one-seizer profile)")
print("=" * 78)
print(f"{'S':>6} | {'continuation H each':>20} | {'seizer H':>9} {'others H':>9} {'state':>6} | seizing pays?")
for S in [1.10, 1.13, 1.16, 1.19, 1.25, 1.35, 1.5, 2.0, 3.0, 5.0]:
    okc, _, Hc = live(profile([CONT] * 3), S)
    oks, _, Hs = live(profile([MYOP, CONT, CONT]), S)
    print(f"{S:6.2f} | {Hc[0]:20.4f} | {Hs[0]:9.4f} {Hs[1]:9.4f} {'live' if oks else 'DARK':>6} | "
          f"{'yes' if Hs[0] > Hc[0] + 1e-12 else 'no'}")
# crossover gain above which a myopic seizer out-earns continuation
g = lambda S: live(profile([MYOP, CONT, CONT]), S)[2][0] - live(profile([CONT] * 3), S)[2][0]
Sx = brentq(g, 1.25, 1.5, xtol=1e-5)
print(f"  seizing pays only above S_x = {Sx:.4f}")

print("\n" + "=" * 78)
print("3. Farsighted harvester: best response of player 0 to (1/4, 1/4), own steady H")
print("=" * 78)
xs = np.linspace(0.0, 0.6, 601)
for S in [1.13, 1.16, 1.25, 1.5, 3.0, 10.0]:
    Hx = [live(profile([x, CONT, CONT]), S)[2][0] for x in xs]
    k = int(np.argmax(Hx))
    alive = [x for x, h in zip(xs, Hx) if h > 1e-9]
    print(f"  S={S:5.2f}  farsighted rate = {xs[k]:.3f}  own H = {Hx[k]:.4f}  "
          f"(myopic 0.5 -> {live(profile([MYOP, CONT, CONT]), S)[2][0]:.4f};  field live for rate {'<= %.3f' % max(alive) if max(alive) < xs[-1] - 1e-9 else '>= %.1f (whole grid)' % xs[-1]})")

print("\n" + "=" * 78)
print("4. Hysteresis: a seizer darkens the field, then withdraws")
print("=" * 78)
S = 1.16
r_c, r_s = profile([CONT] * 3), profile([MYOP, CONT, CONT])
s_live, H_live = steady(r_c, S, [S] * 3)
s_after_seize, _ = steady(r_s, S, s_live)
s_after_withdraw, _ = steady(r_c, S, s_after_seize)
print(f"  S={S}: continuation live state         s = {s_live.round(4)}  H = {H_live.round(4)}")
print(f"         one player seizes                 s = {s_after_seize.round(6)}")
print(f"         seizer returns to 1/4             s = {s_after_withdraw.round(6)}  (stays dark)")
def min_seed(k, cap=50.0):
    lo, hi = 1e-6, cap
    if steady(r_c, S, [cap] * k + [0.0] * (3 - k))[0].min() <= 1e-6: return None
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        if steady(r_c, S, [mid] * k + [0.0] * (3 - k))[0].min() > 1e-6: hi = mid
        else: lo = mid
    return hi
for k in (3, 2, 1):
    m = min_seed(k)
    print(f"  relight by seeding {k} of 3 players: " +
          (f"minimum seed = {m:.4f}  ({m / s_live[0]:.0%} of live output)" if m else "impossible (any seed)"))
print("\n" + "=" * 78)
print("5. Robustness: S_crit ordering for other K and onset exponents")
print("=" * 78)
for Kv in [0.02, 0.05, 0.1]:
    for nexp in [1, 2, 3]:
        K = Kv
        def F(s, r, S, n=nexp):
            H = harvests(r, s)
            return S0 + S * H**n / (H**n + K**n)
        a = bisect_S(profile([CONT] * 3)); b = bisect_S(profile([MYOP, CONT, CONT]))
        c = bisect_S(profile([MYOP] * 3))
        print(f"  K={Kv:4.2f} exponent={nexp}:  S_crit cont={a:.4f}  one seizer={b:.4f}  all myopic={c:.4f}")
