"""
Prediction field, Part V, second batch: reflexivity.

Question: if a target can tell it is being modeled, prediction acquires a
back-action of its own.  What happens when every player instead assumes, as a
baseline, "I am being predicted and observed by the systems around me"?

Same model as prediction_vs_measurement.py (team of three, each player watches
both teammates, budget B per player, latency tau, drift delta).  The target's
response to being modeled changes how learnable its lawful play is:

  naive       : ignores modeling                rho_eff = rho
  reactive    : hides in proportion to the      rho_eff = rho * (1 - lam * phi(m_seen))
                modeling it detects             (m_seen = the watchers' model investment)
  baseline-   : assumes it is always modeled,   rho_eff = rho * (1 - lam)
  guarded       hides by a fixed amount
  baseline-   : assumes it is always modeled,   phi(m) = 1 - exp(-(1+lam) m)
  legible       makes its lawful play easier    (cheaper to model; novelty untouched)
                to model

Two equilibrium notions for the reactive case:
  myopic   : each watcher ignores the effect of its own m on the target
  strategic: each watcher accounts for it (the reflexive arms race)
"""
import numpy as np
from scipy.optimize import brentq

SIG2, BETA, A, RHO, C = 1.0, 1.0, 0.9, 0.8, 1.0
B, TAU, DELTA, LAM = 2.0, 5, 0.05, 0.5

def V(R): return SIG2 * np.exp(-2 * BETA * R)

def prior(a, Q, r):
    if Q <= 0: return 0.0
    if r <= 0: return Q / (1 - a * a)
    f = lambda P: a * a * P / (1 + r * P) + Q - P
    return brentq(f, 1e-300, Q / (1 - a * a) + 10)

def watch(r, m, R, rho_eff, eff=1.0, a=A, tau=TAU, delta=DELTA):
    """One watcher's coordinated play W on one target."""
    ph = (1 - np.exp(-eff * m)) * (r / (r + delta) if r > 0 else 0.0)
    Vr = V(R)
    Q = Vr * (1 - rho_eff * ph)
    Pi = prior(a, Q, r)
    P = Pi / (1 + r * Pi) if r > 0 else Pi
    Pt = a ** (2 * tau) * P + Q * (1 - a ** (2 * tau)) / (1 - a * a)
    return Vr / (1 - a * a) - Pt

def team(s, mode, m_seen=None):
    """Team of three, symmetric share s spent on measurement."""
    per = B / 2
    r, m = s * per, (1 - s) * per / C
    R = 2 * r                               # two watchers per target
    if m_seen is None: m_seen = m
    eff = 1.0
    if mode == "naive":      rho_eff = RHO
    elif mode == "reactive": rho_eff = RHO * (1 - LAM * (1 - np.exp(-m_seen)))
    elif mode == "guarded":  rho_eff = RHO * (1 - LAM)
    elif mode == "legible":  rho_eff = RHO; eff = 1 + LAM
    W = watch(r, m, R, rho_eff, eff)
    novelty = V(R) * (1 - rho_eff)          # creative play no model can anticipate
    return 6 * W, V(R), novelty, rho_eff

ss = np.linspace(0.001, 1, 1000)

def optimum(mode):
    vals = [team(s, mode)[0] for s in ss]
    k = int(np.argmax(vals))
    return ss[k], team(ss[k], mode)

def myopic_reactive(iters=60):
    """Watchers optimise treating the target's hiding level as fixed, then the
    target re-reacts to the m it sees.  Iterate to a fixed point."""
    s = 0.073
    for _ in range(iters):
        m_seen = (1 - s) * (B / 2) / C
        vals = [team(x, "reactive", m_seen=m_seen)[0] for x in ss]
        s_new = ss[int(np.argmax(vals))]
        if abs(s_new - s) < 1e-9: break
        s = s_new
    return s, team(s, "reactive")

print("=" * 78)
print(f"Team of three, B={B}, tau={TAU}, drift={DELTA}, response strength lam={LAM}")
print("=" * 78)
print(f"{'mode':<24}{'meas. share':>12}{'team W':>9}{'liveness':>10}{'novelty':>9}{'rho_eff':>9}")
rows = {}
for mode, label in [("naive", "naive"), ("reactive", "reactive (strategic)"),
                    ("guarded", "baseline, guarded"), ("legible", "baseline, legible")]:
    s, (W, L, N, re) = optimum(mode)
    rows[mode] = (s, W)
    print(f"{label:<24}{s:12.3f}{W:9.3f}{L:10.3f}{N:9.3f}{re:9.3f}")
s, (W, L, N, re) = myopic_reactive()
print(f"{'reactive (myopic)':<24}{s:12.3f}{W:9.3f}{L:10.3f}{N:9.3f}{re:9.3f}")

print("\nSensitivity of the optimal measurement share to response strength lam:")
print(f"{'lam':>5}{'reactive':>11}{'guarded':>10}{'legible':>10}")
for lam in [0.0, 0.25, 0.5, 0.75, 0.9]:
    LAM = lam
    print(f"{lam:5.2f}{optimum('reactive')[0]:11.3f}{optimum('guarded')[0]:10.3f}{optimum('legible')[0]:10.3f}")
LAM = 0.5

print("\nAll-measurement team for reference:", f"W={team(1.0,'naive')[0]:.3f}")

print("\n" + "=" * 78)
print("Recursion depth: does knowing whether you are actually modeled change play?")
print("=" * 78)
# Level-k: a level-0 target ignores modeling; level-1 reacts to modeling it detects;
# a baseline target behaves identically whatever the actual m is.
for mode in ["reactive", "guarded", "legible"]:
    lo = team(0.073, mode, m_seen=0.0)[3]
    hi = team(0.073, mode, m_seen=(1 - 0.073) * B / 2)[3]
    print(f"  {mode:<9}: rho_eff if unmodeled = {lo:.3f}, if modeled = {hi:.3f}"
          f"  -> information in 'am I modeled?' {'none' if abs(hi-lo)<1e-12 else 'positive'}")
