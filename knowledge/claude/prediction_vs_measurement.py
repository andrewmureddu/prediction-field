"""
Prediction field, Part V: spend the budget on prediction, not measurement.

Teammate j's state:  x_{t+1} = a x_t + d_t
  d_t = l_t + n_t          (move = lawful improvisation + irreducible novelty)
  Var(d) = V(R) = sigma^2 exp(-2 beta R)   (strategic back-action: watched players play safe)
  lawful fraction rho of V is learnable by a good enough model.

Partner i has budget B, split between
  measurement precision r  (sees y = x + noise, Var 1/r)   -> causes back-action
  model investment m       (captures fraction phi(m) = 1 - exp(-m) of the lawful part)
                            -> no back-action
  cost: r + c*m = B

i must act tau steps ahead of its latest verified data (latency).
Unanticipated drive per step:  Q = V(R) * (1 - rho*phi)
Kalman prior Pi: Pi = a^2 Pi/(1+r Pi) + Q ;  posterior P = Pi/(1+r Pi)
Error at latency tau: P_tau = a^{2 tau} P + Q (1 - a^{2 tau})/(1 - a^2)
Coordinated play  W = V/(1-a^2) - P_tau  (variance of teammate's play you were already there for)
Liveness L = V(R)/sigma^2 (fraction of teammate's creative play that survives being watched)
"""
import numpy as np
from scipy.optimize import brentq

SIG2, BETA, A, RHO, C = 1.0, 1.0, 0.9, 0.8, 1.0

def V(R): return SIG2 * np.exp(-2 * BETA * R)
def phi(m): return 1 - np.exp(-m)

def prior(a, Q, r):
    if Q <= 0: return 0.0
    if r <= 0: return Q / (1 - a * a)
    f = lambda P: a * a * P / (1 + r * P) + Q - P
    return brentq(f, 1e-300, Q / (1 - a * a) + 10)

def outcome(r, m, tau, R_other=0.0, drift=None, a=A, rho=RHO):
    R = r + R_other
    ph = phi(m)
    if drift is not None:                 # model stays calibrated only via verified data
        ph *= r / (r + drift) if r > 0 else 0.0
    Vr = V(R)
    Q = Vr * (1 - rho * ph)
    Pi = prior(a, Q, r)
    P = Pi / (1 + r * Pi) if r > 0 else Pi
    Pt = a ** (2 * tau) * P + Q * (1 - a ** (2 * tau)) / (1 - a * a)
    W = Vr / (1 - a * a) - Pt
    H = 0.5 * np.log1p(r * Pi)            # bits (nats) each verification has to carry
    return dict(W=W, L=Vr / SIG2, H=H, err=Pt / (Vr / (1 - a * a)) if Vr > 0 else 1.0)

def best_split(B, tau, **kw):
    ss = np.linspace(0, 1, 2001)
    Ws = [outcome(s * B, (1 - s) * B / C, tau, **kw)["W"] for s in ss]
    k = int(np.argmax(Ws))
    return ss[k], outcome(ss[k] * B, (1 - ss[k]) * B / C, tau, **kw)

B = 2.0
print("=" * 78)
print(f"1. One partner, budget B={B}: all-measurement vs all-prediction vs optimal")
print("   W = coordinated play, L = teammate liveness, err = fraction of play missed")
print("=" * 78)
print(f"{'tau':>4} | {'all-measure W   L    err':>26} | {'all-predict W   L    err':>26} | {'best s  W':>10}")
for tau in [1, 5, 20, 100]:
    M = outcome(B, 0, tau); Pr = outcome(0, B / C, tau)
    s, Bo = best_split(B, tau)
    print(f"{tau:4d} | {M['W']:8.3f} {M['L']:6.3f} {M['err']:6.3f}     |"
          f" {Pr['W']:8.3f} {Pr['L']:6.3f} {Pr['err']:6.3f}     | {s:5.3f} {Bo['W']:6.3f}")

print("\nOptimal measurement share across budgets (tau = 5):")
for Bb in [0.25, 0.5, 1, 2, 4, 8]:
    s, o = best_split(Bb, 5)
    print(f"  B={Bb:5.2f}  measure share={s:5.3f}  r={s*Bb:5.3f}  W={o['W']:.3f}  L={o['L']:.3f}")

print("\n" + "=" * 78)
print("2. Trust needs an audit: lawful structure drifts, model stays calibrated")
print("   only through verified data  (phi_eff = phi(m) * r/(r+delta))")
print("=" * 78)
for delta in [0.0, 0.01, 0.05, 0.2]:
    row = []
    for tau in [1, 5, 20, 100]:
        s, o = best_split(B, tau, drift=(delta if delta > 0 else None))
        row.append(f"tau={tau:3d}: r*={s*B:5.3f} W={o['W']:.3f} H={o['H']:.3f}")
    print(f"  delta={delta:4.2f}  " + " | ".join(row))

print("\n" + "=" * 78)
print("3. Team of three: each player watches both teammates (budget B per player)")
print("   Back-action on each player = sum of both teammates' measurement rates")
print("=" * 78)
def team(s, B=2.0, tau=5, drift=0.05):
    per = B / 2                           # budget per teammate watched
    r, m = s * per, (1 - s) * per / C
    o = outcome(r, m, tau, R_other=r, drift=drift)   # the other watcher adds r
    return 6 * o["W"], o["L"]
for s in [1.0, 0.5, 0.25, 0.1, 0.05]:
    Wt, L = team(s)
    print(f"  measurement share {s:4.2f}: team coordinated play={Wt:6.3f}  each player's liveness={L:.3f}")
ss = np.linspace(0.001, 1, 1000)
k = int(np.argmax([team(s)[0] for s in ss]))
print(f"  best share {ss[k]:.3f}: team W={team(ss[k])[0]:.3f}  liveness={team(ss[k])[1]:.3f}")

print("\n" + "=" * 78)
print("4. Monte Carlo check (a=0.9, r=0.3, m=1.7, tau=5)")
print("=" * 78)
rng = np.random.default_rng(2)
r, m, tau, T = 0.3, 1.7, 5, 300_000
Vr = V(r); ph = phi(m)
l = rng.normal(0, np.sqrt(RHO * Vr), T)            # lawful part
n = rng.normal(0, np.sqrt((1 - RHO) * Vr), T)      # irreducible novelty
# the model knows l only partially: known = sqrt(ph)-correlated estimate of l
lk = ph * l + rng.normal(0, np.sqrt(RHO * Vr * ph * (1 - ph)), T)  # E[l|model], var = rho V ph
x = np.zeros(T)
for t in range(1, T): x[t] = A * x[t-1] + l[t-1] + n[t-1]
y = x + rng.normal(0, np.sqrt(1 / r), T)
Q = Vr * (1 - RHO * ph)
mhat, P = 0.0, Q / (1 - A * A); errs = []
for t in range(1, T - tau):
    mp = A * mhat + lk[t-1]; Pp = A * A * P + Q
    K = Pp * r / (1 + Pp * r); mhat = mp + K * (y[t] - mp); P = (1 - K) * Pp
    if t > 2000:
        f = mhat
        for k_ in range(tau): f = A * f + lk[t + k_]
        errs.append(x[t + tau] - f)
pred = outcome(r, m, tau)
Vx = Vr / (1 - A * A)
print(f"  closed-form error at latency 5: {Vx - pred['W']:.5f}   simulated: {np.var(errs):.5f}")
