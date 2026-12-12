"""
Prediction field: numerical checks for Part IV.

Model: player j's state is a scalar AR(1) process
    x_{t+1} = a x_t + w_t,   w_t ~ N(0, q)
Observer i sees y = x + v, v ~ N(0, 1/r)   (r = measurement precision per step).
Back-action (the axiom h_eff = h - beta*R, in entropy units) gives
    q(R) = sigma^2 * exp(-2 beta R),   R = total measurement rate on j.

Harvest (information i gains per step) = 0.5*ln(1 + r*Pi), where Pi is the
steady-state prior (predictive) variance of the Kalman filter.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

SIG2, BETA = 1.0, 1.0

def q_exp(R):   return SIG2 * np.exp(-2 * BETA * R)
def q_rat(R):   return SIG2 / (1 + BETA * R)
def q_none(R):  return SIG2

def prior_var(a, q, r):
    """Steady-state Kalman prior variance: Pi = a^2 Pi/(1+r Pi) + q."""
    if q <= 0: return 0.0
    f = lambda P: a * a * P / (1 + r * P) + q - P
    return brentq(f, 1e-300, q / max(1e-12, 1 - a * a) + 10)

def harvest(r, a=0.0, qfun=q_exp, R_other=0.0):
    Pi = prior_var(a, qfun(r + R_other), r)
    return 0.5 * np.log1p(r * Pi)

def argmax_r(fun, hi=20.0):
    res = minimize_scalar(lambda r: -fun(r), bounds=(1e-6, hi), method="bounded")
    return res.x, -res.fun

print("=" * 64)
print("1. Leader restraint: harvest-optimal measurement rate")
print("=" * 64)
for name, qf in [("none", q_none), ("rational 1/(1+bR)", q_rat), ("exponential (axiom)", q_exp)]:
    rs = [0.1, 0.5, 1, 2, 5, 10, 50]
    hs = [harvest(r, 0.0, qf) for r in rs]
    print(f"{name:22s}", " ".join(f"{h:6.3f}" for h in hs))
print("   (r =", [0.1, 0.5, 1, 2, 5, 10, 50], ")")
print("\nExponential back-action, a != 0:  r* and harvest at r*")
for a in [0.0, 0.3, 0.6, 0.9, 0.99]:
    r_star, h_star = argmax_r(lambda r: harvest(r, a))
    print(f"  a={a:4.2f}   r*={r_star:6.4f}   H*={h_star:6.4f} nats   (1/2beta = {1/(2*BETA):.3f})")

print("\n" + "=" * 64)
print("2. Zeno commons: n observers of one target (a = 0)")
print("=" * 64)
for n in [1, 2, 3, 5, 10]:
    # Nash: each maximises r_i*q(R); best response independent of others -> 1/(2 beta)
    r_nash = 1 / (2 * BETA)
    R_nash = n * r_nash
    W_nash = n * 0.5 * np.log1p(r_nash * q_exp(R_nash))
    # symmetric social optimum
    Rs, Ws = argmax_r(lambda R: n * 0.5 * np.log1p((R / n) * q_exp(R)), hi=50)
    # verify Nash numerically: best response to others at Nash
    br, _ = argmax_r(lambda r: harvest(r, 0.0, q_exp, R_other=(n - 1) * r_nash))
    print(f"  n={n:2d}  Nash R={R_nash:5.2f} (BR check {br:.3f})  welfare={W_nash:.4f}"
          f" | social R={Rs:5.3f} welfare={Ws:.4f}  over-measure x{R_nash/Rs:4.2f}")

print("\n" + "=" * 64)
print("3. Verification delay: coupling vs latency tau (r = 1/(2beta))")
print("=" * 64)
for a in [0.5, 0.9, 0.99]:
    r = 1 / (2 * BETA); q = q_exp(r)
    Pi = prior_var(a, q, r); P = Pi / (1 + r * Pi)
    V = q / (1 - a * a)
    out = []
    for tau in [0, 1, 2, 5, 10, 20, 50, 100, 200]:
        Pt = a ** (2 * tau) * P + q * (1 - a ** (2 * tau)) / (1 - a * a)
        out.append(0.5 * np.log(V / Pt))
    lyap = 1 / (-np.log(a))
    print(f"  a={a:4.2f} corr.time={lyap:7.1f}  I(tau)=", " ".join(f"{x:.3g}" for x in out))
print("   tau = [0,1,2,5,10,20,50,100,200].  Gap about the NEXT step at tau=0 is q>0:")
print("   delay alone never crystallises; only rate + back-action does.")

print("\n" + "=" * 64)
print("4. Monte Carlo check of the closed-form harvest (a=0.9, r=0.5)")
print("=" * 64)
rng = np.random.default_rng(0)
a, r = 0.9, 0.5; q = q_exp(r); T = 400_000
x = np.zeros(T); w = rng.normal(0, np.sqrt(q), T)
for t in range(1, T): x[t] = a * x[t-1] + w[t]
y = x + rng.normal(0, np.sqrt(1 / r), T)
m, P = 0.0, q / (1 - a * a); pri = []; errs = []
for t in range(T):
    m_pr, P_pr = a * m, a * a * P + q
    pri.append(P_pr); errs.append(x[t] - m_pr)
    K = P_pr * r / (1 + P_pr * r)
    m = m_pr + K * (y[t] - m_pr); P = (1 - K) * P_pr
emp = np.var(errs[1000:])
print(f"  closed-form Pi={prior_var(a,q,r):.5f}  empirical pred. error var={emp:.5f}")

print("\n" + "=" * 64)
print("5. De Sitter bound on total releases (Landauer at Gibbons-Hawking T)")
print("=" * 64)
c, G, hbar, kB = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 1.380649e-23
Mpc = 3.0857e22
H0 = 67.4e3 / Mpc; OmL = 0.685
H = H0 * np.sqrt(OmL)
R_dS = c / H
lp2 = hbar * G / c**3
T_dS = hbar * H / (2 * np.pi * kB)
E = c**5 / (2 * G * H)
N_bits = E / (kB * T_dS * np.log(2))
S_bits = np.pi * R_dS**2 / lp2 / np.log(2)
print(f"  H_inf={H:.3e} 1/s  R_dS={R_dS:.3e} m  T_dS={T_dS:.2e} K")
print(f"  horizon energy E={E:.3e} J")
print(f"  max erasures N = E/(kT ln2) = {N_bits:.3e}")
print(f"  de Sitter entropy in bits    = {S_bits:.3e}   ratio {N_bits/S_bits:.3f}")


# ---------------- second batch ----------------
"""
Prediction field, Part IV, second batch.

6. Quantum derivation of restraint (no back-action axiom assumed).
   Target: qubit, H = (Omega/2) sigma_x.  Observer: continuous sigma_z measurement,
   L = sqrt(g) sigma_z  (dephasing rate 2g), record dY = 2 sqrt(g) <sz> dt + dW.
   Harvest (Duncan / I-MMSE form):  Hv = (k/2) E[1 - <sz>_c^2],  k = 4g.
   Gap:                               G  = E[1 - <sz>_c^2]  (unpredictability of next outcome)
   Integrator: exact measurement update + exact rotation (operator splitting), pure states.

7. Mixed populations in the Zeno commons: m continuation players (maximise total
   harvest) and n-m harvesters (maximise own harvest), exponential back-action, a=0.
"""
import numpy as np
from scipy.optimize import minimize_scalar

rng = np.random.default_rng(1)

def qubit_harvest(g, Omega=1.0, ntraj=800, T=None):
    if T is None:
        T = 40.0 if g < 1 else 12.0
    dt = min(2e-3, 0.02 / g)
    nsteps = int(T / dt); burn = nsteps // 3
    psi = np.zeros((ntraj, 2), complex); psi[:, 0] = 1.0
    c, s = np.cos(Omega * dt / 2), np.sin(Omega * dt / 2)
    acc_gap, cnt = 0.0, 0
    for n in range(nsteps):
        p0 = np.abs(psi[:, 0])**2; p1 = np.abs(psi[:, 1])**2
        z = p0 - p1
        dY = 2 * np.sqrt(g) * z * dt + rng.normal(0, np.sqrt(dt), ntraj)
        # exact Gaussian measurement Kraus for sigma_z (up to normalisation)
        psi[:, 0] *= np.exp(np.sqrt(g) * dY)
        psi[:, 1] *= np.exp(-np.sqrt(g) * dY)
        # exact rotation exp(-i Omega dt sigma_x / 2)
        a0, a1 = psi[:, 0].copy(), psi[:, 1].copy()
        psi[:, 0] = c * a0 - 1j * s * a1
        psi[:, 1] = -1j * s * a0 + c * a1
        psi /= np.linalg.norm(psi, axis=1)[:, None]
        if n >= burn and n % 5 == 0:
            z = np.abs(psi[:, 0])**2 - np.abs(psi[:, 1])**2
            acc_gap += np.mean(1 - z * z); cnt += 1
    G = acc_gap / cnt
    return G, 2 * g * G   # (k/2) G with k = 4g

print("=" * 70)
print("6. Qubit under continuous measurement: harvest vs measurement strength")
print("=" * 70)
print(f"{'g/Omega':>8} {'gap G':>9} {'harvest':>9} {'Zeno pred Omega^2/2g':>22}")
res = []
for g in [0.03, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 2.0, 5.0, 15.0, 40.0]:
    G, Hv = qubit_harvest(g)
    res.append((g, G, Hv))
    print(f"{g:8.2f} {G:9.4f} {Hv:9.4f} {1/(2*g):22.4f}")
gbest = max(res, key=lambda t: t[2])
print(f"  interior optimum near g* = {gbest[0]} Omega (harvest {gbest[2]:.3f} Omega)")

print("\n" + "=" * 70)
print("7. Mixed populations (n = 3): continuation players vs harvesters")
print("=" * 70)
BETA = 1.0
q = lambda R: np.exp(-2 * BETA * R)
def own(ri, R): return 0.5 * np.log1p(ri * q(R))

def equilibrium(n, m, iters=200):
    r = np.full(n, 0.3)
    for _ in range(iters):
        for i in range(n):
            others = r.sum() - r[i]
            if i < m:   # continuation player: maximise total harvest
                f = lambda x: -sum(own(x if j == i else r[j], others + x) for j in range(n))
            else:       # harvester: maximise own
                f = lambda x: -own(x, others + x)
            r[i] = minimize_scalar(f, bounds=(0, 5), method="bounded").x
    R = r.sum()
    W = sum(own(r[j], R) for j in range(n))
    return r, R, W

for m in range(4):
    r, R, W = equilibrium(3, m)
    print(f"  m={m} continuation: rates={np.round(r,3)}  R={R:.3f}  "
          f"Theta=R/R*={R/0.5:.2f}  welfare={W:.4f}  target innovation q={q(R):.3f}")
