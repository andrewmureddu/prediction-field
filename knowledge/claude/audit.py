"""Audit of Parts IV-V claims (Gaussian observer, a, r, q)."""
import numpy as np
from scipy.optimize import brentq

def prior(a, q, r):
    f = lambda P: a*a*P/(1+r*P) + q - P
    return brentq(f, 1e-300, q/(1-a*a) + 10)

def u_closed(a, s):
    # u = r*Pi solves u^2 + u(1 - a^2 - s) - s = 0
    b = 1 - a*a - s
    return (-b + np.sqrt(b*b + 4*s)) / 2

print("A1. Closed-form Riccati root vs numeric (r*=0.5, q=e^-1)")
for a in [0, 0.3, 0.6, 0.9, 0.99]:
    r, q = 0.5, np.exp(-1.0)
    Pi = prior(a, q, r)
    print(f"  a={a:4.2f}  u_num={r*Pi:.6f}  u_closed={u_closed(a, r*q):.6f}  H={0.5*np.log1p(r*Pi):.4f}")

print("\nA2. Delay table spot check (a=0.9, tau=0): I0 =", end=" ")
a, r = 0.9, 0.5; q = np.exp(-1.0); Pi = prior(a, q, r); P = Pi/(1+r*Pi); V = q/(1-a*a)
print(f"{0.5*np.log(V/P):.3f}  (doc: 0.588)")

print("\nA3. Theorem 3 'nostalgia' w.r.t. the state x vs the readings y")
print("    memory M = m_t + xi, xi ~ N(0, eta)  (eta = storage noise)")
def MI(c, v1, v2):
    rho2 = c*c/(v1*v2)
    return -0.5*np.log(1 - rho2) if rho2 < 1 else np.inf
for a in [0.0, 0.5, 0.9]:
    r = 0.5; q = np.exp(-1.0)
    Pi = prior(a, q, r); P = Pi/(1+r*Pi); V = q/(1-a*a); H = 0.5*np.log1p(r*Pi)
    Vy = V + 1/r
    print(f"  a={a}: harvest H = {H:.4f}")
    for eta in [0.0, 1e-3, 1e-2, 0.1, 1.0]:
        VM = V - P + eta
        nx = MI(V-P, VM, V) - MI(a*(V-P), VM, V)
        ny = MI(V, VM, Vy) - MI(a*(V-P), VM, Vy)
        print(f"     eta={eta:6.3f}  nostalgia_x={nx:.4f}  nostalgia_y={ny:.4f}  y>=x? {ny>=nx-1e-12}")

print("\nA4. Sweep: N_y - N_x over 20,000 random (a, r, q, eta)")
rng = np.random.default_rng(5); worst = np.inf
for _ in range(20000):
    a = rng.uniform(-0.995, 0.995); r = 10**rng.uniform(-2, 2); q = 10**rng.uniform(-2, 2); eta = 10**rng.uniform(-4, 2)
    Pi = prior(a, q, r); P = Pi/(1+r*Pi); V = q/(1-a*a); Vy = V + 1/r; VM = V - P + eta
    nx = MI(V-P, VM, V) - MI(a*(V-P), VM, V); ny = MI(V, VM, Vy) - MI(a*(V-P), VM, Vy)
    worst = min(worst, ny - nx)
print(f"  min(N_y - N_x) = {worst:.2e}")

print("\nA5. Concavity of ln(1+u(s)) in s (Theorem 2, any a): max second difference")
worst = -np.inf
for a in np.linspace(0, 0.999, 200):
    s = np.linspace(1e-6, 50, 20001); b = 1 - a*a - s; u = (-b + np.sqrt(b*b + 4*s))/2
    worst = max(worst, np.max(np.diff(np.log1p(u), 2)))
print(f"  {worst:.2e}  (<= 0 means concave)")
