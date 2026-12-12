"""F5: does chi(rho0, rho1) <= h((1+sqrt(1-D^2))/2) hold for all pairs of states (equal priors)?"""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(55)
def ent(r):
    w = np.linalg.eigvalsh(r); w = w[w > 1e-15]; return -(w * np.log2(w)).sum()
def h2(p): return 0. if p <= 0 or p >= 1 else -p*np.log2(p)-(1-p)*np.log2(1-p)
def excess(r0, r1):
    chi = ent((r0 + r1) / 2) - (ent(r0) + ent(r1)) / 2
    D = 0.5 * np.abs(np.linalg.eigvalsh(r0 - r1)).sum()
    return chi - h2((1 + np.sqrt(max(0, 1 - D**2))) / 2)
def state(params, d, k):
    G = (params[:d*k] + 1j * params[d*k:]).reshape(d, k)
    r = G @ G.conj().T; return r / np.trace(r).real
worst = -1; worst_case = None
for n in range(100000):
    d = rng.integers(2, 5); k0, k1 = rng.integers(1, d + 1, 2)
    p0, p1 = rng.normal(size=2*d*k0), rng.normal(size=2*d*k1)
    e = excess(state(p0, d, k0), state(p1, d, k1))
    if e > worst: worst, worst_case = e, (d, k0, k1)
opt = -1
for n in range(300):
    d = rng.integers(2, 5); k0, k1 = rng.integers(1, d + 1, 2)
    x0 = rng.normal(size=2*d*(k0+k1))
    f = lambda x: -excess(state(x[:2*d*k0], d, k0), state(x[2*d*k0:], d, k1))
    res = minimize(f, x0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-10, fatol=1e-13))
    opt = max(opt, -res.fun)
print(dict(random_max_excess=worst, worst_dims=worst_case, optimised_max_excess=opt))
