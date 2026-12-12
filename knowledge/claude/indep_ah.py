"""Independent check for batch AH (exact-model routines copied from indep_ag.py). Imports nothing from this batch and not ocore.
Exact 14x14 xxpp covariance; entropies from |eig(i Omega V)|; x by grid + bounded Brent; rho by Brent in eta.
Registered n̄ = 1e5, 1e6, 1e7 plus (added, disclosed) 1e3, 3e3, 1e4 for a Richardson tail free of cancellation."""
import math, time
import numpy as np
from scipy.optimize import minimize_scalar, brentq
M = 7; EPS = 0.05
def cov(eta, x, nb, r):
    V = np.eye(2*M)
    def pair(i, j, c, s):
        V[i, i] = V[j, j] = V[M+i, M+i] = V[M+j, M+j] = c; V[i, j] = V[j, i] = s; V[M+i, M+j] = V[M+j, M+i] = -s
    pair(0, 1, math.cosh(2*r), math.sinh(2*r)); al = 2*nb+1; sa = math.sqrt(al*al-1); pair(2, 4, al, sa); pair(3, 5, al, sa)
    t1 = eta + x*(1-eta)
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta/t1)):
        S = np.eye(2*M); c, s = math.sqrt(tau), math.sqrt(1-tau)
        for o in (0, M): S[o+i, o+i] = c; S[o+j, o+j] = c; S[o+i, o+j] = s; S[o+j, o+i] = -s
        V = S @ V @ S.T
    return V
def H(V, modes):
    idx = list(modes) + [M+m for m in modes]; W = V[np.ix_(idx, idx)]; n = len(modes)
    Om = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    nu = np.sort(np.abs(np.linalg.eigvals(1j*Om@W)))[::2]
    f = lambda v: 0.0 if v <= 1+1e-13 else ((v+1)/2)*math.log2((v+1)/2) - ((v-1)/2)*math.log2((v-1)/2)
    return sum(f(v) for v in nu)
def dq(eta, x, nb, r):
    V = cov(eta, x, nb, r)
    return H(V, [0, 2, 4]) + H(V, [1, 2, 4]) - H(V, [2, 4]) - H(V, [0, 1, 2, 4])
def mind(rho, nb, r):
    eta = 1 - rho/(nb+1)
    xs = np.linspace(0.05, 1, 20); vals = [dq(eta, x, nb, r) for x in xs]; i = int(np.argmin(vals))
    res = minimize_scalar(lambda x: dq(eta, x, nb, r), bounds=(xs[max(i-1, 0)], xs[min(i+1, 19)]), method="bounded", options=dict(xatol=1e-9))
    return min(res.fun, vals[i])
def rho_of(nb, r):
    return brentq(lambda rho: mind(rho, nb, r) - EPS, 0.3, 3.0, xtol=1e-11)
def rho_of_eps(nb, r, eps):
    def mind_e(rho):
        eta = 1 - rho/(nb+1)
        xs = np.linspace(0.05, 1, 20); vals = [dq(eta, x, nb, r) for x in xs]; i = int(np.argmin(vals))
        res = minimize_scalar(lambda x: dq(eta, x, nb, r), bounds=(xs[max(i-1, 0)], xs[min(i+1, 19)]), method="bounded", options=dict(xatol=1e-9))
        return min(res.fun, vals[i])
    return brentq(lambda rho: mind_e(rho) - eps, 0.3, 3.0, xtol=1e-11)
t = time.time()
print(f"indep_ah.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
for (r, x, rho) in ((0.5, 0.2, 1.9), (1.0, 0.1, 3.0)):
    for nb in (2000.0, 4000.0):
        eta = 1 - rho/(nb+1); a, b = dq(eta, x, nb, r), dq(eta, 1-x, nb, r)
        print(f"   asym r={r} x={x} rho={rho} nb={nb:.0f}: delta(x) = {a:.10f} delta(1-x) = {b:.10f} diff {a-b:+.3e}", flush=True)
for nb in (1000.0, 3000.0):
    print(f"   rho(r=6, eps=1, nb={nb:.0f}) = {rho_of_eps(nb, 6.0, 1.0):.8f}", flush=True)
print("   x-profile at r = 0.246681, rho = 1, nb = 3000:")
for x in (0.40, 0.434, 0.5, 0.566, 0.6):
    print(f"     x={x}: {dq(1 - 1/3001, x, 3000.0, 0.246681):.10f}")
print(f"done in {time.time()-t:.1f} s")
