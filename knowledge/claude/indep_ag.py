"""Independent check for batch AG. Imports nothing from this batch and not ocore.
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
t = time.time()
print(f"indep_ag.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
for r in (0.5, 0.246681280):
    vals = {}
    for nb in (1e3, 3e3, 1e4, 1e5, 1e6, 1e7):
        try: vals[nb] = rho_of(nb, r); print(f"   r={r} nb={nb:.0e}: rho = {vals[nb]:.9f}", flush=True)
        except Exception as e: print(f"   r={r} nb={nb:.0e}: failed ({type(e).__name__})", flush=True)
    a, b = vals[3e3], vals[1e4]
    rich = b + (b - a) * (1/1e4) / (1/3e3 - 1/1e4)
    print(f"   r={r}: Richardson (3e3, 1e4, 1/nb) rho_inf = {rich:.9f}")
print(f"done in {time.time()-t:.1f} s")
