"""Independent check for batch AF. Imports nothing from this batch and not ocore.
14x14 xxpp covariance from symplectic matrices; entropies from |eig(i Omega V)|; x by grid + bounded Brent; own eta bisection."""
import math, time
import numpy as np
from scipy.optimize import minimize_scalar, brentq
M = 7; EPS = 0.05
def cov(eta, x, nb, r, y=1.0):
    V = np.eye(2 * M)
    def pair(i, j, c, s):
        V[i, i] = V[j, j] = V[M+i, M+i] = V[M+j, M+j] = c; V[i, j] = V[j, i] = s; V[M+i, M+j] = V[M+j, M+i] = -s
    pair(0, 1, math.cosh(2*r), math.sinh(2*r)); al = 2*nb+1; sa = math.sqrt(al*al-1); pair(2, 4, al, sa); pair(3, 5, al, sa)
    t1 = eta + x*(1-eta)
    for (i, j, tau) in ((1, 3, t1), (1, 2, eta/t1), (4, 6, y)):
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
def mind(eta, nb, r):
    xs = np.linspace(0.02, 1, 50); vals = [dq(eta, x, nb, r) for x in xs]; i = int(np.argmin(vals))
    res = minimize_scalar(lambda x: dq(eta, x, nb, r), bounds=(xs[max(i-1, 0)], xs[min(i+1, 49)]), method="bounded", options=dict(xatol=1e-10))
    return min(res.fun, vals[i])
def eta_star(nb, r):
    I0 = lambda e: dq(e, 0.0, nb, r)
    e0 = brentq(lambda e: I0(e) - EPS, 1e-9, 1-1e-12, xtol=1e-15)
    hi = 1 - 1e-12
    return brentq(lambda e: mind(e, nb, r) - EPS, e0, hi, xtol=1e-13), e0
t = time.time()
print(f"indep_af.py start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
V = cov(0.3, 1.0, 1.0, 0.5)
print(f"identity: dq(x=1) - I(Q:S') = {dq(0.3, 1.0, 1.0, 0.5) - (H(V,[0])+H(V,[1])-H(V,[0,1])):+.2e}")
for (r, nb) in ((0.25, 1000.0), (0.5, 1000.0), (0.246677, 1000.0), (0.2, 1000.0), (0.3, 0.223657)):
    es, e0 = eta_star(nb, r)
    print(f"   r={r} nb={nb}: eta*_q = {es:.12f} (empty {e0:.12f})  rho = {(1-es)*(nb+1):.8f}", flush=True)
print(f"done in {time.time()-t:.1f} s")
