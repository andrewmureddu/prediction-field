"""F6: can a pure which-path environment violate the trace-distance form of the P9 bound?"""
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(66)
def ent(r):
    w = np.linalg.eigvalsh(r); w = w[w > 1e-15]; return -(w * np.log2(w)).sum()
def h2(p): return 0. if p <= 0 or p >= 1 else -p*np.log2(p)-(1-p)*np.log2(1-p)
g = lambda x: 1 - h2((1 + x) / 2)
def psd_sqrt(r):
    w, v = np.linalg.eigh((r + r.conj().T) / 2); return (v * np.sqrt(np.clip(w, 0, None))) @ v.conj().T
fid = lambda a, b: np.linalg.svd(psd_sqrt(a) @ psd_sqrt(b), compute_uv=False).sum()
def parts(x):
    e = (x[:32] + 1j * x[32:]).reshape(2, 16); e /= np.linalg.norm(e, axis=1, keepdims=True)
    A = [ei.reshape(4, 4) for ei in e]                    # F = first two qubits, Fbar = last two
    rF = [a @ a.conj().T for a in A]; rFb = [a.T @ a.conj() for a in A]
    chi = lambda rs: ent((rs[0] + rs[1]) / 2) - (ent(rs[0]) + ent(rs[1])) / 2
    delta = (1 - chi(rF)) + (1 - chi(rFb))               # identity P8 (verified to 3e-15)
    D = 0.5 * np.abs(np.linalg.eigvalsh(rF[0] - rF[1])).sum()
    Ver = fid(*rFb)                                      # = screen-measured V_er (P9, 4e-4)
    return delta, D, Ver, fid(*rF)
def slackD(x):
    dl, D, V, _ = parts(x); return dl - (g(np.sqrt(max(0, 1 - D**2))) + g(min(1, V)))
best, best_fid_slack = 9, 9
for n in range(24):
    res = minimize(slackD, rng.normal(size=64), method="L-BFGS-B", options=dict(maxiter=250))
    dl, D, V, Ff = parts(res.x)
    best = min(best, res.fun)
    best_fid_slack = min(best_fid_slack, dl - (g(min(1, Ff)) + g(min(1, V))))
    if res.fun == best: arg = dict(delta=dl, D_F=D, V_er=V, Fid_F=Ff)
    print(n, round(res.fun, 4), flush=True)
print(dict(min_D_slack=best, at=arg, min_fid_slack_over_endpoints=best_fid_slack))
