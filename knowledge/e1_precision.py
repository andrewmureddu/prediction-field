"""Addendum E diagnostic: is the E1 mismatch in the closed form or in the double-precision covariance code?"""
import io, contextlib
import numpy as np, mpmath as mp
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("exact_defect.py").read().split("def hr(t)")[0])
mp.mp.dps = 50
rng = np.random.default_rng(7)
for _ in range(50): rng.uniform(0.05, 2); rng.uniform(0, 50, 2)          # replay E2's draws
cases = []
for _ in range(200):
    r = rng.uniform(0.02, 2.5); GF, GFb = 10 ** rng.uniform(-3, 4, 2)
    cases.append((abs(delta_exact(GF, GFb, r) - delta_coll(GF, GFb, r)), r, GF, GFb))
cases.sort(reverse=True)

def f_mp(nu):
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return (a * mp.log(a, 2) - (b * mp.log(b, 2) if b > 0 else 0))

def S_mp(V, modes):
    ii = [2 * m + q for m in modes for q in (0, 1)]
    W = mp.matrix([[V[i, j] for j in ii] for i in ii])
    n = len(modes)
    Om = mp.zeros(2 * n)
    for k in range(n): Om[2 * k, 2 * k + 1] = 1; Om[2 * k + 1, 2 * k] = -1
    ev = mp.eig(Om * W, left=False, right=False)
    nus = sorted([abs(e) for e in ev])[::2]
    return sum(f_mp(nu) for nu in nus)

def V_mp(r, gs):
    c, s = mp.cosh(2 * r), mp.sinh(2 * r)
    n = 2 + len(gs); V = mp.eye(2 * n)
    V[0, 0] = V[1, 1] = V[2, 2] = V[3, 3] = c; V[0, 2] = V[2, 0] = s; V[1, 3] = V[3, 1] = -s
    M = mp.eye(2 * n)
    for j, g in enumerate(gs):
        e = 2 + j; M[2 * e, 2] += g; M[3, 2 * e + 1] -= g
    return M * V * M.T

print("worst five E1 cases: exact formula vs double-precision covariance vs 50-digit covariance")
for err, r, GF, GFb in cases[:5]:
    r_, gF, gFb = mp.mpf(r), mp.sqrt(mp.mpf(GF)), mp.sqrt(mp.mpf(GFb))
    V = V_mp(r_, [gF, gFb])
    d_mp = S_mp(V, [0, 2]) + S_mp(V, [1, 2]) - S_mp(V, [2]) - S_mp(V, [0, 1, 2])
    c = mp.cosh(2 * r_)
    phi_mp = lambda X: f_mp(mp.sqrt(c * (c + X))) - f_mp(mp.sqrt(1 + c * X))
    ex_mp = phi_mp(mp.mpf(GF)) + phi_mp(mp.mpf(GFb))
    print(f"  r = {r:.3f} GF = {GF:9.3e} GFb = {GFb:9.3e}: double diff {err:.1e}   "
          f"|closed form(50 dig) - covariance(50 dig)| = {float(abs(ex_mp - d_mp)):.1e}   "
          f"|closed form(double) - truth| = {float(abs(delta_exact(GF, GFb, r) - d_mp)):.1e}   "
          f"|covariance(double) - truth| = {float(abs(delta_coll(GF, GFb, r) - d_mp)):.1e}")
