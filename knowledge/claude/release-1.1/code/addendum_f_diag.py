"""
Addendum F diagnostics (NOT registered; run after the registered lines were scored).
D1. F3's loss coefficients are exact limits: the error at loss fraction e shrinks in proportion to e.
D2. Where do fragments stop helping a thermal loss environment? Small-nbar scan.
D3. The defect against the fragment's share of the lost light, vacuum and thermal.
D4. The same thresholds when each fragment also holds the purifiers of its own modes. With purifiers the defect
    depends on the order of interaction as well as the shares; this is the arrangement where F's modes meet S after
    the complement's, so the thresholds are lower bounds on what purifier-holding fragments can reach.
python3 addendum_f_diag.py   (needs gauss_core.py and thermal_loss.py alongside; about six minutes)
"""
import io, contextlib
import numpy as np
from scipy.optimize import minimize_scalar
from gauss_core import *
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("thermal_loss.py").read().split("# ---------------------------------------------------------------- T0 check")[0])

hr("D1 loss coefficients as limits: relative error of chi/e against the F3 closed forms")
for r in (0.5, 1.5):
    c = np.cosh(2 * r); Lr = np.log2((c + 1) / (c - 1))
    line = f"  r = {r}:"
    for e in (1e-3, 1e-4, 1e-5, 1e-6):
        V = loss_state(r, [1 - e])
        eq = chi(V, 0, [2], "x") / e / ((c * c - 1) / 4 * Lr) - 1
        es = chi(V, 1, [2], "x") / e / ((c - 1) ** 2 / 4 * Lr) - 1
        line += f"   e = {e:.0e}: chi_Q {eq:+.1e}, chi_S {es:+.1e}"
    print(line)

hr("D2 small-nbar scan: does holding part of the lost light help?")
print("   nbar    eta*_empty  eta*_any   ratio   best F share at eta*_any")
for nb in (0.0, 0.001, 0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5):
    ee, _ = threshold(lambda e: dsplit(e, 0.0, nb))
    ea, _ = threshold(lambda e: m_eta(e, nb)[0])
    print(f"  {nb:6}   {ee:.4f}      {ea:.4f}     {ea / ee:.3f}   {m_eta(ea, nb)[1]:.3f}")

hr("D3 defect against F's share of the lost light (eta = 0.03)")
xs = [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]
print("   nbar    " + "  ".join(f"share {x:<4}" for x in xs))
for nb in (0.0, 0.01, 0.05, 0.5, 2.0):
    print(f"  {nb:6}   " + "  ".join(f"{dsplit(0.03, x * 0.97, nb):.4f}    " for x in xs))


# ---- D4: purified thermal environment. Modes: 0 Q, 1 S, 2 F, 3 Fbar, 4 R_F, 5 R_Fbar
def loss_pur(eta, wF, nb):
    wFb = 1 - eta - wF
    V = np.eye(12)
    V[:4, :4] = tmsv(np.cosh(2 * r0))
    for e, rr in ((2, 4), (3, 5)):
        ii = idx([e, rr]); V[np.ix_(ii, ii)] = tmsv(2 * nb + 1)
    t1 = 1 - wFb
    M = bs(6, 1, 3, t1); V = M @ V @ M.T
    M = bs(6, 1, 2, eta / t1 if t1 > 0 else 1.0); V = M @ V @ M.T
    return V


def m_pur(eta, nb):
    lost = 1 - eta
    fn = lambda x: CMI(loss_pur(eta, x, nb), [0], [1], [2, 4])
    grid = np.linspace(0, lost, 101)
    vals = [fn(x) for x in grid]
    i = int(np.argmin(vals))
    res = minimize_scalar(fn, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, 100)]), method="bounded", options={"xatol": 1e-10})
    return (res.fun, res.x / lost) if res.fun < vals[i] else (vals[i], grid[i] / lost)


hr("D4 fragments that also hold their own purifiers (the thermal environment's 'other half')")
V = loss_pur(0.2, 0.3, 1.0)
print(f"  duality check, delta(F R_F) = delta(Fbar R_Fbar): {abs(CMI(V, [0], [1], [2, 4]) - CMI(V, [0], [1], [3, 5])):.1e}")
print("   nbar   eta*_empty   eta*_any (modes only)   eta*_any (modes + purifiers)   best share   I(Q:S') there")
for nb in (0.0, 0.5, 1.0, 2.0):
    ee, _ = threshold(lambda e: dsplit(e, 0.0, nb))
    ea, _ = threshold(lambda e: m_eta(e, nb)[0])
    ep, _ = threshold(lambda e: m_pur(e, nb)[0])
    print(f"  {nb:5}   {ee:.4f}       {ea:.4f}                  {ep:.4f}                         {m_pur(ep, nb)[1]:.3f}        "
          f"{dsplit(ep, 0.0, nb):.4f}")
