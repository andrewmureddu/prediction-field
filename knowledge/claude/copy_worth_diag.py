"""
Addendum H diagnostics (NOT registered; written after copy_worth.py had been run and scored).
E1. Does the gain collapse across r once normalised by its vacuum value, G/G(0), against kappa*?
E2. The best share in absolute weight, w* = x*(1 - eta*_any), against nbar (H3 was killed in x).
E3. How quantum is the vacuum benefit? J(x = 0.5) at eta = 0.03 in the beam-splitter model, quantum (von Neumann)
    against the classical Gaussian with the same covariance (differential entropies), over nbar.
python3 copy_worth_diag.py   (needs copy_worth.py; about 40 seconds)
"""
import numpy as np
from copy_worth import delta, I0, eta_any, X_of, hr

hr("E1 G/G(0) against kappa*")
lg = np.logspace(-4, 2.5, 40)
curves = {}
for r in (0.25, 0.5, 1.0):
    c = np.cosh(2 * r); G0 = eta_any(r, 0.0)
    G0 = G0[1] / G0[0] - 1
    k, G = [], []
    for nb in lg:
        e0, ea, _ = eta_any(r, nb)
        k.append(2 * nb * (1 - e0) / (e0 * (c - 1))); G.append((ea / e0 - 1) / G0)
    curves[r] = (np.array(k), np.array(G), G0)
print("  G(0): " + ", ".join(f"r={r}: {v[2]:.4f}" for r, v in curves.items()))
print("   kappa*   " + "  ".join(f"r={r:<6}" for r in curves))
for kk in (0.01, 0.03, 0.1, 0.3, 1, 3, 10):
    vals = [np.exp(np.interp(np.log(kk), np.log(curves[r][0]), np.log(curves[r][1]))) for r in curves]
    print(f"   {kk:<6}   " + "  ".join(f"{v:.4f}  " for v in vals) + f"   spread {max(vals) / min(vals) - 1:.1%}")

hr("E2 best share as absolute weight w* = x* (1 - eta*_any), r = 0.5")
for nb in (0.0, 0.01, 0.1, 0.5, 2, 5, 10, 20, 50, 100):
    e0, ea, x = eta_any(0.5, float(nb))
    print(f"  nbar {nb:6}: eta*_any {ea:.4f}  x* {x:.3f}  w* {x * (1 - ea):.4f}  x*·(1-eta*)/(1-eta*)… lost light {1 - ea:.4f}")


def J_cls(eta, x, r, nb):
    X = X_of(eta, x, r, nb, "bs")
    D = np.diag([-1.0, 1, 1]); P = D @ X @ D
    out = 0.0
    for M in (X, P):
        ld = lambda m: np.log2(np.linalg.det(M[np.ix_(m, m)]))
        out += 0.5 * (ld([0, 2]) + ld([1, 2]) - ld([2]) - ld([0, 1, 2])) - 0.5 * (ld([0]) + ld([1]) - ld([0, 1]))
    return out


hr("E3 J(0.5) at eta = 0.03, r = 0.5: quantum vs classical Gaussian with the same covariance")
print("   nbar      J_quantum    J_classical   quantum excess   excess / excess(0)")
ex0 = None
for nb in (0.0, 1e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.5, 2.0):
    Jq = delta(0.03, 0.5, 0.5, nb) - I0(0.03, 0.5, nb)
    Jc = J_cls(0.03, 0.5, 0.5, nb)
    ex = Jq - Jc
    ex0 = ex if ex0 is None else ex0
    print(f"   {nb:<8}  {Jq:+.5f}    {Jc:+.5f}     {ex:+.5f}        {ex / ex0:.4f}")
