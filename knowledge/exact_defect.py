"""
Addendum E: exact closed form for the QND screening defect.
Registered: predictions_gauss_e.md (sha256 8154a114..., frozen 2026-10-12 01:56 UTC).
python3 exact_defect.py   (numpy, scipy, sympy; seconds)

Result derived here: with c = cosh 2r and per-side record strengths G_F, G_Fbar,
    delta(F) = phi(G_F) + phi(G_Fbar),   phi(x) = f(sqrt(c(c + x))) - f(sqrt(1 + c x))
where f is the Gaussian entropy function.  phi(x) = S(Q|F) for a fragment of strength x.
"""
import io, contextlib
import numpy as np
import sympy as sp
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("gaussian_records.py").read().split("r0 = 0.5")[0])


def fs(nu):
    return float(f([nu])[0])


def phi(x, c):
    return fs(np.sqrt(c * (c + x))) - fs(np.sqrt(1 + c * x))


def delta_exact(GF, GFb, r):
    c = np.cosh(2 * r)
    return phi(GF, c) + phi(GFb, c)


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


# ---------------------------------------------------------------- E2 block structure
hr("E2 block structure: no x-p cross terms; det(XP) and the trivial eigenvalue")
rng = np.random.default_rng(7)
worst_cross = worst_det = worst_one = 0.0
for _ in range(50):
    r = rng.uniform(0.05, 2); c = np.cosh(2 * r)
    GF, GFb = rng.uniform(0, 50, 2)
    V = state(r, [np.sqrt(GF), np.sqrt(GFb)])
    worst_cross = max(worst_cross, np.abs(V[0::2, 1::2]).max())
    for A, G in (([0, 2], GF), ([1, 2], GFb)):              # QF depends on G_F; SF on G_Fbar
        ii = idx(A); W = V[np.ix_(ii, ii)]
        X, P = W[0::2, 0::2], W[1::2, 1::2]
        ev = np.sort(np.linalg.eigvals(X @ P).real)
        worst_det = max(worst_det, abs(np.linalg.det(X @ P) / (c * (c + G)) - 1))
        worst_one = max(worst_one, abs(ev[0] - 1))
print(f"  max |x-p cross covariance| = {worst_cross:.1e}")
print(f"  det(XP) vs c(c+G): worst relative error {worst_det:.1e}")
print(f"  smaller eigenvalue of XP vs 1 (exactly 1 because 1 - tr + det = 0): worst error {worst_one:.1e}")
print(f"  E2 {'HOLDS' if max(worst_cross, worst_det, worst_one) < 1e-10 else 'SNAPS'}")

# ---------------------------------------------------------------- E1 exact form
hr("E1 exact form vs covariance code, 200 random (r, G_F, G_Fbar)")
worst = 0.0
for _ in range(200):
    r = rng.uniform(0.02, 2.5)
    GF, GFb = 10 ** rng.uniform(-3, 4, 2)
    worst = max(worst, abs(delta_exact(GF, GFb, r) - delta_coll(GF, GFb, r)))
print(f"  worst |exact - numeric| = {worst:.2e} bits   E1 {'HOLDS' if worst < 1e-11 else ('KILLED' if worst > 1e-9 else 'DRAGS')}")

# ---------------------------------------------------------------- E3, E4 series
hr("E3/E4 asymptotic series of phi (sympy, u = 1/x)")
c, u = sp.symbols("c u", positive=True)
def f_sym(nu): # large-nu expansion is not used; expand the exact f
    return ((nu + 1) / 2) * sp.log((nu + 1) / 2) - ((nu - 1) / 2) * sp.log((nu - 1) / 2)
x = 1 / u
phi_nats = f_sym(sp.sqrt(c * (c + x))) - f_sym(sp.sqrt(1 + c * x))
ser = sp.series(phi_nats, u, 0, 3).removeO()
a1 = sp.simplify(ser.coeff(u, 1)); a2 = sp.simplify(ser.coeff(u, 2)); a0 = sp.simplify(ser.coeff(u, 0))
kappa = sp.simplify(-a2 / a1)
print(f"  phi (nats) = {a0} + ({sp.factor(a1)}) / x + ({sp.factor(a2)}) / x^2 + ...")
lead_ok = sp.simplify(a1 - (c - 1 / c) / 2) == 0
k_ok = sp.simplify(kappa - (c / 2 + 1 / (6 * c))) == 0
print(f"  leading coefficient = (c - 1/c)/2: {lead_ok}   E3 {'HOLDS' if lead_ok and a0 == 0 else 'SNAPS'}")
print(f"  kappa = -a2/a1 = {sp.factor(kappa)}  ;  equals c/2 + 1/(6c): {k_ok}   E4 {'HOLDS' if k_ok else 'SNAPS'}")
print("  numeric spot-check of kappa against the exact formula (x = 1e4):")
for r in (0.05, 0.5, 1.0, 2.0, 2.5):
    cc = np.cosh(2 * r); X = 1e4
    lead = np.log2(np.e) * (cc - 1 / cc) / (2 * X)
    kap_num = (1 - phi(X, cc) / lead) * X
    print(f"    r = {r}: kappa (exact formula) = {kap_num:.4f}   c/2 + 1/(6c) = {cc / 2 + 1 / (6 * cc):.4f}")

# ---------------------------------------------------------------- consequences
hr("Consequences (not registered): convexity, exact window, and the qubit analogy")
for r in (0.25, 0.5, 1.0, 2.0):
    cc = np.cosh(2 * r)
    xs = np.logspace(-3, 5, 400)
    p = np.array([phi(X, cc) for X in xs])
    d1 = np.diff(p) / np.diff(xs)
    d2 = np.diff(d1)
    print(f"  r = {r}: phi decreasing {bool(np.all(d1 < 0))}, convex {bool(np.all(d2 > -1e-15))}, phi(0) = f(c) = {phi(0, cc):.4f}")
print("  exact balanced threshold G* (phi(G*) = eps/2) and N* g^2 = 2 G*, eps = 0.05:")
for r in (0.25, 0.5, 1.0):
    cc = np.cosh(2 * r)
    Gs = brentq(lambda X: phi(X, cc) - 0.025, 1e-3, 1e7)
    lead = 2 * np.log2(np.e) * (cc - 1 / cc) / 0.05
    corr = lead - 2 * (cc / 2 + 1 / (6 * cc))
    print(f"    r = {r}: N* g^2 = {2 * Gs:.3f}   leading-order 2(c-1/c)/(eps ln2) = {lead:.2f}   with kappa correction = {corr:.2f}")
