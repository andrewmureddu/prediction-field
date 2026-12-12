"""
Addendum G diagnostics (NOT registered; written after noise_key.py had been run and scored).
E1. K2's ratios to more digits.
E2. Which noise removes the benefit of holding a share? Four models built on the vacuum-loss state:
      shared   : + 2 nbar N                      (the real thermal environment)
      private  : + 2 nbar diag(N)                (same noise power, uncorrelated)
      S' only  : noise on S' alone               (the fragment holds a clean vacuum share)
      F only   : noise on F alone                (S' as in vacuum loss; the fragment's copy is degraded)
    Thresholds eta*_any and each model's own eta*_empty, over a scan of nbar.
E3. J(x) = delta(x) - I(Q:S') for the four models at eta = 0.03, nbar = 0.5.
python3 noise_key_diag.py   (needs gauss_core.py and noise_key.py alongside; about four minutes)
"""
import io, contextlib
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from gauss_core import *
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("noise_key.py").read().split("# ---------------------------------------------------------------- K0a")[0])


def model(kind, eta, x, nb, r=0.5):
    Vv, Vs, Vp, N = models(eta, x, r, nb)
    if kind == "shared": return Vs
    if kind == "private": return Vp
    Nd = np.zeros_like(N)
    if kind == "S' only": Nd[2:4, 2:4] = N[2:4, 2:4]
    if kind == "F only": Nd[4:6, 4:6] = N[4:6, 4:6]
    return Vv + 2 * nb * Nd


def m_min(kind, eta, nb):
    fn = lambda x: delta(model(kind, eta, x, nb))
    vals = [fn(x) for x in XS]
    i = int(np.argmin(vals))
    res = minimize_scalar(fn, bounds=(XS[max(i - 1, 0)], XS[min(i + 1, 100)]), method="bounded", options={"xatol": 1e-10})
    return (res.fun, res.x) if res.fun < vals[i] else (vals[i], XS[i])


def thresholds(kind, nb):
    ee = brentq(lambda e: I0(model(kind, e, 0.0, nb)) - EPS, 1e-4, 0.9, xtol=1e-13)
    coarse = np.linspace(0.002, 0.8, 100)
    ok = np.array([m_min(kind, e, nb)[0] <= EPS for e in coarse])
    i = np.where(ok)[0].max()
    a, b = coarse[i], coarse[i + 1]
    for _ in range(45):
        mid = (a + b) / 2
        if m_min(kind, mid, nb)[0] <= EPS: a = mid
        else: b = mid
    return ee, a, m_min(kind, a, nb)[1]


KINDS = ("shared", "private", "S' only", "F only")

hr("E1 K2's thresholds to more digits (private noise)")
for nb in (0.5, 1.0, 2.0):
    ee, ea, sh = thresholds("private", nb)
    print(f"  nbar = {nb}: eta*_empty = {ee:.6f}   eta*_any,private = {ea:.6f}   ratio {ea / ee:.5f}   best share {sh:.3f}")

hr("E2 ratio eta*_any / eta*_empty (and best share) for four noise models, r = 0.5")
print("   nbar     " + "".join(f"{k:<26}" for k in KINDS))
for nb in (0.0, 0.003, 0.01, 0.03, 0.1, 0.2, 0.5, 1.0, 2.0):
    cells = []
    for k in KINDS:
        ee, ea, sh = thresholds(k, nb)
        cells.append(f"{ea / ee:.3f} ({ea:.4f}, x {sh:.2f})   ")
    print(f"  {nb:6}   " + "".join(f"{c:<26}" for c in cells))

hr("E3 J(x) = delta(x) - I(Q:S') at eta = 0.03, nbar = 0.5 (I(Q:S') differs for 'F only', where S' is noiseless)")
xs = (0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
print("   model      I(Q:S')    " + "  ".join(f"x = {x:<5}" for x in xs))
for k in KINDS:
    i0 = I0(model(k, 0.03, 0.0, 0.5))
    print(f"   {k:<8}   {i0:.4f}    " + "  ".join(f"{delta(model(k, 0.03, x, 0.5)) - i0:+.4f}  " for x in xs))
i0 = I0(model("shared", 0.03, 0.0, 0.0))
print(f"   vacuum     {i0:.4f}    " + "  ".join(f"{delta(model('shared', 0.03, x, 0.0)) - i0:+.4f}  " for x in xs))
