"""
Addendum G: why a thermal fragment hurts. Shared versus private noise.
Lines K0–K5 of predictions_gauss_g.md (sha256 4a575747..., frozen 2026-11-11 06:44 UTC).
python3 noise_key.py   (needs gauss_core.py; about a minute)

Modes: 0 Q, 1 S', 2 F, 3 Fbar. A thermal mode is a vacuum mode displaced by classical noise of variance 2 nbar, so
  V_shared  = V_vac + 2 nbar N,        N = M P_env M^T  (M: the two beam splitters; P_env: projector on modes 2, 3)
  V_private = V_vac + 2 nbar diag(N)   (same noise power on S' and on F, no S'–F noise correlation).
Only (Q, S', F) enter the defect, so both are built on those three modes.
"""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from gauss_core import *

EPS = 0.05
QSF = idx([0, 1, 2])


def maps(eta, wF):
    wFb = 1 - eta - wF
    t1 = 1 - wFb
    M1 = bs(4, 1, 3, t1)
    M2 = bs(4, 1, 2, eta / t1 if t1 > 0 else 1.0)
    return M2 @ M1


def models(eta, x, r, nb):
    """(V_vac, V_shared, V_private) on (Q, S', F); x = F's share of the lost light."""
    M = maps(eta, x * (1 - eta))
    V0 = np.eye(8); V0[:4, :4] = tmsv(np.cosh(2 * r))
    Penv = np.zeros((8, 8)); Penv[4:, 4:] = np.eye(4)
    Vv = (M @ V0 @ M.T)[np.ix_(QSF, QSF)]
    N = (M @ Penv @ M.T)[np.ix_(QSF, QSF)]
    Nd = N.copy(); Nd[2:4, 4:6] = 0; Nd[4:6, 2:4] = 0
    return Vv, Vv + 2 * nb * N, Vv + 2 * nb * Nd, N


def delta(V): return CMI(V, [0], [1], [2])
def I0(V): return I(V, [0], [1])


def both(eta, x, r, nb):
    _, Vs, Vp, _ = models(eta, x, r, nb)
    return delta(Vs), delta(Vp)


XS = np.linspace(0, 1, 101)

# ---------------------------------------------------------------- K0a
hr("K0a the thermal state is the vacuum state plus classical noise; the two models share their marginals")
rng = np.random.default_rng(7)
w_state = w_marg = w_N = 0.0
for _ in range(200):
    r = rng.uniform(0.1, 1.5); eta = rng.uniform(0.01, 0.99); x = rng.uniform(0, 1); nb = rng.uniform(0, 3)
    Vv, Vs, Vp, N = models(eta, x, r, nb)
    ref = loss_coll(eta, x * (1 - eta), (1 - x) * (1 - eta), r, nb)[np.ix_(QSF, QSF)]
    w_state = max(w_state, np.abs(Vs - ref).max())
    w_marg = max(w_marg, abs(I0(Vs) - I0(Vp)), abs(I(Vs, [0], [2]) - I(Vp, [0], [2])))
    w_N = max(w_N, abs(N[2, 2] - (1 - eta)), abs(N[4, 4] - (x * eta + 1 - x)),
              abs(abs(N[2, 4]) - np.sqrt(x * eta * (1 - eta))))
print(f"  200 random (r, eta, x, nbar): max |V_shared - thermal_loss covariance| = {w_state:.1e};  "
      f"marginals I(Q:S'), I(Q:F) differ by at most {w_marg:.1e} bits;  noise entries vs formula {w_N:.1e}")
print(f"  K0a {'PASS' if max(w_state, w_marg, w_N) < 1e-11 else 'FAIL'}")

# ---------------------------------------------------------------- K0b
hr("K0b a pure noise key: I(Q:S'|R) = I(Q:S'|E)  (R = purifier of the thermal mode, E = all the lost light)")
w = 0.0
for _ in range(20):
    r = rng.uniform(0.1, 1.5); eta = rng.uniform(0.01, 0.99); nb = rng.uniform(0.05, 3)
    V = np.eye(8); V[:4, :4] = tmsv(np.cosh(2 * r)); V[4:, 4:] = tmsv(2 * nb + 1)       # Q, S, E, R
    M = bs(4, 1, 2, eta); V = M @ V @ M.T
    w = max(w, abs(CMI(V, [0], [1], [3]) - CMI(V, [0], [1], [2])))
V = np.eye(8); V[:4, :4] = tmsv(np.cosh(1.0)); V[4:, 4:] = tmsv(2.0); M = bs(4, 1, 2, 0.03); V = M @ V @ M.T
print(f"  20 random (r, eta, nbar): worst difference {w:.1e} bits   K0b {'PASS' if w < 1e-10 else 'FAIL'}")
print(f"  eta = 0.03, nbar = 0.5: nothing held {I(V, [0], [1]):.4f};  purifier only {CMI(V, [0], [1], [3]):.4f};  "
      f"all the light {CMI(V, [0], [1], [2]):.4f}")

# ---------------------------------------------------------------- K1, K5
hr("K1/K5 does private noise hurt?  J(x) = delta(x) - I(Q:S') at r = 0.5")
ETA_EMPTY = {}
for nb in (0.5, 1.0, 2.0):
    ETA_EMPTY[nb] = brentq(lambda e: I0(models(e, 0.0, 0.5, nb)[1]) - EPS, 1e-4, 0.9, xtol=1e-12)
print("  eta*_empty: " + ", ".join(f"nbar {nb}: {e:.4f}" for nb, e in ETA_EMPTY.items()) + "   (addendum F: 0.0651, 0.0954, 0.1486)")
k1_hold, k1_snap_ok, k1_kill = True, True, False
k5 = {}
print("   nbar   eta      I0       max J_sh   at x    max J_pr     at x    min J_pr    at x    J_pr(1)     J_sh(1)    J_pr(1)/J_sh(1)")
for nb in (0.5, 1.0, 2.0):
    for eta in (0.03, ETA_EMPTY[nb]):
        ds, dp = np.array([both(eta, x, 0.5, nb) for x in XS]).T
        i0 = ds[0]
        Js, Jp = ds - i0, dp - i0
        k1_hold &= bool(Jp.max() <= 1e-9)
        k1_snap_ok &= bool(Jp.max() < 0.25 * Js.max())
        k1_kill |= bool(Jp[-1] >= 0.5 * Js[-1])
        if abs(eta - 0.03) < 1e-12: k5[nb] = 1 - Jp[-1] / Js[-1]
        print(f"  {nb:5}   {eta:.4f}   {i0:.4f}   {Js.max():+.4f}    {XS[Js.argmax()]:.2f}    {Jp.max():+.2e}   {XS[Jp.argmax()]:.2f}    "
              f"{Jp.min():+.4f}    {XS[Jp.argmin()]:.2f}    {Jp[-1]:+.4f}     {Js[-1]:+.4f}    {Jp[-1] / Js[-1]:+.3f}")
print(f"  K1: {'HOLDS' if k1_hold else ('KILLED' if k1_kill else ('SNAPS' if k1_snap_ok else 'SNAPS (above the 25% line somewhere)'))}")
k5ok = k5[0.5] >= 0.8 and k5[2.0] >= 0.8
print(f"  K5 share of the rise at x = 1, eta = 0.03 due to sharing: nbar 0.5: {k5[0.5]:.1%}, nbar 2: {k5[2.0]:.1%}   "
      f"{'HOLDS' if k5ok else 'SNAPS'}")

# ---------------------------------------------------------------- K2
hr("K2 thresholds with private noise (r = 0.5, eps = 0.05 bits)")


def m_pr(eta, nb):
    fn = lambda x: delta(models(eta, x, 0.5, nb)[2])
    vals = [fn(x) for x in XS]
    i = int(np.argmin(vals))
    res = minimize_scalar(fn, bounds=(XS[max(i - 1, 0)], XS[min(i + 1, 100)]), method="bounded", options={"xatol": 1e-10})
    return (res.fun, res.x) if res.fun < vals[i] else (vals[i], XS[i])


ratios, shares = [], []
for nb in (0.5, 1.0, 2.0):
    coarse = np.linspace(0.002, 0.8, 120)
    ok = np.array([m_pr(e, nb)[0] <= EPS for e in coarse])
    interval = bool(np.all(np.diff(ok.astype(int)) <= 0))
    i = np.where(ok)[0].max()
    a, b = coarse[i], coarse[i + 1]
    for _ in range(45):
        mid = (a + b) / 2
        if m_pr(mid, nb)[0] <= EPS: a = mid
        else: b = mid
    m, sh = m_pr(a, nb)
    ratios.append(a / ETA_EMPTY[nb]); shares.append(sh)
    print(f"  nbar = {nb}: eta*_any,private = {a:.4f}   eta*_empty = {ETA_EMPTY[nb]:.4f}   ratio {a / ETA_EMPTY[nb]:.3f}   "
          f"best share {sh:.3f}   (screened set is an interval from 0: {interval})")
k2_parts = dict(band=1.05 <= ratios[0] <= 1.6, above=ratios[1] > 1.01 and ratios[2] > 1.01,
                falling=ratios[0] > ratios[1] > ratios[2], below_vac=max(ratios) < 1.881, tilt=all(s > 0.5 for s in shares))
k2_kill = all(x < 1.005 for x in ratios)
print("  parts: " + ", ".join(f"{k} {v}" for k, v in k2_parts.items()))
print(f"  K2: {'KILLED' if k2_kill else ('HOLDS' if all(k2_parts.values()) else 'SNAPS')}")

# ---------------------------------------------------------------- K3, K4
hr("K3/K4 D(x) = delta_shared - delta_private over the grid")
ETAS = (0.01, 0.03, 0.1, 0.3, 0.5, 0.9); NBS = (0.01, 0.1, 0.5, 1.0, 2.0)
minD, n3, worst_dec, n4 = np.inf, 0, 0.0, 0
where3 = where4 = None
for r in (0.25, 0.5, 1.0):
    for eta in ETAS:
        for nb in NBS:
            ds, dp = np.array([both(eta, x, r, nb) for x in XS]).T
            D = ds - dp
            n3 += len(D)
            if D.min() < minD: minD, where3 = D.min(), (r, eta, nb, XS[D.argmin()])
            if r == 0.5:
                dec = -np.diff(D).min(); n4 += 1
                if dec > worst_dec: worst_dec, where4 = dec, (eta, nb, XS[np.diff(D).argmin()])
print(f"  K3: {n3} grid points; smallest D = {minD:+.2e} bits at (r, eta, nbar, x) = {where3}   "
      f"{'HOLDS' if minD >= -1e-9 else 'KILLED'}")
print(f"  K4: {n4} profiles at r = 0.5; largest decrease of D between neighbouring x = {worst_dec:.2e} bits"
      + (f" at (eta, nbar, x) = {where4}" if where4 else "") + f"   {'HOLDS' if worst_dec <= 1e-9 else 'SNAPS'}")

# ---------------------------------------------------------------- reported table
hr("Table (reported): defect against the share held, eta = 0.03, r = 0.5")
xs = (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
print("   nbar   model     " + "  ".join(f"x = {x:<5}" for x in xs))
for nb in (0.0, 0.5, 2.0):
    rows = np.array([both(0.03, x, 0.5, nb) for x in xs]).T
    for name, row in (("shared ", rows[0]), ("private", rows[1])):
        print(f"  {nb:5}   {name}   " + "  ".join(f"{v:.4f}   " for v in row))
