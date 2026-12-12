"""
Core 3-mode collective reduction and solvers for Batch AI: mixed collisions in a thermal environment.
Author: Gemini 4 Neon (Antigravity), 2026-12-12.
Predictions: predictions_gauss_ai.md (SHA-256 dea4290bd2e3b57c..., commit 0aba838).
"""
import numpy as np
from scipy.optimize import minimize_scalar, brentq

R0 = 0.5
EPS = 0.05


def f_ent(nu):
    """Bosonic entropy g(nu) in bits for symplectic eigenvalue(s) nu >= 1."""
    arr = np.atleast_1d(np.asarray(nu, dtype=float))
    t = np.maximum((arr - 1.0) * 0.5, 0.0)
    out = (1.0 + t) * np.log2(1.0 + t)
    nz = t > 0.0
    out[nz] -= t[nz] * np.log2(t[nz])
    return out


def f1(nu):
    return float(f_ent(nu)[0])


def _symp_eigs_xp(Wx, Wp):
    """Symplectic eigenvalues of block-diagonal covariance Wx (+) Wp, balanced for conditioning."""
    m = Wx.shape[0]
    if m == 0:
        return np.array([], dtype=float)
    if m == 1:
        return np.array([np.sqrt(max(float(Wx[0, 0] * Wp[0, 0]), 1.0))])
    if m == 2:
        dx = Wx[0, 0] * Wx[1, 1] - Wx[0, 1] * Wx[1, 0]
        dp = Wp[0, 0] * Wp[1, 1] - Wp[0, 1] * Wp[1, 0]
        det = max(dx * dp, 1.0)
        tr = Wx[0, 0] * Wp[0, 0] + Wx[1, 1] * Wp[1, 1] + 2.0 * Wx[0, 1] * Wp[0, 1]
        disc = max(tr * tr - 4.0 * det, 0.0)
        l1 = 0.5 * (tr + np.sqrt(disc))
        l2 = det / l1 if l1 > 0.0 else 1.0
        return np.sqrt(np.maximum([l1, l2], 1.0))
    # General m >= 3: diagonal symplectic balancing before Cholesky
    d = np.power(np.maximum(np.diag(Wp), 1e-300) / np.maximum(np.diag(Wx), 1e-300), 0.25)
    Bx = (d[:, None] * Wx) * d[None, :]
    Bp = (Wp / d[:, None]) / d[None, :]
    Lx = np.linalg.cholesky(Bx)
    M = Lx.T @ Bp @ Lx
    M = 0.5 * (M + M.T)
    eigs = np.linalg.eigvalsh(M)
    return np.sqrt(np.maximum(eigs, 1.0))


def S_xp(Wx, Wp, modes):
    if len(modes) == 0:
        return 0.0
    ix = np.ix_(modes, modes)
    return float(f_ent(_symp_eigs_xp(Wx[ix], Wp[ix])).sum())


def coll_blocks(lam, G_tot, x, nbar=0.0, r=R0):
    """
    Exact 3-mode (Q, S', F_coll) covariance blocks (Wx, Wp) in original quadratures.
    For lam > 0: eta = exp(-lam * G_tot), G_eff = (1 - eta)/lam.
    For lam == 0: eta = 1, G_eff = G_tot (exact QND).
    """
    c = float(np.cosh(2.0 * r))
    s = float(np.sinh(2.0 * r))
    v = 2.0 * nbar + 1.0
    if lam == 0.0:
        eta = 1.0
        G_eff = float(G_tot)
    else:
        u = lam * G_tot
        eta = float(np.exp(-u))
        G_eff = float(-np.expm1(-u) / lam)
    return coll_blocks_eta(lam, eta, G_eff, x, nbar=nbar, r=r, c=c, s=s, v=v)


def coll_blocks_eta(lam, eta, G_eff, x, nbar=0.0, r=R0, c=None, s=None, v=None):
    if c is None:
        c = float(np.cosh(2.0 * r))
        s = float(np.sinh(2.0 * r))
        v = 2.0 * nbar + 1.0
    G_F = float(x) * G_eff
    sq_eta = np.sqrt(max(eta, 0.0))
    sq_GF = np.sqrt(max(G_F, 0.0))
    sq_eGF = np.sqrt(max(eta * G_F, 0.0))

    Wx = np.array([
        [c, s * sq_eta, s * sq_GF],
        [s * sq_eta, c * eta + lam * lam * v * G_eff, (c - lam * v) * sq_eGF],
        [s * sq_GF, (c - lam * v) * sq_eGF, v + (c - lam * v) * G_F],
    ], dtype=float)

    Wp = np.array([
        [c, -s * sq_eta, -s * lam * sq_GF],
        [-s * sq_eta, c * eta + v * G_eff, (lam * c - v) * sq_eGF],
        [-s * lam * sq_GF, (lam * c - v) * sq_eGF, v * (1.0 - lam * G_F) + lam * lam * c * G_F],
    ], dtype=float)
    return Wx, Wp


def I_tr_from_G(lam, G_tot, nbar=0.0, r=R0):
    Wx, Wp = coll_blocks(lam, G_tot, 0.0, nbar=nbar, r=r)
    return S_xp(Wx, Wp, [0]) + S_xp(Wx, Wp, [1]) - S_xp(Wx, Wp, [0, 1])


def Ic2_from_G(lam, G_tot, nbar=0.0, r=R0):
    Wx, Wp = coll_blocks(lam, G_tot, 0.0, nbar=nbar, r=r)
    s0 = S_xp(Wx, Wp, [0])
    s1 = S_xp(Wx, Wp, [1])
    s01 = S_xp(Wx, Wp, [0, 1])
    return 2.0 * max(s0 - s01, s1 - s01, 0.0)


def delta_from_G(lam, G_tot, x, nbar=0.0, r=R0):
    if x <= 0.0:
        return I_tr_from_G(lam, G_tot, nbar=nbar, r=r)
    Wx, Wp = coll_blocks(lam, G_tot, x, nbar=nbar, r=r)
    return (
        S_xp(Wx, Wp, [0, 2])
        + S_xp(Wx, Wp, [1, 2])
        - S_xp(Wx, Wp, [2])
        - S_xp(Wx, Wp, [0, 1, 2])
    )


def delta_from_eta(lam, eta, x, nbar=0.0, r=R0):
    assert lam > 0.0
    G_eff = (1.0 - eta) / lam
    if x <= 0.0:
        Wx, Wp = coll_blocks_eta(lam, eta, G_eff, 0.0, nbar=nbar, r=r)
        return S_xp(Wx, Wp, [0]) + S_xp(Wx, Wp, [1]) - S_xp(Wx, Wp, [0, 1])
    Wx, Wp = coll_blocks_eta(lam, eta, G_eff, x, nbar=nbar, r=r)
    return (
        S_xp(Wx, Wp, [0, 2])
        + S_xp(Wx, Wp, [1, 2])
        - S_xp(Wx, Wp, [2])
        - S_xp(Wx, Wp, [0, 1, 2])
    )


def min_delta_G(lam, G_tot, nbar=0.0, r=R0, ngrid=81):
    """Global minimum over x in [0, 1] of delta(lam, G_tot, x; nbar, r)."""
    # Dense grid including near 0 and near 1 to catch interior or boundary minima reliably
    grid = np.unique(np.concatenate([
        np.linspace(0.0, 1.0, ngrid),
        np.array([1e-5, 1e-4, 1e-3, 5e-3, 1e-2, 0.99, 0.995, 0.999, 0.9999]),
    ]))
    vals = np.array([delta_from_G(lam, G_tot, float(x), nbar=nbar, r=r) for x in grid])
    best_i = int(np.argmin(vals))
    best_val = float(vals[best_i])
    best_x = float(grid[best_i])
    # Refine around lowest 2 local basins
    cand_indices = {best_i}
    for i in range(1, len(grid) - 1):
        if vals[i] <= vals[i - 1] and vals[i] <= vals[i + 1]:
            cand_indices.add(i)
    for i in cand_indices:
        lo = float(grid[max(i - 1, 0)])
        hi = float(grid[min(i + 1, len(grid) - 1)])
        if hi > lo:
            res = minimize_scalar(
                lambda xx: delta_from_G(lam, G_tot, float(xx), nbar=nbar, r=r),
                bounds=(lo, hi),
                method="bounded",
                options={"xatol": 1e-11},
            )
            if res.fun < best_val:
                best_val = float(res.fun)
                best_x = float(res.x)
    # Explicit endpoint check at x = 0 (clean corner)
    v0 = float(vals[0])
    if v0 <= best_val:
        best_val, best_x = v0, 0.0
    return best_val, best_x


def threshold_empty_G(lam, nbar=0.0, eps=EPS, r=R0):
    """Find G_tot where I_tr(lam, G_tot) == eps (requires lam > 0)."""
    assert lam > 0.0
    # Bracket in G_tot = ln(1/eta)/lam
    lo = 0.0
    hi = 1.0 / lam
    while I_tr_from_G(lam, hi, nbar=nbar, r=r) > eps:
        lo = hi
        hi *= 2.0
    G_star = brentq(lambda g: I_tr_from_G(lam, g, nbar=nbar, r=r) - eps, lo, hi, xtol=1e-12, rtol=1e-12)
    eta_star = float(np.exp(-lam * G_star))
    return float(G_star), eta_star


def threshold_any_G(lam, nbar=0.0, eps=EPS, r=R0):
    """Find smallest G_tot where min_x delta(lam, G_tot, x) <= eps."""
    # Upper bracket: if lam > 0, empty threshold is a guaranteed upper bound!
    if lam > 0.0:
        G_emp, _ = threshold_empty_G(lam, nbar=nbar, eps=eps, r=r)
        # Check if empty already achieves minimum (dead zone)
        m_emp, x_emp = min_delta_G(lam, G_emp, nbar=nbar, r=r)
        if m_emp >= eps - 1e-12:
            eta_emp = float(np.exp(-lam * G_emp))
            return G_emp, eta_emp, 0.0, I_tr_from_G(lam, G_emp, nbar=nbar, r=r)
        lo, hi = 0.0, G_emp
        # Verify hi screens
        assert m_emp < eps
    else:
        lo, hi = 1.0, 20.0
        while min_delta_G(0.0, hi, nbar=nbar, r=r)[0] > eps:
            lo = hi
            hi *= 2.0
    # Bisection on G_tot (monotone decreasing in G_tot)
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if min_delta_G(lam, mid, nbar=nbar, r=r)[0] <= eps:
            hi = mid
        else:
            lo = mid
    G_star = 0.5 * (lo + hi)
    _, x_star = min_delta_G(lam, G_star, nbar=nbar, r=r)
    eta_star = float(np.exp(-lam * G_star)) if lam > 0.0 else 1.0
    Itr = I_tr_from_G(lam, G_star, nbar=nbar, r=r)
    return float(G_star), eta_star, float(x_star), float(Itr)


# ---- High-temperature limit model delta_inf(Lambda, eta, wF) = h(wF) - h(eta + wF)
def h_inf(u, Lam, r=R0):
    c = float(np.cosh(2.0 * r))
    s2 = c * c - 1.0
    z = u / (Lam + (c - Lam) * u)
    nu2 = max(c * c - c * s2 * z, 1.0)
    return f1(np.sqrt(nu2))


def delta_inf(Lam, eta, x, r=R0):
    wF = x * (1.0 - eta)
    return h_inf(wF, Lam, r=r) - h_inf(eta + wF, Lam, r=r)


def min_delta_inf(Lam, eta, r=R0):
    grid = np.unique(np.concatenate([
        np.linspace(0.0, 1.0, 101),
        np.array([1e-5, 1e-4, 1e-3, 1e-2, 0.99, 0.995, 0.999, 0.9999]),
    ]))
    vals = np.array([delta_inf(Lam, eta, float(x), r=r) for x in grid])
    i = int(np.argmin(vals))
    best_val, best_x = float(vals[i]), float(grid[i])
    lo = float(grid[max(i - 1, 0)])
    hi = float(grid[min(i + 1, len(grid) - 1)])
    if hi > lo:
        res = minimize_scalar(
            lambda xx: delta_inf(Lam, eta, float(xx), r=r),
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": 1e-12},
        )
        if res.fun < best_val:
            best_val, best_x = float(res.fun), float(res.x)
    return best_val, best_x


def lambda_c_inf(eps=EPS, r=R0, I_target=0.5):
    """Solve for Lambda_c in the exact v -> inf limit: I_tr_inf = I_target and min_x delta_inf = eps."""
    c = float(np.cosh(2.0 * r))
    s2 = c * c - 1.0
    fc = f1(c)
    # Solve f(nu_t) = fc - I_target
    nu_t = brentq(lambda nu: f1(nu) - (fc - I_target), 1.0 + 1e-12, c, xtol=1e-13)
    z_t = (c * c - nu_t * nu_t) / (c * s2)
    # From z_t = eta / (Lam + (c - Lam) eta) -> eta = Lam * z_t / (1 - (c - Lam) * z_t)
    # Wait: eta / (1 - eta) = Lam * z_t / (1 - c * z_t)
    ratio = z_t / (1.0 - c * z_t)

    def resid(Lam):
        eta = (ratio * Lam) / (1.0 + ratio * Lam)
        m, _ = min_delta_inf(Lam, eta, r=r)
        return m - eps

    Lam_star = brentq(resid, 0.01, 0.8, xtol=1e-12)
    eta_star = (ratio * Lam_star) / (1.0 + ratio * Lam_star)
    m_star, x_star = min_delta_inf(Lam_star, eta_star, r=r)
    return float(Lam_star), float(eta_star), float(x_star), float(m_star)


def lambda_dead_cf(r=R0):
    c = float(np.cosh(2.0 * r))
    return (3.0 * c * c + 1.0) / (4.0 * c) - 1.0 / (4.0 * np.log(1.0 / np.tanh(r)))
