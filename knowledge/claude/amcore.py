"""Core Gaussian quantum mechanics and Family-J classical readout solvers for Batch AM (§44).

Pure NumPy + Python stdlib only (no SciPy imports).
Conventions match `own_purifier.py` and `ocore.py`:
  - [x_j, p_k] = 2i delta_{jk}, vacuum variance = 1
  - Entropies in bits (log base 2), default r = 0.5, eps = 0.05 bits
"""

from __future__ import annotations

import math
import numpy as np


def ent_f(nu: np.ndarray | float) -> np.ndarray | float:
    """Bosonic von Neumann entropy g_bos(nu) in bits for symplectic eigenvalue(s) nu >= 1."""
    arr = np.asarray(nu, dtype=np.float64)
    scalar = arr.ndim == 0
    a = np.atleast_1d(arr)
    out = np.zeros_like(a)
    mask = a > 1.0 + 1e-15
    if np.any(mask):
        v = a[mask]
        xp = 0.5 * (v + 1.0)
        xm = 0.5 * (v - 1.0)
        out[mask] = xp * np.log2(xp) - xm * np.log2(xm)
    return float(out[0]) if scalar else out


def symp_eigs_xp(X: np.ndarray, P: np.ndarray, raw: bool = False) -> np.ndarray:
    """Symplectic eigenvalues of a block-diagonal (X, P) Gaussian covariance via Cholesky."""
    L = np.linalg.cholesky(X)
    M = L.T @ P @ L
    M = 0.5 * (M + M.T)
    w = np.linalg.eigvalsh(M)
    if raw:
        return np.sqrt(np.maximum(w, 0.0))
    return np.sqrt(np.maximum(w, 1.0))


def S_xp(X: np.ndarray, P: np.ndarray, idx: list[int] | None = None) -> float:
    """Von Neumann entropy in bits of marginal `idx` from (X, P) blocks."""
    if idx is not None:
        ix = np.ix_(idx, idx)
        X = X[ix]
        P = P[ix]
    if X.shape[0] == 1:
        nu = math.sqrt(max(1.0, float(X[0, 0] * P[0, 0])))
        return float(ent_f(nu))
    return float(np.sum(ent_f(symp_eigs_xp(X, P))))


def cmi_2mode_fast(Xc: np.ndarray, Pc: np.ndarray) -> float:
    """Fast cancellation-free I(Q : S') in bits for 2x2 decoupled (Xc, Pc) blocks."""
    nu0 = math.sqrt(max(1.0, float(Xc[0, 0] * Pc[0, 0])))
    nu1 = math.sqrt(max(1.0, float(Xc[1, 1] * Pc[1, 1])))

    # 2x2 Cholesky L of Xc: Xc = L @ L.T
    x00 = float(Xc[0, 0])
    x01 = float(Xc[0, 1])
    x11 = float(Xc[1, 1])
    l00 = math.sqrt(x00)
    l10 = x01 / l00
    l11_sq = x11 - l10 * l10
    l11 = math.sqrt(max(1e-30, l11_sq))

    p00 = float(Pc[0, 0])
    p01 = float(Pc[0, 1])
    p11 = float(Pc[1, 1])

    # Symmetric M = L.T @ Pc @ L
    m00 = l00 * l00 * p00 + 2.0 * l00 * l10 * p01 + l10 * l10 * p11
    m01 = l00 * l11 * p01 + l10 * l11 * p11
    m11 = l11 * l11 * p11

    tr = m00 + m11
    diff = m00 - m11
    disc = math.sqrt(diff * diff + 4.0 * m01 * m01)
    lam_p = max(1.0, 0.5 * (tr + disc))
    lam_m = max(1.0, 0.5 * (tr - disc))
    nup = math.sqrt(lam_p)
    num = math.sqrt(lam_m)
    return float(ent_f(nu0) + ent_f(nu1) - ent_f(nup) - ent_f(num))


def I0_empty(eta: float, nbar: float, r: float = 0.5) -> float:
    """Empty-fragment mutual information I(Q : S') in bits."""
    c = math.cosh(2.0 * r)
    s = math.sinh(2.0 * r)
    a = 2.0 * nbar + 1.0
    rt_eta = math.sqrt(max(0.0, eta))
    X = np.array(
        [
            [c, rt_eta * s],
            [rt_eta * s, eta * c + (1.0 - eta) * a],
        ],
        dtype=np.float64,
    )
    P = np.array(
        [
            [c, -rt_eta * s],
            [-rt_eta * s, eta * c + (1.0 - eta) * a],
        ],
        dtype=np.float64,
    )
    return cmi_2mode_fast(X, P)


def state_4mode(
    eta: float,
    w: float,
    alpha: float,
    nbar: float,
    r: float = 0.5,
    y: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Exact 4-mode (0:Q, 1:S', 2:F_k, 3:R_k^y) covariance blocks (X, P) and (tau_k, f_k)."""
    eta = float(np.clip(eta, 0.0, 1.0))
    w = float(np.clip(w, 0.0, max(0.0, 1.0 - eta)))
    alpha = float(np.clip(alpha, eta + w, 1.0))
    y = float(np.clip(y, 0.0, 1.0))

    c = math.cosh(2.0 * r)
    s = math.sinh(2.0 * r)
    a = 2.0 * nbar + 1.0
    sa = math.sqrt(max(0.0, a * a - 1.0))

    if alpha <= 1e-30:
        tau_k = 1.0
        f_k = 0.0
    else:
        tau_k = max(0.0, min(1.0, (alpha - w) / alpha))
        denom = alpha * (alpha - w)
        if denom <= 1e-30:
            f_k = 1.0 if w > 0.0 else 0.0
        else:
            f_k = (eta * w) / denom

    rt_eta = math.sqrt(eta)
    rt_w = math.sqrt(w)
    X = np.array(
        [
            [c, rt_eta * s, -rt_w * s, 0.0],
            [rt_eta * s, eta * c + (1.0 - eta) * a, -rt_eta * rt_w * (c - a), math.sqrt(max(0.0, f_k * y)) * sa],
            [-rt_w * s, -rt_eta * rt_w * (c - a), w * c + (1.0 - w) * a, math.sqrt(max(0.0, tau_k * y)) * sa],
            [0.0, math.sqrt(max(0.0, f_k * y)) * sa, math.sqrt(max(0.0, tau_k * y)) * sa, 1.0 + y * (a - 1.0)],
        ],
        dtype=np.float64,
    )
    d = np.array([-1.0, 1.0, 1.0, -1.0], dtype=np.float64)
    P = (X * d[:, None]) * d[None, :]
    return X, P, tau_k, f_k


def delta_4mode(
    eta: float,
    w: float,
    alpha: float,
    nbar: float,
    r: float = 0.5,
    y: float = 1.0,
) -> float:
    """Coherent quantum defect delta_q = I(Q : S' | F_k R_k^y) in bits."""
    if w <= 0.0 and y <= 0.0:
        return I0_empty(eta, nbar, r)
    X, P, _, _ = state_4mode(eta, w, alpha, nbar, r=r, y=y)
    return (
        S_xp(X, P, [0, 2, 3])
        + S_xp(X, P, [1, 2, 3])
        - S_xp(X, P, [2, 3])
        - S_xp(X, P, [0, 1, 2, 3])
    )


def delta_free_pos(
    eta: float,
    x: float,
    nbar: float,
    y: float,
    u: float,
    r: float = 0.5,
) -> float:
    """Defect at normalized share x in [0, 1] and normalized position u in [0, 1]."""
    x = float(np.clip(x, 0.0, 1.0))
    u = float(np.clip(u, 0.0, 1.0))
    w = x * (1.0 - eta)
    alpha = 1.0 - u * (1.0 - x) * (1.0 - eta)
    return delta_4mode(eta, w, alpha, nbar, r=r, y=y)


def _apply_bs_xp(X: np.ndarray, P: np.ndarray, i: int, j: int, tau: float) -> None:
    """In-place beam splitter on (X, P): mode_i' = sqrt(tau)*i + sqrt(1-tau)*j, mode_j' = -sqrt(1-tau)*i + sqrt(tau)*j."""
    ct = math.sqrt(tau)
    st = math.sqrt(1.0 - tau)
    for M in (X, P):
        ri = M[i, :].copy()
        rj = M[j, :].copy()
        M[i, :] = ct * ri + st * rj
        M[j, :] = -st * ri + ct * rj
        ci = M[:, i].copy()
        cj = M[:, j].copy()
        M[:, i] = ct * ci + st * cj
        M[:, j] = -st * ci + ct * cj


def chain_Nmode_xp(
    taus: list[float] | np.ndarray,
    k_pos: int,
    nbar: float,
    r: float = 0.5,
    y: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Explicit (2N + 3)-mode beam-splitter chain for k_pos in {1, ..., N}; returns 4-mode (X_sub, P_sub, delta)."""
    taus_arr = np.asarray(taus, dtype=np.float64)
    N = len(taus_arr)
    assert 1 <= k_pos <= N
    M_tot = 2 * N + 3
    X = np.eye(M_tot, dtype=np.float64)
    P = np.eye(M_tot, dtype=np.float64)

    c = math.cosh(2.0 * r)
    s = math.sinh(2.0 * r)
    X[0, 0] = X[1, 1] = P[0, 0] = P[1, 1] = c
    X[0, 1] = X[1, 0] = s
    P[0, 1] = P[1, 0] = -s

    a = 2.0 * nbar + 1.0
    sa = math.sqrt(max(0.0, a * a - 1.0))
    for j in range(1, N + 1):
        e_idx = 2 * j
        r_idx = 2 * j + 1
        X[e_idx, e_idx] = X[r_idx, r_idx] = P[e_idx, e_idx] = P[r_idx, r_idx] = a
        X[e_idx, r_idx] = X[r_idx, e_idx] = sa
        P[e_idx, r_idx] = P[r_idx, e_idx] = -sa

    # Sequential collisions of S (mode 1) with E_1, ..., E_N
    for j in range(1, N + 1):
        _apply_bs_xp(X, P, 1, 2 * j, float(taus_arr[j - 1]))

    # Attenuate purifier R_{k_pos} with vacuum ancilla (mode 2N + 2)
    _apply_bs_xp(X, P, 2 * k_pos + 1, 2 * N + 2, float(y))

    sub = [0, 1, 2 * k_pos, 2 * k_pos + 1]
    ix = np.ix_(sub, sub)
    X_sub = X[ix].copy()
    P_sub = P[ix].copy()
    delta = (
        S_xp(X_sub, P_sub, [0, 2, 3])
        + S_xp(X_sub, P_sub, [1, 2, 3])
        - S_xp(X_sub, P_sub, [2, 3])
        - S_xp(X_sub, P_sub, [0, 1, 2, 3])
    )
    return X_sub, P_sub, delta


def golden_min(fn, a: float, b: float, tol: float = 1e-9, max_iter: int = 55) -> tuple[float, float]:
    """Golden-section minimization on [a, b]."""
    gr = 0.5 * (math.sqrt(5.0) - 1.0)
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc = fn(c)
    fd = fn(d)
    for _ in range(max_iter):
        if abs(b - a) <= tol:
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fn(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fn(d)
    xm = 0.5 * (a + b)
    fm = fn(xm)
    if fc < fm:
        xm, fm = c, fc
    if fd < fm:
        xm, fm = d, fd
    return xm, fm


_X_GRID = np.unique(
    np.concatenate(
        [
            np.array([0.0]),
            np.geomspace(1e-5, 0.05, 25),
            np.linspace(0.05, 1.0, 96),
        ]
    )
)


def min_delta_free_x(
    eta: float,
    nbar: float,
    y: float,
    u: float,
    r: float = 0.5,
) -> tuple[float, float]:
    """Global minimum over x in [0, 1] of delta_free_pos(eta, x, nbar, y, u, r); returns (best_delta, best_x)."""
    fn = lambda xv: delta_free_pos(eta, xv, nbar, y, u, r=r)
    vals = np.array([fn(float(xv)) for xv in _X_GRID], dtype=np.float64)
    best_idx = int(np.argmin(vals))
    best_val = float(vals[best_idx])
    best_x = float(_X_GRID[best_idx])

    # Identify up to 3 candidate local minima brackets
    cand_indices = {best_idx, 0, len(_X_GRID) - 1}
    for i in range(1, len(_X_GRID) - 1):
        if vals[i] <= vals[i - 1] and vals[i] <= vals[i + 1]:
            cand_indices.add(i)
    sorted_cands = sorted(cand_indices, key=lambda i: vals[i])[:4]

    for idx in sorted_cands:
        lo = float(_X_GRID[max(0, idx - 1)])
        hi = float(_X_GRID[min(len(_X_GRID) - 1, idx + 1)])
        if hi > lo:
            xm, fm = golden_min(fn, lo, hi, tol=1e-9, max_iter=50)
            if fm < best_val:
                best_val = fm
                best_x = xm
    return best_val, best_x


def eta_star_empty(nbar: float, r: float = 0.5, eps: float = 0.05) -> float:
    """Empty-fragment threshold eta*_empty where I0(eta) = eps."""
    lo, hi = 0.0, 1.0 - 1e-15
    for _ in range(62):
        mid = 0.5 * (lo + hi)
        if I0_empty(mid, nbar, r) <= eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def eta_star_free_x(
    nbar: float,
    y: float,
    u: float,
    r: float = 0.5,
    eps: float = 0.05,
) -> tuple[float, float]:
    """Quantum holding threshold eta*_q(y, u) optimizing over free x in [0, 1]; returns (eta_star, x_at_star)."""
    eta0 = eta_star_empty(nbar, r=r, eps=eps)
    lo = max(1e-12, eta0 * 0.9999)
    hi = 1.0 - 1e-12
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        dm, _ = min_delta_free_x(mid, nbar, y, u, r=r)
        if dm <= eps:
            lo = mid
        else:
            hi = mid
    eta_s = 0.5 * (lo + hi)
    _, xs = min_delta_free_x(eta_s, nbar, y, u, r=r)
    return eta_s, xs


def yc_for_pos(
    nbar: float,
    u: float,
    r: float = 0.5,
    eps: float = 0.05,
    ext: float = 1.01,
) -> float:
    """Critical purifier share y_c(u) where min_x delta_q(ext * eta*_empty, x; y, u) = eps."""
    eta_target = ext * eta_star_empty(nbar, r=r, eps=eps)
    lo, hi = 0.0, 1.0
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        dm, _ = min_delta_free_x(eta_target, nbar, mid, u, r=r)
        if dm <= eps:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def equal_loss_params(eta: float, k_pos: int, N_modes: int) -> tuple[float, float]:
    """Return (w_k, alpha_k) for collision k_pos in {1, ..., N_modes} of an N-mode equal-loss bath."""
    w_k = (1.0 - eta) / float(N_modes)
    alpha_k = 1.0 - float(k_pos - 1) * w_k
    return w_k, alpha_k


def eta_star_fixed_q(
    nbar: float,
    y: float,
    k_pos: int,
    N_modes: int,
    r: float = 0.5,
    eps: float = 0.05,
) -> float:
    """Quantum holding threshold eta*_{q, k} on an N-mode equal-loss bath."""
    lo, hi = 1e-10, 1.0 - 1e-10
    for _ in range(54):
        mid = 0.5 * (lo + hi)
        wk, ak = equal_loss_params(mid, k_pos, N_modes)
        dm = delta_4mode(mid, wk, ak, nbar, r=r, y=y)
        if dm <= eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Classical Family-J Gaussian Readout (Addendum V §27.1)
# z1 = x_F - a_J x_R + n1,  z2 = p_F + b_J p_R + n2
# sigma_x = (|1 - a_J * b_J| + dsigma) * exp(-2 * s_J)
# sigma_p = (|1 - a_J * b_J| + dsigma) * exp(+2 * s_J),  dsigma >= 0
# ---------------------------------------------------------------------------


def delta_J_params(
    X: np.ndarray,
    P: np.ndarray,
    a_J: float,
    b_J: float,
    s_J: float = 0.0,
    dsigma: float = 0.0,
) -> float:
    """Conditional mutual information I(Q : S' | z1, z2) in bits for Family-J record."""
    ds = max(0.0, float(dsigma))
    s_clamped = float(np.clip(s_J, -8.5, 8.5))
    base_noise = abs(1.0 - a_J * b_J) + ds
    sig_x = base_noise * math.exp(-2.0 * s_clamped)
    sig_p = base_noise * math.exp(+2.0 * s_clamped)

    # X-quadrature rank-1 Schur update on (0:Q, 1:S')
    vx0 = float(X[0, 2] - a_J * X[0, 3])
    vx1 = float(X[1, 2] - a_J * X[1, 3])
    Dx = float(X[2, 2] - 2.0 * a_J * X[2, 3] + (a_J * a_J) * X[3, 3] + sig_x)

    # P-quadrature rank-1 Schur update on (0:Q, 1:S')
    vp0 = float(P[0, 2] + b_J * P[0, 3])
    vp1 = float(P[1, 2] + b_J * P[1, 3])
    Dp = float(P[2, 2] + 2.0 * b_J * P[2, 3] + (b_J * b_J) * P[3, 3] + sig_p)

    if Dx <= 1e-15 or Dp <= 1e-15:
        return 1e9

    inv_Dx = 1.0 / Dx
    Xc = np.array(
        [
            [X[0, 0] - vx0 * vx0 * inv_Dx, X[0, 1] - vx0 * vx1 * inv_Dx],
            [X[1, 0] - vx0 * vx1 * inv_Dx, X[1, 1] - vx1 * vx1 * inv_Dx],
        ],
        dtype=np.float64,
    )
    inv_Dp = 1.0 / Dp
    Pc = np.array(
        [
            [P[0, 0] - vp0 * vp0 * inv_Dp, P[0, 1] - vp0 * vp1 * inv_Dp],
            [P[1, 0] - vp0 * vp1 * inv_Dp, P[1, 1] - vp1 * vp1 * inv_Dp],
        ],
        dtype=np.float64,
    )
    return cmi_2mode_fast(Xc, Pc)


def delta_J_full_8x8(
    X: np.ndarray,
    P: np.ndarray,
    a_J: float,
    b_J: float,
    s_J: float = 0.0,
    dsigma: float = 0.0,
) -> float:
    """Full 8x8 xpxp-order symplectic Schur complement evaluation of Family-J (for Check AM0d)."""
    V = np.zeros((8, 8), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            V[2 * i, 2 * j] = X[i, j]
            V[2 * i + 1, 2 * j + 1] = P[i, j]

    # System modes (Q, S') = indices 0..3; Measured modes (F, R) = indices 4..7
    V_AA = V[:4, :4]
    V_AB = V[:4, 4:]
    V_BB = V[4:, 4:]

    # Linear map z = C r_B + n, r_B = (x_F, p_F, x_R, p_R)^T
    C = np.array(
        [
            [1.0, 0.0, -a_J, 0.0],
            [0.0, 1.0, 0.0, b_J],
        ],
        dtype=np.float64,
    )
    base_noise = abs(1.0 - a_J * b_J) + max(0.0, dsigma)
    Sigma_n = np.diag([base_noise * math.exp(-2.0 * s_J), base_noise * math.exp(2.0 * s_J)])

    M_zz = C @ V_BB @ C.T + Sigma_n
    K_cross = V_AB @ C.T
    V_cond = V_AA - K_cross @ np.linalg.solve(M_zz, K_cross.T)
    V_cond = 0.5 * (V_cond + V_cond.T)

    # Symplectic eigenvalues via |eigvals(i * Omega @ V)|
    def s_from_v(Vm: np.ndarray) -> float:
        n_m = Vm.shape[0] // 2
        Om = np.zeros((2 * n_m, 2 * n_m), dtype=np.float64)
        for m in range(n_m):
            Om[2 * m, 2 * m + 1] = 1.0
            Om[2 * m + 1, 2 * m] = -1.0
        ev = np.sort(np.abs(np.linalg.eigvals(1j * (Om @ Vm))))
        nus = ev[1::2]
        return float(np.sum(ent_f(np.maximum(1.0, nus))))

    return s_from_v(V_cond[:2, :2]) + s_from_v(V_cond[2:, 2:]) - s_from_v(V_cond)


def _nelder_mead(
    fn,
    x0: np.ndarray,
    step: np.ndarray,
    max_iter: int = 150,
    tol: float = 1e-11,
) -> tuple[np.ndarray, float]:
    """Pure-NumPy Nelder-Mead simplex minimizer; guaranteed <= fn(x0)."""
    n = len(x0)
    simplex = np.zeros((n + 1, n), dtype=np.float64)
    fvals = np.zeros(n + 1, dtype=np.float64)
    simplex[0] = x0.copy()
    fvals[0] = fn(simplex[0])
    for i in range(n):
        pt = x0.copy()
        pt[i] += step[i]
        simplex[i + 1] = pt
        fvals[i + 1] = fn(pt)

    for _ in range(max_iter):
        order = np.argsort(fvals)
        simplex = simplex[order]
        fvals = fvals[order]
        if fvals[-1] - fvals[0] < tol and np.max(np.abs(simplex[1:] - simplex[0])) < 1e-8:
            break
        centroid = np.mean(simplex[:-1], axis=0)
        xr = centroid + (centroid - simplex[-1])
        fr = fn(xr)
        if fvals[0] <= fr < fvals[-2]:
            simplex[-1], fvals[-1] = xr, fr
            continue
        if fr < fvals[0]:
            xe = centroid + 2.0 * (xr - centroid)
            fe = fn(xe)
            if fe < fr:
                simplex[-1], fvals[-1] = xe, fe
            else:
                simplex[-1], fvals[-1] = xr, fr
            continue
        xc = centroid + 0.5 * (simplex[-1] - centroid)
        fc = fn(xc)
        if fc < fvals[-1]:
            simplex[-1], fvals[-1] = xc, fc
            continue
        for i in range(1, n + 1):
            simplex[i] = simplex[0] + 0.5 * (simplex[i] - simplex[0])
            fvals[i] = fn(simplex[i])

    best_i = int(np.argmin(fvals))
    return simplex[best_i].copy(), float(fvals[best_i])


_KAPPA_GRID = np.unique(
    np.concatenate(
        [
            np.array([0.0]),
            np.linspace(0.1, 0.85, 16),
            np.linspace(0.86, 1.15, 61),
            np.linspace(1.2, 3.5, 24),
        ]
    )
)
_PAIR_GRID = np.linspace(0.5, 2.0, 31)
_NOISY_BELL_DS = np.array([0.0, 1e-4, 5e-4, 2e-3, 6.7e-3, 1.5e-2, 4e-2, 8e-2, 0.15])


def min_delta_J_state(X: np.ndarray, P: np.ndarray) -> tuple[float, tuple[float, float, float, float]]:
    """Minimize delta_J over full 4D Family-J (a_J, b_J, s_J, dsigma >= 0) for fixed 4-mode (X, P)."""
    best_val = delta_J_params(X, P, 1.0, 1.0, 0.0, 0.0)
    best_p = (1.0, 1.0, 0.0, 0.0)

    candidates: list[tuple[float, tuple[float, float, float, float]]] = [(best_val, best_p)]

    # 1. Isotropic minimal-noise EPR heterodynes (a = b = kappa, s = 0, dsigma = 0)
    for kap in _KAPPA_GRID:
        kf = float(kap)
        v = delta_J_params(X, P, kf, kf, 0.0, 0.0)
        candidates.append((v, (kf, kf, 0.0, 0.0)))

    # 2. Noisy Bell / plateau valley (a = b around 1, dsigma > 0)
    for kap in (0.985, 0.995, 0.997, 1.0, 1.005, 1.015):
        for ds in _NOISY_BELL_DS:
            v = delta_J_params(X, P, kap, kap, 0.0, float(ds))
            candidates.append((v, (kap, kap, 0.0, float(ds))))

    # 3. Zero-noise pair records (b = 1/a)
    for a_p in _PAIR_GRID:
        af = float(a_p)
        bf = 1.0 / af
        v = delta_J_params(X, P, af, bf, 0.0, 0.0)
        candidates.append((v, (af, bf, 0.0, 0.0)))

    # 4. Homodyne limit (s = 8.0) and F-only heterodyne (a = b = 0)
    for kap in (0.0, 0.5, 0.8, 1.0, 1.25):
        v = delta_J_params(X, P, kap, kap, 8.0, 0.0)
        candidates.append((v, (kap, kap, 8.0, 0.0)))

    candidates.sort(key=lambda t: t[0])
    best_val, best_p = candidates[0]

    # Polish top 3 isotropic/anisotropic seeds with 2D isotropic (kappa, sqrt_dsigma)
    def fn_2d(z: np.ndarray) -> float:
        kap = float(z[0])
        ds = float(z[1] * z[1])
        return delta_J_params(X, P, kap, kap, 0.0, ds)

    for _, (a0, b0, s0, ds0) in candidates[:3]:
        if abs(a0 - b0) < 1e-6 and abs(s0) < 1e-6:
            z0 = np.array([a0, math.sqrt(max(0.0, ds0))], dtype=np.float64)
            zm, fm = _nelder_mead(fn_2d, z0, np.array([0.015, 0.02]), max_iter=120, tol=1e-12)
            if fm < best_val:
                best_val = fm
                best_p = (float(zm[0]), float(zm[0]), 0.0, float(zm[1] * zm[1]))

    # Polish best overall + best anisotropic seed in full 4D (a_J, b_J, s_J, sqrt_dsigma)
    def fn_4d(z: np.ndarray) -> float:
        s_c = float(np.clip(z[2], -8.5, 8.5))
        if abs(z[2]) > 8.5:
            return 1e6 + abs(z[2])
        return delta_J_params(X, P, float(z[0]), float(z[1]), s_c, float(z[3] * z[3]))

    seeds_4d = [best_p]
    for _, p_cand in candidates[:8]:
        if abs(p_cand[0] - p_cand[1]) > 1e-4 or abs(p_cand[2]) > 1e-4:
            seeds_4d.append(p_cand)
            break

    for a0, b0, s0, ds0 in seeds_4d:
        z0 = np.array([a0, b0, s0, math.sqrt(max(0.0, ds0))], dtype=np.float64)
        zm, fm = _nelder_mead(fn_4d, z0, np.array([0.015, 0.015, 0.05, 0.02]), max_iter=140, tol=1e-12)
        if fm < best_val:
            best_val = fm
            best_p = (float(zm[0]), float(zm[1]), float(np.clip(zm[2], -8.5, 8.5)), float(zm[3] * zm[3]))

    return best_val, best_p


def eta_star_fixed_J(
    nbar: float,
    y: float,
    k_pos: int,
    N_modes: int,
    r: float = 0.5,
    eps: float = 0.05,
) -> tuple[float, tuple[float, float, float, float]]:
    """Classical Family-J threshold eta*_{J, k} on an N-mode equal-loss bath."""
    lo, hi = 1e-10, 1.0 - 1e-10
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        wk, ak = equal_loss_params(mid, k_pos, N_modes)
        X, P, _, _ = state_4mode(mid, wk, ak, nbar, r=r, y=y)
        dm, _ = min_delta_J_state(X, P)
        if dm <= eps:
            lo = mid
        else:
            hi = mid
    eta_s = 0.5 * (lo + hi)
    wk, ak = equal_loss_params(eta_s, k_pos, N_modes)
    X, P, _, _ = state_4mode(eta_s, wk, ak, nbar, r=r, y=y)
    _, best_p = min_delta_J_state(X, P)
    return eta_s, best_p


def min_delta_J_free_x(
    eta: float,
    nbar: float,
    y: float = 1.0,
    u: float = 1.0,
    r: float = 0.5,
) -> tuple[float, float, tuple[float, float, float, float]]:
    """Minimize delta_J over free share x in [0, 1] and Family-J parameters (for Check AM0d)."""
    xs_coarse = np.unique(np.concatenate([np.linspace(0.05, 0.95, 19), np.linspace(0.96, 1.0, 9)]))

    def eval_x(xv: float) -> tuple[float, tuple[float, float, float, float]]:
        xf = float(np.clip(xv, 0.0, 1.0))
        w = xf * (1.0 - eta)
        alpha = 1.0 - u * (1.0 - xf) * (1.0 - eta)
        X, P, _, _ = state_4mode(eta, w, alpha, nbar, r=r, y=y)
        return min_delta_J_state(X, P)

    best_val = 1e9
    best_x = 1.0
    best_p = (1.0, 1.0, 0.0, 0.0)
    vals = []
    for xv in xs_coarse:
        v, p = eval_x(float(xv))
        vals.append(v)
        if v < best_val:
            best_val, best_x, best_p = v, float(xv), p

    idx = int(np.argmin(vals))
    lo = float(xs_coarse[max(0, idx - 1)])
    hi = float(xs_coarse[min(len(xs_coarse) - 1, idx + 1)])
    if hi > lo:
        xm, fm = golden_min(lambda z: eval_x(z)[0], lo, hi, tol=1e-5, max_iter=25)
        if fm <= best_val:
            best_val, best_p = eval_x(xm)
            best_x = xm
    return best_val, best_x, best_p


def eta_star_Bell_free_x(
    nbar: float,
    y: float = 1.0,
    u: float = 1.0,
    r: float = 0.5,
    eps: float = 0.05,
) -> float:
    """Bell (a_J = b_J = 1, s_J = 0, dsigma = 0) threshold optimizing over free x in [0, 1]."""

    def min_bell_x(eta_v: float) -> float:
        def fn(xv: float) -> float:
            w = xv * (1.0 - eta_v)
            alpha = 1.0 - u * (1.0 - xv) * (1.0 - eta_v)
            X, P, _, _ = state_4mode(eta_v, w, alpha, nbar, r=r, y=y)
            return delta_J_params(X, P, 1.0, 1.0, 0.0, 0.0)

        grid = np.linspace(0.0, 1.0, 41)
        gvals = [fn(float(z)) for z in grid]
        i = int(np.argmin(gvals))
        _, fm = golden_min(fn, float(grid[max(0, i - 1)]), float(grid[min(40, i + 1)]), tol=1e-7, max_iter=35)
        return min(fm, gvals[i])

    lo = eta_star_empty(nbar, r=r, eps=eps) * 0.9999
    hi = 1.0 - 1e-10
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if min_bell_x(mid) <= eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def eta_star_J_free_x(
    nbar: float,
    y: float = 1.0,
    u: float = 1.0,
    r: float = 0.5,
    eps: float = 0.05,
) -> float:
    """Full Family-J threshold optimizing over free x in [0, 1] (for Check AM0d)."""
    lo = eta_star_empty(nbar, r=r, eps=eps) * 0.9999
    hi = 1.0 - 1e-10
    for _ in range(38):
        mid = 0.5 * (lo + hi)
        dm, _, _ = min_delta_J_free_x(mid, nbar, y=y, u=u, r=r)
        if dm <= eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
