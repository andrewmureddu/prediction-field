"""
alcore.py — Core continuous-monitoring + online Microprediction engine for Batch AL (MP2).

Implements:
  - AL1: Continuous mixed monitoring (lambda in [0, 1], omega=1) & closed-form fixed point
  - AL2: Coupled 4x4 (V_c, Sigma_mu) Kalman-Bucy cold-damping separation ODEs
  - AL3: Wiseman-Milburn direct Markovian p-eraser feedback with Cotton damping
  - AL4: Drifting-frequency exact symplectic slice stream, time-varying Kalman oracle,
         static misspecified Riccati, 7-crawler online Microprediction Crowd, Cotton RLS-AR(8)
  - AL5: Online James-Stein / Cotton EWMA adaptive feedback on thermal-burst p-eraser

Pure NumPy only (no scipy, no mpmath).
Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import numpy as np

R0 = 0.5
EPS = 0.05
LN2 = float(np.log(2.0))

OMEGA2 = np.array([
    [0.0, 1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
    [0.0, 0.0, -1.0, 0.0],
], dtype=float)

EX_S = np.array([0.0, 0.0, 1.0, 0.0], dtype=float)
EP_S = np.array([0.0, 0.0, 0.0, 1.0], dtype=float)


# ---------------------------------------------------------------------------
# Symplectic Gaussian utilities & pure-NumPy DOPRI5
# ---------------------------------------------------------------------------
def f_ent1(nu: float) -> float:
    t = 0.5 * (float(nu) - 1.0)
    if t <= 0.0:
        return 0.0
    return float(((1.0 + t) * np.log1p(t) - t * np.log(t)) / LN2)


def symp_eigs_2mode(V: np.ndarray):
    V = 0.5 * (V + V.T)
    Lc = np.linalg.cholesky(V)
    K = Lc.T @ OMEGA2 @ Lc
    nu = np.sort(np.abs(np.linalg.eigvalsh(1j * K)))[::2]
    return float(max(nu[0], 1.0)), float(max(nu[1], 1.0))


def I_QS(V: np.ndarray) -> float:
    V = 0.5 * (V + V.T)
    d0 = V[0, 0] * V[1, 1] - V[0, 1] * V[1, 0]
    d1 = V[2, 2] * V[3, 3] - V[2, 3] * V[3, 2]
    nu1, nu2 = symp_eigs_2mode(V)
    return f_ent1(np.sqrt(max(d0, 1.0))) + f_ent1(np.sqrt(max(d1, 1.0))) - f_ent1(nu1) - f_ent1(nu2)


def tmsv4(r: float = R0) -> np.ndarray:
    c = float(np.cosh(2.0 * r))
    s = float(np.sinh(2.0 * r))
    return np.array([
        [c, 0.0, s, 0.0],
        [0.0, c, 0.0, -s],
        [s, 0.0, c, 0.0],
        [0.0, -s, 0.0, c],
    ], dtype=float)


def purity_err(V: np.ndarray) -> float:
    return float(np.max(np.abs(V @ OMEGA2 @ V - OMEGA2)))


def bisect_root(fn, a: float, b: float, xtol: float = 1e-10, maxiter: int = 80) -> float:
    fa, fb = fn(a), fn(b)
    if fa == 0.0:
        return float(a)
    if fb == 0.0:
        return float(b)
    if fa * fb > 0.0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")
    lo, hi = float(a), float(b)
    for _ in range(maxiter):
        mid = 0.5 * (lo + hi)
        if hi - lo <= xtol:
            return mid
        fm = fn(mid)
        if fm == 0.0:
            return mid
        if fa * fm < 0.0:
            hi, fb = mid, fm
        else:
            lo, fa = mid, fm
    return 0.5 * (lo + hi)


def golden_max(fn, a: float, b: float, tol: float = 1e-9):
    phi = 0.5 * (np.sqrt(5.0) - 1.0)
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc, fd = fn(c), fn(d)
    while b - a > tol:
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = fn(d)
        else:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = fn(c)
    x = 0.5 * (a + b)
    return x, fn(x)


def dopri5(rhs, y0, t_eval, rtol: float = 1e-12, atol: float = 1e-14, max_step: float = 0.2):
    t_eval = np.atleast_1d(np.asarray(t_eval, dtype=float))
    order = np.argsort(t_eval)
    t_sorted = t_eval[order]
    out_sorted = np.empty((len(t_sorted), len(y0)), dtype=float)

    t = 0.0
    y = np.array(y0, dtype=float)
    k1 = rhs(t, y)
    h = max(1e-8, min(max_step, float(t_sorted[-1]) * 0.05 if t_sorted[-1] > 0 else max_step))

    for idx_out, t_tgt in enumerate(t_sorted):
        if t_tgt <= t + 1e-15:
            out_sorted[idx_out] = y
            continue
        while t < t_tgt - 1e-15:
            step = min(h, t_tgt - t, max_step)
            if step <= 0.0:
                break
            k2 = rhs(t + step * 0.2, y + step * (0.2 * k1))
            k3 = rhs(t + step * 0.3, y + step * (3.0 / 40.0 * k1 + 9.0 / 40.0 * k2))
            k4 = rhs(t + step * 0.8, y + step * (44.0 / 45.0 * k1 - 56.0 / 15.0 * k2 + 32.0 / 9.0 * k3))
            k5 = rhs(t + step * (8.0 / 9.0), y + step * (
                19372.0 / 6561.0 * k1 - 25360.0 / 2187.0 * k2 + 64448.0 / 6561.0 * k3 - 212.0 / 729.0 * k4
            ))
            k6 = rhs(t + step, y + step * (
                9017.0 / 3168.0 * k1 - 355.0 / 33.0 * k2 + 46732.0 / 5247.0 * k3
                + 49.0 / 176.0 * k4 - 5103.0 / 18656.0 * k5
            ))
            y5 = y + step * (
                35.0 / 384.0 * k1 + 500.0 / 1113.0 * k3 + 125.0 / 192.0 * k4
                - 2187.0 / 6784.0 * k5 + 11.0 / 84.0 * k6
            )
            k7 = rhs(t + step, y5)
            y4 = y + step * (
                5179.0 / 57600.0 * k1 + 7571.0 / 16695.0 * k3 + 393.0 / 640.0 * k4
                - 92097.0 / 339200.0 * k5 + 187.0 / 2100.0 * k6 + 1.0 / 40.0 * k7
            )
            scale = atol + rtol * np.maximum(np.abs(y), np.abs(y5))
            err = float(np.sqrt(np.mean(((y5 - y4) / scale) ** 2)))
            if err <= 1.0 or step <= 1e-14:
                t += step
                y = y5
                k1 = k7
                if step == h or err < 0.1:
                    fac = 5.0 if err == 0.0 else min(5.0, max(0.2, 0.9 * (err ** -0.2)))
                    h = min(max_step, step * fac)
            else:
                fac = max(0.1, min(0.5, 0.9 * (err ** -0.25)))
                h = step * fac
        out_sorted[idx_out] = y

    out = np.empty_like(out_sorted)
    out[order] = out_sorted
    return out


# ---------------------------------------------------------------------------
# AL1: Continuous mixed monitoring (lambda in [0, 1], omega > 0)
# ---------------------------------------------------------------------------
def mixed_ss_cf(lam: float, omega: float):
    """Exact closed-form ideal homodyne (alpha=0, nbar=0, eta_d=1) steady state V_SS*."""
    term = 4.0 * omega * omega - lam * lam
    u = 0.5 * (-term + np.sqrt(term * term + 16.0 * omega * omega))
    a = float(np.sqrt(u))
    b = float(a * (a - lam) / (2.0 * omega))
    d = float(a + a * b / omega)
    return a, b, d, np.array([[a, b], [b, d]], dtype=float)


def _riccati_rhs(lam: float, omega: float, nbar: float, kind: str, alpha: float, eta_d: float):
    v = 2.0 * nbar + 1.0
    A = np.zeros((4, 4), dtype=float)
    A[2, 2] = -0.5 * lam
    A[2, 3] = omega
    A[3, 2] = -omega
    A[3, 3] = -0.5 * lam
    D = np.diag([0.0, 0.0, lam * lam * v, v])
    ca, sa = float(np.cos(alpha)), float(np.sin(alpha))

    if kind == "un":
        def rhs(_t, y):
            V = y.reshape(4, 4)
            V = 0.5 * (V + V.T)
            return (A @ V + V @ A.T + D).ravel()
    elif kind == "hom":
        inv_veff = 1.0 / (2.0 * nbar + 1.0 / eta_d)

        def rhs(_t, y):
            V = y.reshape(4, 4)
            V = 0.5 * (V + V.T)
            ell = ca * (V[:, 2] - lam * v * EX_S) + sa * (lam * V[:, 3] - v * EP_S)
            return (A @ V + V @ A.T + D - inv_veff * np.outer(ell, ell)).ravel()
    else:
        raise ValueError(f"Unknown kind: {kind}")
    return rhs


def evolve_cov(t_eval, lam=0.0, omega=1.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=R0):
    t_eval = np.atleast_1d(np.asarray(t_eval, dtype=float))
    V0 = tmsv4(r)
    t_max = float(np.max(t_eval))
    if t_max <= 0.0:
        return np.repeat(V0[None, :, :], len(t_eval), axis=0)
    rhs = _riccati_rhs(lam, omega, nbar, kind, alpha, eta_d)
    max_step = min(0.15 / max(omega, 0.5), t_max / 10.0)
    ys = dopri5(rhs, V0.ravel(), t_eval, rtol=1e-12, atol=1e-14, max_step=max_step)
    out = ys.reshape(-1, 4, 4)
    return 0.5 * (out + np.swapaxes(out, 1, 2))


def find_t_screen_al(lam: float, omega: float = 1.0, alpha: float = 0.0, nbar: float = 0.0, eta_d: float = 1.0, eps: float = EPS):
    rhs = _riccati_rhs(lam, omega, nbar, "hom", alpha, eta_d)
    V0 = tmsv4(R0)
    grid = np.linspace(0.0, 20.0, 201)
    Vs = dopri5(rhs, V0.ravel(), grid, rtol=1e-11, atol=1e-13, max_step=0.1).reshape(-1, 4, 4)
    Is = np.array([I_QS(V) for V in Vs])
    below = np.where(Is <= eps)[0]
    if len(below) == 0:
        return None
    idx = int(below[0])
    t_lo, t_hi = float(grid[idx - 1]), float(grid[idx])
    V_lo = 0.5 * (Vs[idx - 1] + Vs[idx - 1].T)

    def f(t):
        if t <= t_lo:
            return I_QS(V_lo) - eps
        V = dopri5(rhs, V_lo.ravel(), [t - t_lo], rtol=1e-12, atol=1e-14, max_step=min(0.1, t - t_lo))[0].reshape(4, 4)
        return I_QS(V) - eps

    return bisect_root(f, t_lo, t_hi, xtol=1e-10)


def find_t_cross_al(lam: float, omega: float = 1.0, alpha: float = 0.0, nbar: float = 0.0, eta_d: float = 1.0, t_max: float = 40.0):
    rhs_c = _riccati_rhs(lam, omega, nbar, "hom", alpha, eta_d)
    rhs_u = _riccati_rhs(lam, omega, nbar, "un", alpha, eta_d)
    V0 = tmsv4(R0)
    grid = np.concatenate([np.array([1e-3, 1e-2, 0.05]), np.linspace(0.1, t_max, 400)])
    Vc = dopri5(rhs_c, V0.ravel(), grid, rtol=1e-11, atol=1e-13, max_step=0.1).reshape(-1, 4, 4)
    Vu = dopri5(rhs_u, V0.ravel(), grid, rtol=1e-11, atol=1e-13, max_step=0.1).reshape(-1, 4, 4)
    deltas = np.array([I_QS(c) - I_QS(u) for c, u in zip(Vc, Vu)])
    neg = np.where(deltas < 0.0)[0]
    if len(neg) == 0:
        return None, float(np.min(deltas))
    idx = int(neg[0])
    t_lo, t_hi = float(grid[idx - 1]), float(grid[idx])
    Vc_lo = 0.5 * (Vc[idx - 1] + Vc[idx - 1].T)
    Vu_lo = 0.5 * (Vu[idx - 1] + Vu[idx - 1].T)

    def f(t):
        if t <= t_lo:
            return I_QS(Vc_lo) - I_QS(Vu_lo)
        dt_l = t - t_lo
        vc = dopri5(rhs_c, Vc_lo.ravel(), [dt_l], rtol=1e-12, atol=1e-14, max_step=min(0.1, dt_l))[0].reshape(4, 4)
        vu = dopri5(rhs_u, Vu_lo.ravel(), [dt_l], rtol=1e-12, atol=1e-14, max_step=min(0.1, dt_l))[0].reshape(4, 4)
        return I_QS(vc) - I_QS(vu)

    return bisect_root(f, t_lo, t_hi, xtol=1e-10), float(np.min(deltas))


# ---------------------------------------------------------------------------
# AL2: Coupled Kalman-Bucy cold-damping feedback (separation principle)
# ---------------------------------------------------------------------------
def evolve_kalman_feedback(t_eval, g_fb: float, lam: float = 0.0, omega: float = 1.0, nbar: float = 0.0, alpha: float = 0.0, eta_d: float = 1.0, r: float = R0):
    """
    Solve coupled (V_c, Sigma_mu) ODEs for linear causal feedback u(t) = -g_fb * r_hat_S(t).
    Returns (V_c_arr, Sig_mu_arr, V_un_fb_arr) at t_eval.
    """
    v = 2.0 * nbar + 1.0
    inv_veff = 1.0 / (2.0 * nbar + 1.0 / eta_d)
    A = np.zeros((4, 4), dtype=float)
    A[2, 2] = -0.5 * lam
    A[2, 3] = omega
    A[3, 2] = -omega
    A[3, 3] = -0.5 * lam
    A_cl = A.copy()
    A_cl[2, 2] -= g_fb
    A_cl[3, 3] -= g_fb
    D = np.diag([0.0, 0.0, lam * lam * v, v])
    ca, sa = float(np.cos(alpha)), float(np.sin(alpha))

    def rhs(_t, y):
        Vc = y[:16].reshape(4, 4)
        Vc = 0.5 * (Vc + Vc.T)
        Sm = y[16:].reshape(4, 4)
        Sm = 0.5 * (Sm + Sm.T)
        ell = ca * (Vc[:, 2] - lam * v * EX_S) + sa * (lam * Vc[:, 3] - v * EP_S)
        innov = inv_veff * np.outer(ell, ell)
        dVc = A @ Vc + Vc @ A.T + D - innov
        dSm = A_cl @ Sm + Sm @ A_cl.T + innov
        return np.concatenate([dVc.ravel(), dSm.ravel()])

    t_eval = np.atleast_1d(np.asarray(t_eval, dtype=float))
    y0 = np.concatenate([tmsv4(r).ravel(), np.zeros(16, dtype=float)])
    max_step = min(0.08, 0.25 / max(g_fb, 1.0), float(np.max(t_eval)) / 10.0)
    ys = dopri5(rhs, y0, t_eval, rtol=1e-12, atol=1e-14, max_step=max_step)
    Vcs = ys[:, :16].reshape(-1, 4, 4)
    Sms = ys[:, 16:].reshape(-1, 4, 4)
    Vcs = 0.5 * (Vcs + np.swapaxes(Vcs, 1, 2))
    Sms = 0.5 * (Sms + np.swapaxes(Sms, 1, 2))
    return Vcs, Sms, Vcs + Sms


# ---------------------------------------------------------------------------
# AL3: Wiseman-Milburn direct Markovian p-eraser feedback
# ---------------------------------------------------------------------------
def evolve_wm_peraser(t_end: float, g_wm: float, eta_d: float, nbar: float = 0.0, omega: float = 1.0, r: float = R0):
    """Exact unconditional covariance V_un^WM(t_end) under direct p-eraser feedback dp_S = g dY."""
    v = 2.0 * nbar + 1.0
    d_pp = ((1.0 - g_wm) ** 2) * v + (g_wm ** 2) * ((1.0 - eta_d) / eta_d)
    A = np.zeros((4, 4), dtype=float)
    A[2, 3] = omega
    A[3, 2] = -omega
    D = np.diag([0.0, 0.0, 0.0, d_pp])

    def rhs(_t, y):
        V = y.reshape(4, 4)
        V = 0.5 * (V + V.T)
        return (A @ V + V @ A.T + D).ravel()

    y0 = tmsv4(r).ravel()
    V = dopri5(rhs, y0, [t_end], rtol=1e-12, atol=1e-14, max_step=0.1)[0].reshape(4, 4)
    return 0.5 * (V + V.T)


# ---------------------------------------------------------------------------
# AL4: Drifting-frequency discrete quantum slice stream & online crawlers
# ---------------------------------------------------------------------------
def simulate_drifting_stream(N: int = 1000, dt: float = 0.1, lam: float = 0.1, n_traj: int = 50, seed: int = 4304):
    """
    Exact symplectic slice simulation of drifting-frequency oscillator:
      omega_k = 1.0 + 0.7 * sin(2*pi*t_k / (N*dt)), lambda=0.1, nbar=0, eta_d=1.
    Returns (y_streams [n_traj x N], omegas [N]).
    """
    rng = np.random.default_rng(seed)
    ts = np.arange(1, N + 1) * dt
    omegas = 1.0 + 0.7 * np.sin(2.0 * np.pi * ts / (N * dt))

    theta = np.sqrt(lam * dt)
    ct = np.cos(theta)
    st = np.sin(theta)
    sl = np.sqrt(lam)
    b_x = -sl * st
    b_p = -st / sl
    h_x = st / sl

    # Start system in stationary-ish vacuum covariance I_2
    r_S = rng.normal(0.0, 1.0, size=(n_traj, 2))
    y_streams = np.empty((n_traj, N), dtype=float)

    for k in range(N):
        ang = omegas[k] * dt
        ca, sa = np.cos(ang), np.sin(ang)
        rx = ca * r_S[:, 0] + sa * r_S[:, 1]
        rp = -sa * r_S[:, 0] + ca * r_S[:, 1]
        ex = rng.normal(0.0, 1.0, size=n_traj)
        ep = rng.normal(0.0, 1.0, size=n_traj)
        y_streams[:, k] = h_x * rx + ct * ex
        r_S[:, 0] = ct * rx + b_x * ex
        r_S[:, 1] = ct * rp + b_p * ep

    return y_streams, omegas


def run_kalman_filter_stream(y_streams: np.ndarray, omega_seq: np.ndarray, dt: float = 0.1, lam: float = 0.1):
    """
    Exact discrete quantum Kalman filter for assumed frequency sequence omega_seq (length N).
    Vectorized across all trajectories (n_traj, N).
    Returns (yhat [n_traj, N], S_pred [N], z_stream [n_traj, N], nll [n_traj, N]).
    """
    n_traj, N = y_streams.shape
    theta = np.sqrt(lam * dt)
    ct = np.cos(theta)
    st = np.sin(theta)
    sl = np.sqrt(lam)
    h_x = st / sl
    B_cov = np.diag([lam * st * st, (st * st) / lam])

    m = np.zeros((n_traj, 2), dtype=float)
    P = np.eye(2, dtype=float)
    yhat = np.empty((n_traj, N), dtype=float)
    S_arr = np.empty(N, dtype=float)
    z_arr = np.empty((n_traj, N), dtype=float)
    nll = np.empty((n_traj, N), dtype=float)

    for k in range(N):
        ang = omega_seq[k] * dt
        ca, sa = np.cos(ang), np.sin(ang)
        R = np.array([[ca, sa], [-sa, ca]], dtype=float)
        m_pre = m @ R.T
        P_pre = R @ P @ R.T

        yp = h_x * m_pre[:, 0]
        S = (h_x * h_x) * P_pre[0, 0] + ct * ct
        cov_ry = np.array([
            ct * st * (P_pre[0, 0] / sl - sl),
            ct * st * (P_pre[1, 0] / sl),
        ], dtype=float)
        P_full = (ct * ct) * P_pre + B_cov
        K = cov_ry / S

        innov = y_streams[:, k] - yp
        yhat[:, k] = yp
        S_arr[k] = S
        z_arr[:, k] = innov / np.sqrt(S)
        nll[:, k] = 0.5 * (np.log(2.0 * np.pi * S) + (innov * innov) / S)

        m = ct * m_pre + np.outer(innov, K)
        P = P_full - np.outer(cov_ry, cov_ry) / S
        P = 0.5 * (P + P.T)

    return yhat, S_arr, z_arr, nll


def run_microprediction_crowd(y_streams: np.ndarray, omega_pool, dt: float = 0.1, lam: float = 0.1, beta: float = 0.96):
    """
    Live discounted Bayesian/Hedge ensemble over K fixed-omega Riccati crawlers.
    Returns crowd per-step NLL array [n_traj, N].
    """
    n_traj, N = y_streams.shape
    K = len(omega_pool)
    yh_all = np.empty((K, n_traj, N), dtype=float)
    S_all = np.empty((K, N), dtype=float)
    nll_all = np.empty((K, n_traj, N), dtype=float)
    for j, w in enumerate(omega_pool):
        yh, Sa, _, nl = run_kalman_filter_stream(y_streams, np.full(N, w), dt=dt, lam=lam)
        yh_all[j] = yh
        S_all[j] = Sa
        nll_all[j] = nl

    logw = np.zeros((K, n_traj), dtype=float)
    nll_crowd = np.empty((n_traj, N), dtype=float)
    for k in range(N):
        # Softmax weights strictly BEFORE observing y_k
        lw = logw - np.max(logw, axis=0, keepdims=True)
        w = np.exp(lw)
        w /= np.sum(w, axis=0, keepdims=True)  # (K, n_traj)
        yp_k = yh_all[:, :, k]                  # (K, n_traj)
        S_k = S_all[:, k : k + 1]               # (K, 1)
        mu_c = np.sum(w * yp_k, axis=0)         # (n_traj,)
        var_c = np.sum(w * (S_k + (yp_k - mu_c[None, :]) ** 2), axis=0)
        err = y_streams[:, k] - mu_c
        nll_crowd[:, k] = 0.5 * (np.log(2.0 * np.pi * var_c) + (err * err) / var_c)
        # Update discounted log-likelihood scores AFTER observing y_k
        logw = beta * logw - nll_all[:, :, k]

    return nll_crowd


def run_rls_ar_stream(y_streams: np.ndarray, gammas, p_lag: int = 8, lam_rls: float = 0.985, beta_v: float = 0.96, burn: int = 50):
    """
    Model-free online RLS-AR(p_lag) with forgetting factor lam_rls and Cotton damping gamma.
    Returns dict mapping gamma -> mean NLL (post burn-in) per trajectory [n_traj],
    plus memoryless baseline NLL per trajectory [n_traj].
    """
    n_traj, N = y_streams.shape
    gammas = np.asarray(gammas, dtype=float)
    n_g = len(gammas)
    nll_rls = np.zeros((n_g, n_traj), dtype=float)
    nll_mem = np.zeros(n_traj, dtype=float)

    for s in range(n_traj):
        y = y_streams[s]
        w = np.zeros(p_lag, dtype=float)
        P = 100.0 * np.eye(p_lag, dtype=float)
        v_rls = np.full(n_g, 1.5, dtype=float)
        v_mem = 1.5

        for k in range(p_lag, N):
            phi = y[k - p_lag : k][::-1]
            raw_pred = float(w @ phi)
            yk = float(y[k])

            # Causal NLL scoring BEFORE updates
            if k >= burn:
                preds = gammas * raw_pred
                errs = yk - preds
                nll_rls[:, s] += 0.5 * (np.log(2.0 * np.pi * v_rls) + (errs * errs) / v_rls)
                nll_mem[s] += 0.5 * (np.log(2.0 * np.pi * v_mem) + (yk * yk) / v_mem)

            # Update causal EWMA predictive variances
            errs_all = yk - gammas * raw_pred
            v_rls = np.maximum(beta_v * v_rls + (1.0 - beta_v) * (errs_all * errs_all), 1e-4)
            v_mem = max(beta_v * v_mem + (1.0 - beta_v) * (yk * yk), 1e-4)

            # Standard RLS update
            Pphi = P @ phi
            denom = lam_rls + float(phi @ Pphi)
            k_gain = Pphi / denom
            w = w + k_gain * (yk - raw_pred)
            P = (P - np.outer(k_gain, Pphi)) / lam_rls

    cnt = N - burn
    return nll_rls / cnt, nll_mem / cnt


# ---------------------------------------------------------------------------
# AL5: Online James-Stein / Cotton EWMA adaptive feedback on thermal burst
# ---------------------------------------------------------------------------
def evolve_peraser_schedule(g_seq: np.ndarray, nbar_seq: np.ndarray, eta_d: float = 0.4, omega: float = 1.0, dt: float = 0.005, r: float = R0) -> float:
    """
    Exact Strang-split 4x4 covariance evolution for p-eraser under causal gain schedule g_seq[k].
    Returns exact unconditional quantum mutual information I(Q:S(T)) in bits.
    """
    V = tmsv4(r)
    half = 0.5 * omega * dt
    ch, sh = np.cos(half), np.sin(half)
    R4 = np.eye(4, dtype=float)
    R4[2, 2], R4[2, 3] = ch, sh
    R4[3, 2], R4[3, 3] = -sh, ch
    R4T = R4.T
    sig_det2 = (1.0 - eta_d) / eta_d

    v_seq = 2.0 * nbar_seq + 1.0
    dpp_seq = ((1.0 - g_seq) ** 2) * v_seq + (g_seq ** 2) * sig_det2

    for dpp in dpp_seq:
        V = R4 @ V @ R4T
        V[3, 3] += dt * dpp
        V = R4 @ V @ R4T
    return I_QS(V)


def run_al5_thermal_burst(n_traj: int = 200, beta: float = 0.96, eta_d: float = 0.4, omega: float = 1.0, dt: float = 0.005, seed: int = 4305):
    """
    Thermal burst: nbar=0 for 600 slices (t in [0, 3.0)), nbar=5 for 100 slices (t in [3.0, 3.5]).
    Compares 5 static baselines, live causal James-Stein / Cotton EWMA, and time-varying oracle.
    """
    N_cold, N_hot = 600, 100
    N = N_cold + N_hot
    nbar_seq = np.concatenate([np.zeros(N_cold), np.full(N_hot, 5.0)])
    sig_det2 = (1.0 - eta_d) / eta_d
    veff_seq = 2.0 * nbar_seq + 1.0 / eta_d

    # Exact deterministic baselines
    g_oracle = (2.0 * nbar_seq + 1.0) / veff_seq
    g_const_star = float(np.sum(2.0 * nbar_seq + 1.0) / np.sum(veff_seq))  # 8.5 / 13.75 = 0.618182

    baselines = {
        "forget (g=0.00)": evolve_peraser_schedule(np.zeros(N), nbar_seq, eta_d, omega, dt),
        "naive  (g=1.00)": evolve_peraser_schedule(np.ones(N), nbar_seq, eta_d, omega, dt),
        "hot    (g=0.88)": evolve_peraser_schedule(np.full(N, 0.88), nbar_seq, eta_d, omega, dt),
        "cold   (g=0.40)": evolve_peraser_schedule(np.full(N, 0.40), nbar_seq, eta_d, omega, dt),
        "best_const (0.618)": evolve_peraser_schedule(np.full(N, g_const_star), nbar_seq, eta_d, omega, dt),
        "oracle (0.40->0.88)": evolve_peraser_schedule(g_oracle, nbar_seq, eta_d, omega, dt),
    }

    # Live zero-prior causal James-Stein / Cotton EWMA over n_traj trajectories
    rng = np.random.default_rng(seed)
    I_online = np.empty(n_traj, dtype=float)
    D_online = np.empty(n_traj, dtype=float)
    g_mean_cold = 0.0
    g_mean_hot_end = 0.0

    v_seq = 2.0 * nbar_seq + 1.0
    for s in range(n_traj):
        y = rng.normal(0.0, np.sqrt(veff_seq))
        vhat = 1.0 / eta_d  # initialize at vacuum detector floor 2.5
        g_seq = np.empty(N, dtype=float)
        for k in range(N):
            # Causal gain computed STRICTLY BEFORE seeing y[k]
            g_seq[k] = np.clip(1.0 - sig_det2 / max(vhat, 1e-6), 0.0, 1.0)
            vhat = beta * vhat + (1.0 - beta) * (y[k] * y[k])
        I_online[s] = evolve_peraser_schedule(g_seq, nbar_seq, eta_d, omega, dt)
        D_online[s] = float(np.sum(dt * (((1.0 - g_seq) ** 2) * v_seq + (g_seq ** 2) * sig_det2)))
        g_mean_cold += float(np.mean(g_seq[100:N_cold]))
        g_mean_hot_end += float(np.mean(g_seq[N_cold + 50 :]))

    return {
        "baselines": baselines,
        "g_const_star": g_const_star,
        "I_online_arr": I_online,
        "I_online_mean": float(np.mean(I_online)),
        "I_online_se": float(np.std(I_online, ddof=1) / np.sqrt(n_traj)),
        "D_online_mean": float(np.mean(D_online)),
        "g_mean_cold": g_mean_cold / n_traj,
        "g_mean_hot_end": g_mean_hot_end / n_traj,
    }
