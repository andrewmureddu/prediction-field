"""
Core continuous-time Riccati / Lyapunov ODE machinery for Batch AJ:
continuous diffusive Gaussian monitoring of a harmonic oscillator.
Pure-NumPy DOPRI5 (adaptive RK45) + bisection (no scipy.integrate/optimize dependency).
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
Predictions: predictions_gauss_aj.md (SHA-256 58f220718973c9b8..., commit 80b8e3f).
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


def bisect_root(fn, a, b, xtol=1e-11, maxiter=80):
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


def dopri5_integrate(rhs, y0, t_eval, rtol=1e-12, atol=1e-14, max_step=0.25):
    """Adaptive Dormand-Prince 5(4) integrator landing exactly on every sorted t in t_eval."""
    t_eval = np.atleast_1d(np.asarray(t_eval, dtype=float))
    order = np.argsort(t_eval)
    t_sorted = t_eval[order]
    out_sorted = np.empty((len(t_sorted), len(y0)), dtype=float)

    t = 0.0
    y = np.array(y0, dtype=float)
    k1 = rhs(t, y)
    h = min(max_step, float(t_sorted[-1]) * 0.05 if t_sorted[-1] > 0 else max_step)
    h = max(h, 1e-8)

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


def f_ent1(nu):
    """Accurate single-mode bosonic entropy g(nu) in bits for nu >= 1 (uses log1p near nu = 1)."""
    t = 0.5 * (float(nu) - 1.0)
    if t <= 0.0:
        return 0.0
    return ((1.0 + t) * np.log1p(t) - t * np.log(t)) / LN2


def symp_eigs_2mode(V):
    """Exact symplectic eigenvalues (nu1 <= nu2) of a 4x4 covariance matrix via Cholesky + eigvalsh
    (avoids sqrt(discriminant) cancellation when nu1 == nu2 == 1 on pure states)."""
    V = 0.5 * (V + V.T)
    Lc = np.linalg.cholesky(V)
    K = Lc.T @ OMEGA2 @ Lc
    nu = np.sort(np.abs(np.linalg.eigvalsh(1j * K)))[::2]
    return float(max(nu[0], 1.0)), float(max(nu[1], 1.0))


def S_mode(V, m):
    B = V[2 * m:2 * m + 2, 2 * m:2 * m + 2]
    det = B[0, 0] * B[1, 1] - B[0, 1] * B[1, 0]
    return f_ent1(np.sqrt(max(det, 1.0)))


def I_QS(V):
    s0 = S_mode(V, 0)
    s1 = S_mode(V, 1)
    nu1, nu2 = symp_eigs_2mode(V)
    return s0 + s1 - f_ent1(nu1) - f_ent1(nu2)


def tmsv4(r=R0):
    c = float(np.cosh(2.0 * r))
    s = float(np.sinh(2.0 * r))
    return np.array([
        [c, 0.0, s, 0.0],
        [0.0, c, 0.0, -s],
        [s, 0.0, c, 0.0],
        [0.0, -s, 0.0, c],
    ], dtype=float)


def purity_err(V):
    return float(np.max(np.abs(V @ OMEGA2 @ V - OMEGA2)))


def _make_rhs(lam, omega, nbar, kind, alpha, eta_d):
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
    elif kind == "het":
        inv_vhet = 1.0 / (2.0 * nbar + 2.0 / eta_d)

        def rhs(_t, y):
            V = y.reshape(4, 4)
            V = 0.5 * (V + V.T)
            l0 = V[:, 2] - lam * v * EX_S
            l1 = lam * V[:, 3] - v * EP_S
            return (A @ V + V @ A.T + D - inv_vhet * (np.outer(l0, l0) + np.outer(l1, l1))).ravel()
    else:
        raise ValueError(f"Unknown kind: {kind}")
    return rhs


def evolve_cov(t_eval, lam=0.0, omega=0.0, nbar=0.0, kind="un", alpha=0.0, eta_d=1.0, r=R0,
               rtol=1e-12, atol=1e-14):
    t_eval = np.atleast_1d(np.asarray(t_eval, dtype=float))
    t_max = float(np.max(t_eval))
    V0 = tmsv4(r)
    if t_max == 0.0:
        return np.repeat(V0[None, :, :], len(t_eval), axis=0)
    rhs = _make_rhs(lam, omega, nbar, kind, alpha, eta_d)
    max_step = min(0.2 / max(omega, 0.5), t_max / 10.0)
    ys = dopri5_integrate(rhs, V0.ravel(), t_eval, rtol=rtol, atol=atol, max_step=max_step)
    out = ys.reshape(-1, 4, 4)
    return 0.5 * (out + np.swapaxes(out, 1, 2))


def evolve_single(t, **kwargs):
    return evolve_cov([t], **kwargs)[0]


def delta_at(t, lam=0.0, omega=0.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=R0, rtol=1e-12, atol=1e-14):
    V_un = evolve_single(t, lam=lam, omega=omega, nbar=nbar, kind="un", r=r, rtol=rtol, atol=atol)
    V_c = evolve_single(t, lam=lam, omega=omega, nbar=nbar, kind=kind, alpha=alpha, eta_d=eta_d, r=r, rtol=rtol, atol=atol)
    return I_QS(V_c) - I_QS(V_un), I_QS(V_c), I_QS(V_un)


def find_t_screen(lam=0.0, omega=0.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0, r=R0, eps=EPS, t_cap=200.0):
    """Find first t > 0 where I_c(t) <= eps via adaptive doubling + bisection from the left bracket."""
    rhs = _make_rhs(lam, omega, nbar, kind, alpha, eta_d)
    max_step = 0.2 / max(omega, 0.5)
    t_hi = 1.0
    V0 = tmsv4(r)
    while True:
        grid = np.linspace(0.0, t_hi, 121)
        Vs = dopri5_integrate(rhs, V0.ravel(), grid, rtol=1e-11, atol=1e-13, max_step=min(max_step, t_hi / 10.0)).reshape(-1, 4, 4)
        Is = np.array([I_QS(0.5 * (V + V.T)) for V in Vs])
        below = np.where(Is <= eps)[0]
        if len(below) > 0:
            idx = int(below[0])
            t_lo = float(grid[max(idx - 1, 0)])
            t_br_hi = float(grid[idx])
            V_lo = 0.5 * (Vs[max(idx - 1, 0)] + Vs[max(idx - 1, 0)].T)
            break
        t_hi *= 2.0
        if t_hi > t_cap:
            return None

    # Refine on [t_lo, t_br_hi] by integrating forward only from V_lo (very fast!)
    def f_root(t):
        if t <= t_lo:
            return I_QS(V_lo) - eps
        dt_loc = t - t_lo
        V = dopri5_integrate(rhs, V_lo.ravel(), [dt_loc], rtol=1e-12, atol=1e-14,
                             max_step=min(max_step, dt_loc))[0].reshape(4, 4)
        return I_QS(0.5 * (V + V.T)) - eps

    return bisect_root(f_root, t_lo, t_br_hi, xtol=1e-10)


def steady_state_cf(omega, nbar=0.0, eta_d=1.0):
    v = 2.0 * nbar + 1.0
    v_eff = 2.0 * nbar + 1.0 / eta_d
    mu = np.sqrt(v / v_eff) / omega
    a_star = np.sqrt(v * v_eff) * np.sqrt(2.0 / (np.sqrt(1.0 + mu * mu) + 1.0))
    b_star = (a_star * a_star) / (2.0 * omega * v_eff)
    d_star = a_star * np.sqrt(1.0 + mu * mu)
    nu_star = np.sqrt(v * v_eff)
    gamma_I = a_star / v_eff
    return np.array([[a_star, b_star], [b_star, d_star]], dtype=float), float(nu_star), float(gamma_I)


def rwa_screen_cf(r=R0, eps=EPS):
    a_eps = bisect_root(lambda a: 2.0 * f_ent1(a) - eps, 1.0 + 1e-12, 5.0, xtol=1e-14)
    return float(np.log((np.tanh(r) ** 2) / ((a_eps - 1.0) / (a_eps + 1.0))))


def static_qnd_delta_cf(t, r=R0):
    c = float(np.cosh(2.0 * r))
    Ic = 2.0 * f_ent1(np.sqrt(c * (c + t) / (1.0 + c * t)))
    Iun = f_ent1(c) + f_ent1(np.sqrt(c * (c + t))) - f_ent1(np.sqrt(1.0 + c * t))
    return Ic - Iun, Ic, Iun


def pure_loss_closed_forms(t, r=R0):
    n0 = float(np.sinh(r) ** 2)
    c = 1.0 + 2.0 * n0
    eta = float(np.exp(-t))
    I_un = f_ent1(c) + f_ent1(1.0 + 2.0 * eta * n0) - f_ent1(1.0 + 2.0 * (1.0 - eta) * n0)
    n_het = (n0 * eta) / (1.0 + n0 * (1.0 - eta))
    I_het = 2.0 * f_ent1(1.0 + 2.0 * n_het)
    ax = 1.0 + (2.0 * n0 * eta) / (1.0 + 2.0 * n0 * (1.0 - eta))
    ap = 1.0 + 2.0 * n0 * eta
    I_hom = 2.0 * f_ent1(np.sqrt(ax * ap))
    return I_un, I_het, I_hom, n_het, ax, ap
