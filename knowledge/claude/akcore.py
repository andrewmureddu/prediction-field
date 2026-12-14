"""
Core engine for Batch AK: non-commuting time-sliced Gaussian quantum fragments
with harmonic oscillator dynamics H_S = (omega/4)(x_S^2 + p_S^2).

Pure NumPy + mpmath (no scipy imports).
Conventions match gauss_core.py, aicore.py, ajcore.py:
  [x, p] = 2i, vacuum I_2, entropies in bits, kappa = 1, default r0 = 0.5, eps = 0.05.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import numpy as np
import mpmath as mp

R0 = 0.5
EPS = 0.05

_OMEGA_CACHE = {}


def omega_mat(n_modes):
    if n_modes not in _OMEGA_CACHE:
        _OMEGA_CACHE[n_modes] = np.kron(np.eye(n_modes), np.array([[0.0, 1.0], [-1.0, 0.0]]))
    return _OMEGA_CACHE[n_modes]


def ent_f(nu):
    """Bosonic von Neumann entropy in bits for symplectic eigenvalue(s) nu >= 1."""
    arr = np.atleast_1d(np.asarray(nu, dtype=float))
    t = np.maximum(0.5 * (arr - 1.0), 0.0)
    out = (1.0 + t) * np.log1p(t) / np.log(2.0)
    mask = t > 0.0
    out[mask] -= t[mask] * np.log2(t[mask])
    return float(np.sum(out))


def symp_eigs_chol(W):
    """
    Symplectic eigenvalues of a 2m x 2m symmetric positive-definite covariance matrix W
    via Cholesky + Hermitian eigvalsh(1j * L^T Omega L). Stable to ~1e-15 even at nu = 1.
    """
    n2 = W.shape[0]
    m = n2 // 2
    if m == 0:
        return np.array([], dtype=float)
    Wsym = 0.5 * (W + W.T)
    L = np.linalg.cholesky(Wsym)
    M = 1j * (L.T @ omega_mat(m) @ L)
    M = 0.5 * (M + M.conj().T)
    ev = np.linalg.eigvalsh(M)
    return ev[m:]


def S_modes(V, modes):
    if len(modes) == 0:
        return 0.0
    ix = [2 * m + q for m in modes for q in (0, 1)]
    W = V[np.ix_(ix, ix)]
    return ent_f(symp_eigs_chol(W))


def I_un(V):
    return S_modes(V, [0]) + S_modes(V, [1]) - S_modes(V, [0, 1])


def I_pair(V, modes_a, modes_b):
    return S_modes(V, modes_a) + S_modes(V, modes_b) - S_modes(V, list(modes_a) + list(modes_b))


def delta_fragment(V, frag_modes):
    """Quantum conditional mutual information delta(F) = I(Q : S(T) | F)."""
    F = list(frag_modes)
    return (
        S_modes(V, [0] + F)
        + S_modes(V, [1] + F)
        - S_modes(V, F)
        - S_modes(V, [0, 1] + F)
    )


def init_tmsv(r=R0):
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    return np.array([
        [c, 0.0, s, 0.0],
        [0.0, c, 0.0, -s],
        [s, 0.0, c, 0.0],
        [0.0, -s, 0.0, c],
    ], dtype=float)


def expm_taylor(A, order=24):
    out = np.eye(A.shape[0], dtype=float)
    term = np.eye(A.shape[0], dtype=float)
    for k in range(1, order + 1):
        term = (term @ A) / k
        out = out + term
    return out


def mixed_gate(lam, g):
    """Exact 4x4 symplectic mixed collision gate M(lam, g) = exp(g K_lam) on (S, E)."""
    if lam == 0.0:
        return np.array([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, -g],
            [g, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ], dtype=float)
    Ag = np.array([
        [0.0, 0.0, -lam * g, 0.0],
        [0.0, 0.0, 0.0, -g],
        [g, 0.0, 0.0, 0.0],
        [0.0, lam * g, 0.0, 0.0],
    ], dtype=float)
    return expm_taylor(Ag)


def build_chain_cov(T, N, lam=0.0, omega=0.0, nbar=0.0, r=R0):
    """
    Build the exact 2(N+2) x 2(N+2) covariance matrix of (Q, S(T), E_1, ..., E_N)
    via in-place Strang-split symplectic evolution:
      U_j = R_S(omega dt / 2) M_{S, E_j}(lam, sqrt(dt)) R_S(omega dt / 2).
    Modes: 0 = Q, 1 = S, 2..N+1 = E_1..E_N.
    """
    dt = float(T) / N
    g = np.sqrt(dt)
    v = 2.0 * nbar + 1.0
    Mtot = N + 2
    V = np.zeros((2 * Mtot, 2 * Mtot), dtype=float)
    V[:4, :4] = init_tmsv(r)
    for j in range(2, Mtot):
        V[2 * j, 2 * j] = v
        V[2 * j + 1, 2 * j + 1] = v

    th = 0.5 * omega * dt
    ch, sh = np.cos(th), np.sin(th)
    Rh = np.array([[ch, sh], [-sh, ch]], dtype=float)
    RhT = Rh.T
    M4 = mixed_gate(lam, g)
    M4T = M4.T

    for j in range(N):
        m = j + 2
        if omega != 0.0:
            V[2:4, :] = Rh @ V[2:4, :]
            V[:, 2:4] = V[:, 2:4] @ RhT
        ix = [2, 3, 2 * m, 2 * m + 1]
        V[ix, :] = M4 @ V[ix, :]
        V[:, ix] = V[:, ix] @ M4T
        if omega != 0.0:
            V[2:4, :] = Rh @ V[2:4, :]
            V[:, 2:4] = V[:, 2:4] @ RhT

    return 0.5 * (V + V.T)


def half_fragments(N):
    """Return dict of standard half-time fragment mode index lists (modes 2..N+1)."""
    assert N % 4 == 0, "N must be divisible by 4"
    env = list(range(2, N + 2))
    return {
        "early": env[: N // 2],
        "late": env[N // 2 :],
        "mid": env[N // 4 : 3 * N // 4],
        "odd": env[0::2],
        "even": env[1::2],
    }


# ---------------------------------------------------------------------------
# Exact continuum closed forms & 6-mode Stinespring dilation (lambda=0, nbar=0)
# ---------------------------------------------------------------------------

def delta_static_qnd_cf(T, f=0.5, r=R0):
    """Exact closed form for static QND (lam=0, omega=0, nbar=0) quantum fragment."""
    c = np.cosh(2.0 * r)
    g1 = f * T
    g2 = (1.0 - f) * T
    return (
        ent_f(np.sqrt(c * (c + g1)))
        + ent_f(np.sqrt(c * (c + g2)))
        - ent_f(np.sqrt(1.0 + c * g1))
        - ent_f(np.sqrt(1.0 + c * g2))
    )


def noise_matrix_N(ta, tb, omega):
    """Exact rotating-frame additive noise integral N(ta, tb) = int_{ta}^{tb} w(omega u) w^T du."""
    dt = tb - ta
    if abs(omega) < 1e-14:
        return np.array([[0.0, 0.0], [0.0, dt]], dtype=float)
    s2b, s2a = np.sin(2.0 * omega * tb), np.sin(2.0 * omega * ta)
    c2b, c2a = np.cos(2.0 * omega * tb), np.cos(2.0 * omega * ta)
    n_xx = 0.5 * dt - (s2b - s2a) / (4.0 * omega)
    n_pp = 0.5 * dt + (s2b - s2a) / (4.0 * omega)
    n_xp = (c2b - c2a) / (4.0 * omega)
    return np.array([[n_xx, n_xp], [n_xp, n_pp]], dtype=float)


def delta_stinespring_contiguous(T, t1, omega, r=R0):
    """
    Exact continuum delta(F_{[0, t1]}) = I_un(Q : S(t1)) - I(Q : F_{[t1, T]}) at lam=0, nbar=0
    using Stinespring's minimal 2-QND-mode dilation of the rotating-frame additive noise N(t1, T).
    """
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    N1 = noise_matrix_N(0.0, t1, omega)
    N2 = noise_matrix_N(t1, T, omega)

    # State of (Q, S(t1)) in rotating frame
    V_qs1 = np.zeros((4, 4), dtype=float)
    V_qs1[:2, :2] = c * np.eye(2)
    V_qs1[:2, 2:] = np.diag([s, -s])
    V_qs1[2:, :2] = np.diag([s, -s])
    V_qs1[2:, 2:] = c * np.eye(2) + N1
    I_un_t1 = I_un(V_qs1)

    # Eigendecompose N2 = O diag(lam1, lam2) O^T with det(O) = +1 (symplectic rotation)
    evals, O = np.linalg.eigh(N2)
    if np.linalg.det(O) < 0:
        O[:, 1] *= -1.0
    lam1 = max(float(evals[0]), 0.0)
    lam2 = max(float(evals[1]), 0.0)

    # Rotate S1 into eigenbasis of N2: S_hat = O^T S1
    Rot = np.eye(4)
    Rot[2:, 2:] = O.T
    V_hat = Rot @ V_qs1 @ Rot.T

    # Embed (Q, S_hat, E_a, E_b) = 4 modes (8x8)
    V8 = np.eye(8, dtype=float)
    V8[:4, :4] = V_hat

    # Gate 1: M_x(g2) on (S_hat, E_a) adds lam2 = g2^2 to p_S
    g2 = np.sqrt(lam2)
    Mx = np.eye(8)
    Mx[3, 5] = -g2
    Mx[4, 2] = g2
    V8 = Mx @ V8 @ Mx.T

    # Gate 2: M_p(g1) on (S_hat, E_b) adds lam1 = g1^2 to x_S: x_S' = x_S + g1 x_b, p_b' = p_b - g1 p_S
    g1 = np.sqrt(lam1)
    Mp = np.eye(8)
    Mp[2, 6] = g1
    Mp[7, 3] = -g1
    V8 = Mp @ V8 @ Mp.T
    V8 = 0.5 * (V8 + V8.T)

    # Compute I(Q : F2) where F2 = modes [2, 3] (indices 4..7)
    I_qf2 = I_pair(V8, [0], [2, 3])
    return I_un_t1 - I_qf2


def delta_rwa_mp(T, r=R0, dps=60):
    """
    High-precision mpmath evaluation of exact isotropic RWA contiguous half-time defect
    delta_RWA(F_early, T) at lam=0, nbar=0 using the exact 3x3 matrix M = X_{QF2} P_{QF2}.
    """
    with mp.workdps(dps):
        rm = mp.mpf(r)
        c = mp.cosh(2 * rm)
        s2 = mp.sinh(2 * rm) ** 2
        a = mp.mpf(T) / 4

        def fmp(nu):
            t = (nu - 1) / 2
            if t <= 0:
                return mp.mpf(0)
            return ((1 + t) * mp.log(1 + t) - t * mp.log(t)) / mp.log(2)

        # I_un(a): nu2 - nu1 = a, nu1 * nu2 = 1 + c*a
        nu1_u = (-a + mp.sqrt(a * a + 4 * (1 + c * a))) / 2
        nu2_u = nu1_u + a
        I_un_a = fmp(c) + fmp(c + a) - fmp(nu1_u) - fmp(nu2_u)

        # S(F2): nu2 - nu1 = a, nu1 * nu2 = 1 + a*(c + a)
        nu1_f = (-a + mp.sqrt(a * a + 4 * (1 + a * (c + a)))) / 2
        nu2_f = nu1_f + a
        S_f2 = fmp(nu1_f) + fmp(nu2_f)

        # Char poly of M = X_{QF2} P_{QF2}: z^3 - Tr z^2 + e2 z - det = 0
        u = 1 + c * a + a * a
        trM = (c + a) ** 2 + 2 * (1 + a * a)
        m12 = c * c * u - c * a * s2
        m13 = c * c * (u + a * a) - a * s2 * (c + a)
        m23 = u * u - a * a * s2
        e2M = m12 + m13 + m23
        detM = (c * a * a + a + c) ** 2

        roots = mp.polyroots([mp.mpf(1), -trM, e2M, -detM], maxsteps=200, extraprec=30)
        mus = [mp.sqrt(mp.re(z)) for z in roots]
        S_qf2 = sum(fmp(mu) for mu in mus)
        I_qf2 = fmp(c) + S_f2 - S_qf2
        return float(I_un_a - I_qf2)


def C3_rwa_cf(r=R0):
    """Exact paper coefficient C3 = 64 s^2 (c / ln 2 - s^2 log_2 coth r)."""
    c = np.cosh(2.0 * r)
    s2 = np.sinh(2.0 * r) ** 2
    fp_c = np.log2(1.0 / np.tanh(r))
    return float(64.0 * s2 * (c / np.log(2.0) - s2 * fp_c))


# ---------------------------------------------------------------------------
# Pure-NumPy adaptive DOPRI5 Riccati / Lyapunov ODE solver for classical readouts
# ---------------------------------------------------------------------------

def _rhs_ode(V, omega, nbar, read=True, alpha=0.0, eta_d=1.0, lam=0.0):
    v = 2.0 * nbar + 1.0
    A = np.zeros((4, 4), dtype=float)
    A[2, 2] = -0.5 * lam
    A[3, 3] = -0.5 * lam
    A[2, 3] = omega
    A[3, 2] = -omega
    D = np.diag([0.0, 0.0, lam * lam * v, v])
    dV = A @ V + V @ A.T + D
    if read and eta_d > 0.0:
        v_eff = 2.0 * nbar + 1.0 / eta_d
        ca, sa = np.cos(alpha), np.sin(alpha)
        lx = V[:, 2].copy()
        lx[2] -= lam * v
        lp = lam * V[:, 3].copy()
        lp[3] -= v
        ell = ca * lx + sa * lp
        dV -= np.outer(ell, ell) / v_eff
    return 0.5 * (dV + dV.T)


def _dopri5_integrate(V0, t0, t1, rhs, rtol=1e-12, atol=1e-14):
    if t1 <= t0:
        return V0.copy()
    # Dormand-Prince 5(4) tableau
    a21 = 1 / 5
    a31, a32 = 3 / 40, 9 / 40
    a41, a42, a43 = 44 / 45, -56 / 15, 32 / 9
    a51, a52, a53, a54 = 19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729
    a61, a62, a63, a64, a65 = 9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656
    b1, b3, b4, b5, b6 = 35 / 384, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84
    e1, e3, e4, e5, e6, e7 = (
        71 / 57600,
        -71 / 16695,
        71 / 1920,
        -17253 / 339200,
        22 / 525,
        -1 / 40,
    )

    t = float(t0)
    V = V0.copy()
    k1 = rhs(V)
    h = min(0.05, (t1 - t0) / 10.0)
    while t < t1 - 1e-15:
        if t + h > t1:
            h = t1 - t
        k2 = rhs(V + h * a21 * k1)
        k3 = rhs(V + h * (a31 * k1 + a32 * k2))
        k4 = rhs(V + h * (a41 * k1 + a42 * k2 + a43 * k3))
        k5 = rhs(V + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4))
        k6 = rhs(V + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5))
        V_new = V + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6)
        V_new = 0.5 * (V_new + V_new.T)
        k7 = rhs(V_new)
        err_mat = h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7)
        scale = atol + rtol * np.maximum(np.abs(V), np.abs(V_new))
        err = float(np.sqrt(np.mean((err_mat / scale) ** 2)))
        if err <= 1.0 or h <= 1e-12:
            t += h
            V = V_new
            k1 = k7
            fac = 5.0 if err == 0.0 else min(5.0, max(0.2, 0.9 * (err ** -0.2)))
            h = min(h * fac, 0.25)
        else:
            fac = max(0.1, 0.9 * (err ** -0.25))
            h *= fac
    return V


def delta_read_window(T, t_start, t_end, omega=1.0, nbar=0.0, alpha=0.0, eta_d=1.0, lam=0.0, r=R0):
    """
    Continuous homodyne readout (angle alpha, efficiency eta_d) on [t_start, t_end],
    unconditional forgetting on [0, t_start] and [t_end, T]. Returns I(Q : S(T) | R).
    """
    V = init_tmsv(r)
    if t_start > 0.0:
        V = _dopri5_integrate(V, 0.0, t_start, lambda X: _rhs_ode(X, omega, nbar, read=False, lam=lam))
    if t_end > t_start:
        V = _dopri5_integrate(
            V, t_start, t_end, lambda X: _rhs_ode(X, omega, nbar, read=True, alpha=alpha, eta_d=eta_d, lam=lam)
        )
    if T > t_end:
        V = _dopri5_integrate(V, t_end, T, lambda X: _rhs_ode(X, omega, nbar, read=False, lam=lam))
    return I_un(V)


def delta_read_time_interleaved(T, N, omega=1.0, nbar=0.0, alpha=0.0, lam=0.0, r=R0):
    """
    Discrete Strang-split ideal homodyne readout on odd slices only (even slices forgotten).
    At nbar = 0 identical to eta_d = 0.5; at nbar > 0 uses thermal discarded bath (v_eff = 2v).
    """
    dt = float(T) / N
    g = np.sqrt(dt)
    v = 2.0 * nbar + 1.0
    th = 0.5 * omega * dt
    Rh = np.eye(4)
    Rh[2:, 2:] = [[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]]
    M6 = np.eye(6)
    M6[2:, 2:] = mixed_gate(lam, g)
    ca, sa = np.cos(alpha), np.sin(alpha)
    Re = np.eye(6)
    Re[4:, 4:] = [[ca, sa], [-sa, ca]]

    V = init_tmsv(r)
    for j in range(N):
        V = Rh @ V @ Rh.T
        V6 = np.zeros((6, 6), dtype=float)
        V6[:4, :4] = V
        V6[4, 4] = v
        V6[5, 5] = v
        V6 = M6 @ V6 @ M6.T
        if j % 2 == 0:
            # Ideal homodyne on odd slice j = 0, 2, ...
            V6 = Re @ V6 @ Re.T
            A = V6[:4, :4]
            B = V6[:4, 4:5]
            C = V6[4, 4]
            V = A - (B @ B.T) / C
        else:
            # Forget even slice
            V = V6[:4, :4]
        V = Rh @ V @ Rh.T
        V = 0.5 * (V + V.T)
    return I_un(V)


def bisect_root(fn, a, b, tol=1e-7, maxiter=80):
    fa, fb = fn(a), fn(b)
    if fa * fb > 0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        fm = fn(m)
        if abs(fm) < 1e-13 or 0.5 * (b - a) < tol:
            return m
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)
