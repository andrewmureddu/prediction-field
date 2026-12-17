"""
Core engine for Batch MP3: Continuous Quantum Observation Commons (n_c = 3 runaway),
Pigouvian & Broadcast Cures, Z-Stream Sawtooth Hidden-Memory Detector (Gaussian & t_4),
Heavy-Tailed Block-Schur Double-Well Transition, and Exact 2D Quantum Jensen Shift.

Pure NumPy + stdlib math only (no scipy / mpmath imports).
Conventions match mp1core.py / alcore.py / predictions_mp3.md:
  [x, p] = 2i, vacuum I_2, entropies & mutual informations in bits.
Author: Gemini 4 Neon (Antigravity), 2026-12-17.
Predictions: predictions_mp3.md (SHA-256 fe6ec03f1bd84289..., registration commit 1c2488d).
"""
import math
import numpy as np

LN2 = float(np.log(2.0))


# ============================================================================
# Section 1: Continuous Quantum Observation Commons (3x3 Riccati ODE, DOPRI5)
# ============================================================================

# Dormand-Prince 5(4) Butcher tableau
_DP_A21 = 1.0 / 5.0
_DP_A31, _DP_A32 = 3.0 / 40.0, 9.0 / 40.0
_DP_A41, _DP_A42, _DP_A43 = 44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0
_DP_A51, _DP_A52, _DP_A53, _DP_A54 = 19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0
_DP_A61, _DP_A62, _DP_A63, _DP_A64, _DP_A65 = (
    9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0
)
_DP_B1, _DP_B3, _DP_B4, _DP_B5, _DP_B6 = (
    35.0 / 384.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0
)
_DP_E1 = 71.0 / 57600.0
_DP_E3 = -71.0 / 16695.0
_DP_E4 = 71.0 / 1920.0
_DP_E5 = -17253.0 / 339200.0
_DP_E6 = 22.0 / 525.0
_DP_E7 = -1.0 / 40.0


def _riccati_rhs6(y, r_i, R, omega):
    """
    Exact 3x3 symmetric Riccati RHS in 6-vector packed form y = [v00, v01, v02, v11, v12, v22]:
      dV/dt = A3 V + V A3^T + diag(0, 0, R) - r_i (V e_x)(V e_x)^T
    """
    v00, v01, v02, v11, v12, v22 = y[0], y[1], y[2], y[3], y[4], y[5]
    return np.array([
        -r_i * v01 * v01,
        omega * v02 - r_i * v01 * v11,
        -omega * v01 - r_i * v01 * v12,
        2.0 * omega * v12 - r_i * v11 * v11,
        omega * (v22 - v11) - r_i * v11 * v12,
        -2.0 * omega * v12 + R - r_i * v12 * v12,
    ], dtype=float)


def solve_commons_riccati(r_i, R, omega=1.0, s0=4.0, T=0.5 * np.pi, rtol=1e-12, atol=1e-14):
    """
    Integrate watcher i's 3x3 conditional covariance V^(i)(t) over [0, T] using adaptive DOPRI5.
    Returns final packed symmetric vector [v00, v01, v02, v11, v12, v22].
    """
    r_i = float(r_i)
    R = float(R)
    omega = float(omega)
    s0 = float(s0)
    T = float(T)

    y = np.array([1.0, 0.0, math.sqrt(s0), 1.0, 0.0, 1.0 + s0], dtype=float)
    if T <= 0.0:
        return y
    if r_i == 0.0 and R == 0.0:
        ct, st = math.cos(omega * T), math.sin(omega * T)
        sq = math.sqrt(s0)
        return np.array([
            1.0,
            sq * st,
            sq * ct,
            1.0 + s0 * st * st,
            s0 * st * ct,
            1.0 + s0 * ct * ct,
        ], dtype=float)

    t = 0.0
    # Start inside initial stiffness scale 1/max(1, r_i, sqrt(R))
    h = min(0.02, T, 0.05 / max(1.0, r_i, math.sqrt(max(R, 0.0))))
    h_min = 1e-15
    k1 = _riccati_rhs6(y, r_i, R, omega)

    for _ in range(400000):
        if t >= T - 1e-15:
            break
        if t + h > T:
            h = T - t

        k2 = _riccati_rhs6(y + h * (_DP_A21 * k1), r_i, R, omega)
        k3 = _riccati_rhs6(y + h * (_DP_A31 * k1 + _DP_A32 * k2), r_i, R, omega)
        k4 = _riccati_rhs6(y + h * (_DP_A41 * k1 + _DP_A42 * k2 + _DP_A43 * k3), r_i, R, omega)
        k5 = _riccati_rhs6(y + h * (_DP_A51 * k1 + _DP_A52 * k2 + _DP_A53 * k3 + _DP_A54 * k4), r_i, R, omega)
        k6 = _riccati_rhs6(y + h * (_DP_A61 * k1 + _DP_A62 * k2 + _DP_A63 * k3 + _DP_A64 * k4 + _DP_A65 * k5), r_i, R, omega)

        y_new = y + h * (_DP_B1 * k1 + _DP_B3 * k3 + _DP_B4 * k4 + _DP_B5 * k5 + _DP_B6 * k6)
        k7 = _riccati_rhs6(y_new, r_i, R, omega)

        # Positivity / sanity guard for stiff initial transient
        if (not np.all(np.isfinite(y_new))) or y_new[0] <= 0.0 or y_new[3] <= 0.0 or y_new[5] <= 0.0:
            h *= 0.25
            if h < h_min:
                raise RuntimeError(f"DOPRI5 step underflow at t={t}, r_i={r_i}, R={R}")
            continue

        err = h * (_DP_E1 * k1 + _DP_E3 * k3 + _DP_E4 * k4 + _DP_E5 * k5 + _DP_E6 * k6 + _DP_E7 * k7)
        scale = atol + rtol * np.maximum(np.abs(y), np.abs(y_new))
        err_norm = float(np.sqrt(np.mean((err / scale) ** 2)))

        if err_norm <= 1.0:
            t += h
            y = y_new
            k1 = k7
            if err_norm == 0.0:
                fac = 5.0
            else:
                fac = min(5.0, max(0.2, 0.9 * (err_norm ** -0.2)))
            h = max(h_min, min(0.1, h * fac))
        else:
            fac = max(0.1, min(0.5, 0.9 * (err_norm ** -0.25)))
            h *= fac
            if h < h_min:
                raise RuntimeError(f"DOPRI5 failed to converge at t={t}, r_i={r_i}, R={R}")
    else:
        raise RuntimeError(f"DOPRI5 exceeded max steps at r_i={r_i}, R={R}")

    return y


def harvest_bits(r_i, R, omega=1.0, s0=4.0, T=0.5 * np.pi):
    """Exact mutual information harvest I(q : Y_i) in bits for watcher i."""
    if r_i <= 0.0:
        return 0.0
    v_end = solve_commons_riccati(r_i, R, omega=omega, s0=s0, T=T)
    return 0.5 * math.log2(1.0 / float(v_end[0]))


def harvest_partials(r_i, R, omega=1.0, s0=4.0, T=0.5 * np.pi, rel_eps=1e-4):
    """Central finite-difference partial derivatives (dh/dr_i, dh/dR) at (r_i, R)."""
    eps_i = max(1e-7, rel_eps * r_i)
    eps_R = max(1e-7, rel_eps * R)
    dh_dri = (
        harvest_bits(r_i + eps_i, R, omega=omega, s0=s0, T=T)
        - harvest_bits(r_i - eps_i, R, omega=omega, s0=s0, T=T)
    ) / (2.0 * eps_i)
    dh_dR = (
        harvest_bits(r_i, R + eps_R, omega=omega, s0=s0, T=T)
        - harvest_bits(r_i, R - eps_R, omega=omega, s0=s0, T=T)
    ) / (2.0 * eps_R)
    return dh_dri, dh_dR


def sym_nash_marginal(R, n, c_tax=0.0, omega=1.0, s0=4.0, T=0.5 * np.pi):
    """
    Symmetric Nash first-order derivative:
      d/dr_i [ h(r_i, r_i + (n-1) r) - c_tax * r_i ] |_{r_i = r = R/n}
    Computed directly along the unilateral deviation ray (r_i + eps, R + eps).
    """
    r = float(R) / float(n)
    eps = max(1e-7, 1e-4 * r)
    hp = harvest_bits(r + eps, R + eps, omega=omega, s0=s0, T=T)
    hm = harvest_bits(r - eps, R - eps, omega=omega, s0=s0, T=T)
    return (hp - hm) / (2.0 * eps) - float(c_tax)


def golden_max_logR(func, logR_lo, logR_hi, tol=1e-10):
    """Golden-section maximization of func(exp(u)) over u in [logR_lo, logR_hi]."""
    gr = 0.5 * (math.sqrt(5.0) - 1.0)
    a, b = float(logR_lo), float(logR_hi)
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = func(math.exp(c)), func(math.exp(d))
    for _ in range(120):
        if abs(b - a) < tol:
            break
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = func(math.exp(d))
        else:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = func(math.exp(c))
    u = 0.5 * (a + b)
    R_opt = math.exp(u)
    return R_opt, func(R_opt)


def bisect_logR(func, logR_lo, logR_hi, tol=1e-10):
    """Bisection root finder for func(exp(u)) = 0 on [logR_lo, logR_hi]."""
    a, b = float(logR_lo), float(logR_hi)
    fa, fb = func(math.exp(a)), func(math.exp(b))
    if fa * fb > 0.0:
        raise ValueError(f"Root not bracketed: f({math.exp(a)})={fa}, f({math.exp(b)})={fb}")
    for _ in range(120):
        mid = 0.5 * (a + b)
        if abs(b - a) < tol:
            return math.exp(mid)
        fm = func(math.exp(mid))
        if fa * fm <= 0.0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
    return math.exp(0.5 * (a + b))


def find_social_optimum(n, omega=1.0, s0=4.0, T=0.5 * np.pi, logR_lo=-4.0, logR_hi=5.0):
    """Find symmetric social planner total rate R_soc(n) maximizing h(R/n, R)."""
    R_soc, h_soc = golden_max_logR(
        lambda R: harvest_bits(R / float(n), R, omega=omega, s0=s0, T=T),
        logR_lo,
        logR_hi,
        tol=1e-10,
    )
    return R_soc, h_soc


def find_nash_equilibrium(n, c_tax=0.0, omega=1.0, s0=4.0, T=0.5 * np.pi, R_min=0.05, R_max=1e4, n_scan=60):
    """
    Scan symmetric Nash marginal utility on log-grid [R_min, R_max].
    Returns (R_nash, h_nash, min_grad, R_at_min_grad). If no sign change, R_nash is None.
    """
    logRs = np.linspace(math.log(R_min), math.log(R_max), n_scan)
    grads = np.array([sym_nash_marginal(math.exp(u), n, c_tax=c_tax, omega=omega, s0=s0, T=T) for u in logRs])
    idx_min = int(np.argmin(grads))
    min_grad = float(grads[idx_min])
    R_min_g = float(math.exp(logRs[idx_min]))

    for k in range(len(logRs) - 1):
        if grads[k] >= 0.0 and grads[k + 1] <= 0.0:
            R_nash = bisect_logR(
                lambda R: sym_nash_marginal(R, n, c_tax=c_tax, omega=omega, s0=s0, T=T),
                logRs[k],
                logRs[k + 1],
                tol=1e-10,
            )
            h_nash = harvest_bits(R_nash / float(n), R_nash, omega=omega, s0=s0, T=T)
            return R_nash, h_nash, min_grad, R_min_g
    return None, None, min_grad, R_min_g


def pigouvian_tax(n, R_soc, omega=1.0, s0=4.0, T=0.5 * np.pi):
    """Exact Pigouvian externality price c_tax* = -(n - 1) * d(h)/dR |_{r_i = R_soc/n, R = R_soc}."""
    _, dh_dR = harvest_partials(R_soc / float(n), R_soc, omega=omega, s0=s0, T=T)
    return -(float(n) - 1.0) * dh_dR


# ============================================================================
# Section 2: Z-Stream Negative-Sawtooth Hidden-Memory Detector (Gaussian & t_4)
# ============================================================================

def norm_ppf(p):
    """
    Acklam's rational approximation for the standard normal inverse CDF Phi^{-1}(p),
    accurate to < 1.15e-9 across (0, 1). Pure NumPy, vectorized.
    """
    p = np.asarray(p, dtype=float)
    a = np.array([
        -3.969683028665376e+01,  2.209460984245205e+02,
        -2.759285104469687e+02,  1.383577518672690e+02,
        -3.066479806614716e+01,  2.506628277459239e+00,
    ])
    b = np.array([
        -5.447609879822406e+01,  1.615858368580409e+02,
        -1.556989798598866e+02,  6.680131188771972e+01,
        -1.328068155288572e+01,
    ])
    c = np.array([
        -7.784894002430293e-03, -3.223964580411365e-01,
        -2.400758277161838e+00, -2.549732539343734e+00,
         4.374664141464968e+00,  2.938163982698783e+00,
    ])
    d = np.array([
         7.784695709041462e-03,  3.224671290700398e-01,
         2.445134137142996e+00,  3.754408661907416e+00,
    ])

    plow = 0.02425
    phigh = 1.0 - plow
    out = np.empty_like(p)

    lo = p < plow
    hi = p > phigh
    mid = ~(lo | hi)

    if np.any(lo):
        q = np.sqrt(-2.0 * np.log(p[lo]))
        num = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
        den = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        out[lo] = num / den
    if np.any(mid):
        q = p[mid] - 0.5
        r = q * q
        num = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q
        den = (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
        out[mid] = num / den
    if np.any(hi):
        q = np.sqrt(-2.0 * np.log(1.0 - p[hi]))
        num = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
        den = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        out[hi] = -num / den
    return out


def sawtooth_theory_rho(m, sigma2_theta=5.0, max_lag=20):
    """Exact theoretical residual autocorrelation rho_l (l=1..max_lag) for Vecchia m-lag crawler."""
    m = int(m)
    s2 = float(sigma2_theta)
    a = (m * s2) / (1.0 + m * s2)
    var_e = 1.0 + s2 / (1.0 + m * s2)
    rhos = np.empty(max_lag + 1, dtype=float)
    rhos[0] = 1.0
    for ell in range(1, max_lag + 1):
        if ell <= m:
            rhos[ell] = -(a * a / (m * m)) * ell / var_e
        else:
            rhos[ell] = ((1.0 - a) ** 2) * s2 / var_e
    return rhos, var_e


def sample_autocorr(x, max_lag=19):
    """Demeaned sample autocorrelation rho_0..rho_{max_lag} of 1D series x."""
    xc = x - float(np.mean(x))
    denom = float(np.dot(xc, xc))
    rhos = np.empty(max_lag + 1, dtype=float)
    rhos[0] = 1.0
    for ell in range(1, max_lag + 1):
        rhos[ell] = float(np.dot(xc[ell:], xc[:-ell])) / denom
    return rhos


def rank_pit_gaussian(e):
    """Rank-Gaussian PIT z-stream transform z_k = Phi^{-1}(rank(e_k) / (N + 1))."""
    n = len(e)
    order = np.argsort(e, kind="mergesort")
    ranks = np.empty(n, dtype=float)
    ranks[order] = np.arange(1.0, n + 1.0)
    return norm_ppf(ranks / float(n + 1))


def vecchia_episode_residuals(y_eps, m, sigma2_theta=5.0):
    """
    Vectorized exact Vecchia m-lag causal predictor residuals on array y_eps of shape (n_ep, ep_len).
    At step k within each episode, uses L = min(k, m) past ticks with a_L = L*s2 / (1 + L*s2).
    """
    n_ep, ep_len = y_eps.shape
    s2 = float(sigma2_theta)
    csum = np.concatenate([np.zeros((n_ep, 1), dtype=float), np.cumsum(y_eps, axis=1)], axis=1)
    y_hat = np.zeros_like(y_eps)
    # k = 1..m-1
    for k in range(1, min(m, ep_len)):
        a_k = (k * s2) / (1.0 + k * s2)
        y_hat[:, k] = (a_k / float(k)) * csum[:, k]
    # k = m..ep_len-1 vectorized
    if m < ep_len:
        a_m = (m * s2) / (1.0 + m * s2)
        y_hat[:, m:] = (a_m / float(m)) * (csum[:, m:ep_len] - csum[:, 0:ep_len - m])
    return y_eps - y_hat


def blind_cliff_detect(x, l_min=2, l_max=18):
    """Blind hidden-memory detector m_hat = argmax_{l_min <= l <= l_max} (rho_{l+1} - rho_l)."""
    rhos = sample_autocorr(x, max_lag=l_max + 1)
    diffs = rhos[l_min + 1:l_max + 2] - rhos[l_min:l_max + 1]
    return int(l_min + int(np.argmax(diffs))), rhos


def run_sawtooth_trials(m, dist="gaussian", n_trials=200, n_ep=20, ep_len=200, sigma2_theta=5.0, rng=None):
    """
    Run n_trials independent N = n_ep * ep_len Vecchia m-lag streams under Gaussian or unit-var t_4 noise.
    Returns (acc_raw, acc_pit, mean_cliff_raw, mean_cliff_pit).
    """
    if rng is None:
        rng = np.random.default_rng(0)
    sd_theta = math.sqrt(float(sigma2_theta))
    hits_raw = 0
    hits_pit = 0
    cliff_raw = []
    cliff_pit = []

    for _ in range(n_trials):
        theta = sd_theta * rng.standard_normal((n_ep, 1))
        if dist == "gaussian":
            eps = rng.standard_normal((n_ep, ep_len))
        elif dist == "t4":
            g = rng.standard_normal((n_ep, ep_len))
            chi2 = rng.chisquare(4.0, size=(n_ep, ep_len))
            # Unit variance: Var(g / sqrt(chi2 / 4)) = 4/(4-2) = 2 -> divide by sqrt(2) -> sqrt(2/chi2) * g
            eps = g * np.sqrt(2.0 / chi2)
        else:
            raise ValueError(f"Unknown dist: {dist}")

        y_eps = theta + eps
        e_stream = vecchia_episode_residuals(y_eps, m, sigma2_theta=sigma2_theta).ravel()
        m_raw, rhos_raw = blind_cliff_detect(e_stream)
        z_stream = rank_pit_gaussian(e_stream)
        m_pit, rhos_pit = blind_cliff_detect(z_stream)

        if m_raw == m:
            hits_raw += 1
        if m_pit == m:
            hits_pit += 1
        cliff_raw.append(float(rhos_raw[m + 1] - rhos_raw[m]))
        cliff_pit.append(float(rhos_pit[m + 1] - rhos_pit[m]))

    return (
        hits_raw / float(n_trials),
        hits_pit / float(n_trials),
        float(np.mean(cliff_raw)),
        float(np.mean(cliff_pit)),
    )


# ============================================================================
# Section 3: Heavy-Tailed Student-t_4 Block-Schur Double-Well (MP1-5 Sigma)
# ============================================================================

def build_crawler_cov(kA=6, kB=2, var_etaA=2.0, var_xiA=0.4, var_etaB=0.6, var_xiB=0.4, cov_AB=1.0):
    """Exact K=8 (6+2 cluster) population covariance Sigma from MP1-5 (rho = 0.9129)."""
    K = kA + kB
    S = np.zeros((K, K), dtype=float)
    S[:kA, :kA] = var_etaA + var_xiA * np.eye(kA)
    S[kA:, kA:] = var_etaB + var_xiB * np.eye(kB)
    S[:kA, kA:] = cov_AB
    S[kA:, :kA] = cov_AB
    return S


def sample_multivariate_t(L_Sigma, M, S_MC, df, rng):
    """
    Draw (S_MC, M, K) samples from exact multivariate Student-t_df scaled to covariance Sigma = L L^T.
    For df = inf (or None), draws Gaussian N(0, Sigma).
    """
    K = L_Sigma.shape[0]
    G = rng.standard_normal((S_MC, M, K)) @ L_Sigma.T
    if df is None or math.isinf(df):
        return G
    chi2 = rng.chisquare(float(df), size=(S_MC, M, 1))
    return G * np.sqrt((float(df) - 2.0) / chi2)


def t_mle_cov_batch(U, nu=4.0, n_iter=5, ridge=1e-4):
    """
    Vectorized n_iter-step Student-t_nu MLE covariance M-estimator over batch U of shape (S, M, K):
      Sigma_{r+1} = (1/M) sum_t [(K + nu) / (nu + u_t^T Sigma_r^{-1} u_t)] u_t u_t^T.
    Initialized at ((nu - 2)/nu) * S_sample + ridge * I (matching true scale matrix).
    """
    S, M, K = U.shape
    eyeK = np.eye(K, dtype=float)[None, :, :]
    S_raw = np.einsum("bmi,bmj->bij", U, U) / float(M)
    Sig = ((float(nu) - 2.0) / float(nu)) * S_raw + ridge * eyeK
    c_num = float(K) + float(nu)
    for _ in range(n_iter):
        # Solve Sig @ X = U^T -> X has shape (S, K, M)
        Ut = np.swapaxes(U, -1, -2)
        X = np.linalg.solve(Sig, Ut)
        quad = np.einsum("bkm,bkm->bm", Ut, X)  # u_t^T Sig^{-1} u_t, shape (S, M)
        w = c_num / (float(nu) + np.maximum(quad, 0.0))  # (S, M)
        Sig = np.einsum("bm,bmi,bmj->bij", w, U, U) / float(M) + 1e-8 * eyeK
    return Sig


def block_schur_weights(Sigma, gamma, kA=6):
    """
    Unconstrained Cotton block-Schur minimum-variance weights:
      Sigma(gamma) = (1 - gamma) * bdiag(A, D) + gamma * Sigma.
    """
    S_d = Sigma.copy()
    S_d[..., :kA, kA:] *= gamma
    S_d[..., kA:, :kA] *= gamma
    ones = np.ones(Sigma.shape[:-1] + (1,), dtype=float)
    x = np.linalg.solve(S_d, ones)[..., 0]
    return x / np.sum(x, axis=-1, keepdims=True)


def eval_block_schur_grid(S_hat, Sig_true, gammas, kA=6):
    """Evaluate mean out-of-sample variance E[w(gamma)^T Sig_true w(gamma)] across gamma grid."""
    vars_mean = np.empty(len(gammas), dtype=float)
    for ig, g in enumerate(gammas):
        w = block_schur_weights(S_hat, float(g), kA=kA)
        v_oos = np.einsum("bi,ij,bj->b", w, Sig_true, w)
        vars_mean[ig] = float(np.mean(v_oos))
    ig_best = int(np.argmin(vars_mean))
    return vars_mean, float(gammas[ig_best]), float(vars_mean[ig_best])


# ============================================================================
# Section 4: Exact 2D (t_1, Q_perp) Quadrature & Closed-Form Quantum Jensen Shift
# ============================================================================

def ent_f(nu):
    """Bosonic von Neumann entropy f(nu) in bits for nu >= 1 (vectorized)."""
    arr = np.asarray(nu, dtype=float)
    t = np.maximum(0.5 * (arr - 1.0), 0.0)
    out = (1.0 + t) * np.log1p(t) / LN2
    mask = t > 0.0
    out = np.where(mask, out - np.where(mask, t * np.log2(np.where(mask, t, 1.0)), 0.0), out)
    return out


def I_p_eraser_total(Delta_p, r0=0.8):
    """
    Exact I(Q:S) in bits as a function of TOTAL p_S variance Delta_p >= c = cosh(2 r0).
    """
    c = math.cosh(2.0 * float(r0))
    dp_add = np.maximum(np.asarray(Delta_p, dtype=float) - c, 0.0)
    nu_s = np.sqrt(c * (c + dp_add))
    nu_qs = np.sqrt(1.0 + c * dp_add)
    return ent_f(c) + ent_f(nu_s) - ent_f(nu_qs)


def I_p_eraser_derivs(Delta_p, r0=0.8):
    """
    Exact analytical (I, I', I'') with respect to TOTAL p_S variance Delta_p > c = cosh(2 r0).
    Vectorized or scalar.
    """
    c = math.cosh(2.0 * float(r0))
    dp = np.asarray(Delta_p, dtype=float)
    dp_add = np.maximum(dp - c, 1e-15)
    nu_s = np.sqrt(c * (c + dp_add))
    nu_qs = np.sqrt(1.0 + c * dp_add)

    # f'(nu) = ln((nu + 1)/(nu - 1)) / (2 ln 2), f''(nu) = -1 / ((nu^2 - 1) ln 2)
    fp_s = np.log((nu_s + 1.0) / (nu_s - 1.0)) / (2.0 * LN2)
    fpp_s = -1.0 / ((nu_s * nu_s - 1.0) * LN2)
    fp_qs = np.log((nu_qs + 1.0) / (nu_qs - 1.0)) / (2.0 * LN2)
    fpp_qs = -1.0 / ((nu_qs * nu_qs - 1.0) * LN2)

    ns1 = 0.5 * c / nu_s
    ns2 = -0.25 * c * c / (nu_s ** 3)
    nqs1 = 0.5 * c / nu_qs
    nqs2 = -0.25 * c * c / (nu_qs ** 3)

    val = ent_f(c) + ent_f(nu_s) - ent_f(nu_qs)
    d1 = fp_s * ns1 - fp_qs * nqs1
    d2 = fpp_s * (ns1 ** 2) + fp_s * ns2 - fpp_qs * (nqs1 ** 2) - fp_qs * nqs2
    return val, d1, d2


def build_2d_ols_quadrature(M, N, n_t=100, n_q=100):
    """
    Build exact 2D Gauss-Legendre product quadrature over independent (t_1, Q_perp):
      t_1 = tan(theta), theta in (-pi/2, pi/2), density proportional to cos(theta)^(nu1 - 1), nu1 = M - N + 1
      Q_perp = u / (1 - u), u in (0, 1), U ~ Beta((N-1)/2, (M-N+2)/2).
    Returns (t1_grid, qp_grid, W_2d) each of shape (n_t, n_q) with sum(W_2d) = 1.
    """
    nu1 = float(M - N + 1)
    # 1. t_1 axis via theta in (-pi/2, pi/2)
    xi_t, wi_t = np.polynomial.legendre.leggauss(n_t)
    theta = 0.5 * math.pi * xi_t
    dtheta = 0.5 * math.pi * wi_t
    log_norm_t = math.lgamma(0.5 * (nu1 + 1.0)) - 0.5 * math.log(math.pi) - math.lgamma(0.5 * nu1)
    cos_th = np.cos(theta)
    w_t = np.exp(log_norm_t + (nu1 - 1.0) * np.log(cos_th)) * dtheta
    t1 = np.tan(theta)

    # 2. Q_perp axis via u in (0, 1)
    a = 0.5 * float(N - 1)
    b = 0.5 * float(M - N + 2)
    xi_q, wi_q = np.polynomial.legendre.leggauss(n_q)
    u = 0.5 * (xi_q + 1.0)
    du = 0.5 * wi_q
    log_norm_q = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    w_q = np.exp(log_norm_q + (a - 1.0) * np.log(u) + (b - 1.0) * np.log(1.0 - u)) * du
    qp = u / (1.0 - u)

    t1_grid = t1[:, None]
    qp_grid = qp[None, :]
    W_2d = w_t[:, None] * w_q[None, :]
    return t1_grid, qp_grid, W_2d


def exact_jensen_shift_2d(M, N=20, T=2.0, r0=0.8, n_t=100, n_q=100):
    """
    Compute exact (gamma_MSE*, gamma_QM*, delta_gamma_exact, delta_gamma_CF, moments_check)
    via 2D Gauss-Legendre quadrature and exact analytical first-order root E[I'(Delta_p) dDelta_p/dgamma] = 0.
    """
    c = math.cosh(2.0 * float(r0))
    c_M = float(N) / float(M - N - 1)
    g_mse = float(T) / (float(T) + c * c_M)
    mu_star = c + float(T) * (1.0 - g_mse)
    var_exact = (
        4.0 * (g_mse ** 2) * ((1.0 - g_mse) ** 2) * (float(T) * c / float(M - N - 1))
        + (g_mse ** 4) * (c ** 2) * (2.0 * float(N) * float(M - 1)) / (float(M - N - 1) ** 2 * float(M - N - 3))
    )

    _, I1_mu, I2_mu = I_p_eraser_derivs(mu_star, r0=r0)
    # Closed-form O(1/M^3) shift from predictions_mp3.md
    dg_cf = (
        (float(I2_mu) / abs(float(I1_mu)))
        * (2.0 * c * c * float(N) * (g_mse ** 3) / (float(T) * float(M - N - 1) ** 2))
        * ((1.0 - g_mse) + g_mse * float(N + 2) / float(M - N - 3))
    )

    t1_g, qp_g, W = build_2d_ols_quadrature(M, N, n_t=n_t, n_q=n_q)
    sqrt_T = math.sqrt(float(T))
    sqrt_c = math.sqrt(c)
    one_plus_t1sq = 1.0 + t1_g * t1_g

    def delta_and_deriv(g):
        a_term = (1.0 - g) * sqrt_T - g * sqrt_c * t1_g
        da_dg = -sqrt_T - sqrt_c * t1_g
        dp = c + a_term * a_term + (g * g) * c * one_plus_t1sq * qp_g
        ddp_dg = 2.0 * a_term * da_dg + 2.0 * g * c * one_plus_t1sq * qp_g
        return dp, ddp_dg

    # Moment verification at g_mse
    dp_mse, _ = delta_and_deriv(g_mse)
    mean_quad = float(np.sum(W * dp_mse))
    var_quad = float(np.sum(W * ((dp_mse - mean_quad) ** 2)))

    def dI_dg(g):
        dp, ddp = delta_and_deriv(g)
        _, I1, _ = I_p_eraser_derivs(dp, r0=r0)
        return float(np.sum(W * I1 * ddp))

    # Bracket root near g_mse (dI/dg > 0 at g_mse, < 0 above gamma_QM*)
    lo = max(1e-4, g_mse - 0.02)
    hi = min(0.999999, g_mse + max(0.05, 5.0 * dg_cf))
    while dI_dg(lo) < 0.0:
        lo = max(1e-6, lo - 0.05)
    while dI_dg(hi) > 0.0:
        hi = min(0.9999999, 0.5 * (hi + 1.0))

    # Bisection to 1e-13
    flo = dI_dg(lo)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if abs(hi - lo) < 1e-13:
            break
        fm = dI_dg(mid)
        if flo * fm <= 0.0:
            hi = mid
        else:
            lo, flo = mid, fm
    g_qm = 0.5 * (lo + hi)
    dg_exact = g_qm - g_mse

    dp_qm, _ = delta_and_deriv(g_qm)
    I_qm = float(np.sum(W * I_p_eraser_total(dp_qm, r0=r0)))
    I_mse = float(np.sum(W * I_p_eraser_total(dp_mse, r0=r0)))

    return {
        "M": M,
        "g_mse": g_mse,
        "g_qm": g_qm,
        "dg_exact": dg_exact,
        "dg_cf": dg_cf,
        "rel_err": abs(dg_cf / dg_exact - 1.0) if dg_exact != 0.0 else float("inf"),
        "I_mse": I_mse,
        "I_qm": I_qm,
        "mean_err": abs(mean_quad - mu_star),
        "var_err": abs(var_quad - var_exact),
        "mu_star": mu_star,
        "var_exact": var_exact,
        "I1_mu": float(I1_mu),
        "I2_mu": float(I2_mu),
    }
