"""
Core engine for Batch MP1: Quantum Photocurrent Z-Streams, Vecchia Bounded Memory,
Finite-Sample Cotton Schur Damping, and Multi-Crawler Pooling.

Pure NumPy (no scipy imports).
Conventions match akcore.py / ajcore.py / microprediction-scoping.md:
  [x, p] = 2i, vacuum I_2, entropies in bits, KL losses in nats, kappa = 1, default r0 = 0.5.
Author: Gemini 4 Neon (Antigravity), 2026-12-16.
Predictions: predictions_mp1.md (SHA-256 59a57d7f2441929d..., registration commit 8448b6f).
"""
import numpy as np

R0 = 0.5
LN2 = float(np.log(2.0))

OMEGA1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
OMEGA2 = np.array([
    [0.0, 1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
    [0.0, 0.0, -1.0, 0.0],
], dtype=float)


def ent_f(nu):
    """Bosonic von Neumann entropy in bits for symplectic eigenvalue(s) nu >= 1 (vectorized)."""
    arr = np.asarray(nu, dtype=float)
    t = np.maximum(0.5 * (arr - 1.0), 0.0)
    out = (1.0 + t) * np.log1p(t) / LN2
    mask = t > 0.0
    out = np.where(mask, out - np.where(mask, t * np.log2(np.where(mask, t, 1.0)), 0.0), out)
    return out


def symp_eigs_2mode_batch(V_batch):
    """
    Exact symplectic eigenvalues (nu1 <= nu2) for a batch (..., 4, 4) of symmetric PD covariances
    via Cholesky + Hermitian eigvalsh(1j * L^T Omega L).
    """
    Vsym = 0.5 * (V_batch + np.swapaxes(V_batch, -1, -2))
    L = np.linalg.cholesky(Vsym)
    M = 1j * (np.swapaxes(L, -1, -2) @ OMEGA2 @ L)
    M = 0.5 * (M + np.swapaxes(M.conj(), -1, -2))
    ev = np.linalg.eigvalsh(M)
    return ev[..., 2:]


def symp_eigs_1mode_batch(V2_batch):
    """Exact single-mode symplectic eigenvalue sqrt(det V2) for a batch (..., 2, 2)."""
    det = V2_batch[..., 0, 0] * V2_batch[..., 1, 1] - V2_batch[..., 0, 1] * V2_batch[..., 1, 0]
    return np.sqrt(np.maximum(det, 1.0))


def I_qs_batch(V_batch):
    """Quantum mutual information I(Q:S) in bits for a batch (..., 4, 4) of covariances."""
    nu_q = symp_eigs_1mode_batch(V_batch[..., :2, :2])
    nu_s = symp_eigs_1mode_batch(V_batch[..., 2:, 2:])
    nu_qs = symp_eigs_2mode_batch(V_batch)
    return ent_f(nu_q) + ent_f(nu_s) - np.sum(ent_f(nu_qs), axis=-1)


def I_qs_single(V):
    return float(I_qs_batch(np.asarray(V, dtype=float)[None, :, :])[0])


def init_tmsv(r0=R0):
    c, s = float(np.cosh(2.0 * r0)), float(np.sinh(2.0 * r0))
    return np.array([
        [c, 0.0, s, 0.0],
        [0.0, c, 0.0, -s],
        [s, 0.0, c, 0.0],
        [0.0, -s, 0.0, c],
    ], dtype=float)


def rot2(theta):
    ct, st = float(np.cos(theta)), float(np.sin(theta))
    return np.array([[ct, st], [-st, ct]], dtype=float)


def build_joint_qsy(T, N, omega=0.0, alpha=0.0, nbar=0.0, eta_d=1.0, r0=R0):
    """
    Build exact (4 + N) x (4 + N) joint covariance of (r_Q, r_S(T), y_1, ..., y_N)
    under pure QND monitoring (lambda = 0, kappa = 1) with Strang splitting:
      R(omega dt / 2) -> M(0, sqrt(dt)) -> homodyne(alpha, eta_d) -> R(omega dt / 2).

    Returns (V_un, B_QY, B_SY, D) with shapes (4,4), (2,N), (2,N), (N,N).
    """
    dt = float(T) / int(N)
    g = float(np.sqrt(dt))
    v = 2.0 * float(nbar) + 1.0
    v_eff = v + (1.0 - float(eta_d)) / float(eta_d)
    ca, sa = float(np.cos(alpha)), float(np.sin(alpha))
    Rhalf = rot2(0.5 * float(omega) * dt)

    # Maintain covariance of current state [Q(0:2), S(2:4), Y(4:4+k)]
    cov = np.zeros((4 + N, 4 + N), dtype=float)
    cov[:4, :4] = init_tmsv(r0)

    for k in range(N):
        dim = 4 + k
        # 1. Half-rotation on S (indices 2:4): left-multiply rows, right-multiply cols
        if omega != 0.0:
            cov[2:4, :dim] = Rhalf @ cov[2:4, :dim]
            cov[:dim, 2:4] = cov[:dim, 2:4] @ Rhalf.T

        # 2. Collision M(0, g) with fresh bath mode E_k (cov v I_2) and homodyne y_k
        # x_S' = x_S, p_S' = p_S - g p_E
        # y_k = (x_E + g x_S) cos(alpha) + p_E sin(alpha) + xi_det
        col_xS = cov[:dim, 2].copy()
        cov_y = g * ca * col_xS
        cov_y[3] -= g * v * sa  # Cov(p_S', y_k) gets -g v sin(alpha)
        var_y = v_eff + (g * ca) ** 2 * cov[2, 2]

        # Back-action heating on p_S'
        cov[3, 3] += (g ** 2) * v

        # Append y_k at index dim
        cov[:dim, dim] = cov_y
        cov[dim, :dim] = cov_y
        cov[dim, dim] = var_y

        # 3. Second half-rotation on S (now dim + 1 variables total)
        dim_new = dim + 1
        if omega != 0.0:
            cov[2:4, :dim_new] = Rhalf @ cov[2:4, :dim_new]
            cov[:dim_new, 2:4] = cov[:dim_new, 2:4] @ Rhalf.T

    cov = 0.5 * (cov + cov.T)
    V_un = cov[:4, :4].copy()
    B_QY = cov[:2, 4:].copy()
    B_SY = cov[2:4, 4:].copy()
    D = cov[4:, 4:].copy()
    return V_un, B_QY, B_SY, D


def vecchia_kl_and_zstream(D, m):
    """
    Given N x N photocurrent covariance D and Vecchia lag window m (0 <= m <= N-1):
    Compute:
      - sigma2_oracle: exact conditional variances (sigma_k^*)^2 from Cholesky of D
      - sigma2_vec: exact Vecchia m-lag conditional variances (sigma_k^(m))^2
      - kl_nats: total excess KL = 0.5 * sum_k ln(sigma2_vec[k] / sigma2_oracle[k])
      - A_vec: lower-triangular linear map z^(m) = A_vec Y (so Cov(z^(m)) = A_vec D A_vec^T)
    """
    N = D.shape[0]
    L = np.linalg.cholesky(0.5 * (D + D.T))
    sigma2_oracle = np.diag(L) ** 2

    sigma2_vec = np.empty(N, dtype=float)
    A_vec = np.zeros((N, N), dtype=float)

    for k in range(N):
        lo = max(0, k - m)
        if lo == k:
            s2 = D[k, k]
            sigma2_vec[k] = s2
            A_vec[k, k] = 1.0 / np.sqrt(s2)
        else:
            D_sub = D[lo:k, lo:k]
            d_k = D[lo:k, k]
            w = np.linalg.solve(D_sub, d_k)
            s2 = float(D[k, k] - d_k @ w)
            sigma2_vec[k] = s2
            inv_sd = 1.0 / np.sqrt(s2)
            A_vec[k, k] = inv_sd
            A_vec[k, lo:k] = -inv_sd * w

    kl_nats = 0.5 * float(np.sum(np.log(sigma2_vec / sigma2_oracle)))
    return sigma2_oracle, sigma2_vec, kl_nats, A_vec


def qnd_vecchia_kl_continuum(T, tau_m, r0=R0, v=1.0):
    c = float(np.cosh(2.0 * r0))
    return 0.5 * (c * (T - tau_m) / (v + c * tau_m) - np.log((v + c * T) / (v + c * tau_m)))


def qnd_vecchia_kl_discrete(T, N, m, r0=R0, v=1.0):
    dt = float(T) / int(N)
    c = float(np.cosh(2.0 * r0))
    if m >= N - 1:
        return 0.0
    s2_m = v * (1.0 + (c / v) * (m + 1) * dt) / (1.0 + (c / v) * m * dt)
    ks = np.arange(m + 1, N + 1, dtype=float)
    s2_opt = v * (1.0 + (c / v) * ks * dt) / (1.0 + (c / v) * (ks - 1.0) * dt)
    return 0.5 * float(np.sum(np.log(s2_m / s2_opt)))


def build_V_fb_batch(V_un, B_QY, B_SY, D, W_batch, gammas, mode="2d"):
    """
    Compute exact CPTP post-feedback covariance V_fb(gamma; W) for a batch of learned filters.
    W_batch:
      - mode="1d_p": shape (S, N) estimating p_S(T) from Y; displacement only on p_S (row 3).
      - mode="2d":   shape (S, 2, N) estimating (x_S(T), p_S(T)) from Y.
    gammas: 1D array of shape (G,).
    Returns V_fb of shape (G, S, 4, 4).
    """
    gammas = np.asarray(gammas, dtype=float)
    G = len(gammas)
    S = W_batch.shape[0]
    V_out = np.broadcast_to(V_un, (G, S, 4, 4)).copy()

    if mode == "1d_p":
        # W_batch is (S, N), acting on index 3 (p_S)
        # B_SY[1, :] is Cov(p_S, Y), B_QY is (2, N)
        b_py = B_SY[1, :]  # (N,)
        # Cross terms:
        # B_QY @ W^T -> (S, 2)
        bqw = W_batch @ B_QY.T  # (S, 2)
        # B_SY @ W^T -> (S, 2): row 0 = Cov(x_S, W Y), row 1 = Cov(p_S, W Y)
        bsw = W_batch @ B_SY.T  # (S, 2)
        # W D W^T -> (S,)
        wdw = np.einsum("si,ij,sj->s", W_batch, D, W_batch)

        g1 = gammas[:, None]       # (G, 1)
        g2 = (gammas ** 2)[:, None]
        # (Q, p_S) block: indices (0:2, 3) and (3, 0:2)
        V_out[:, :, 0:2, 3] -= g1[:, :, None] * bqw[None, :, :]
        V_out[:, :, 3, 0:2] -= g1[:, :, None] * bqw[None, :, :]
        # (x_S, p_S) off-diagonal: indices (2, 3) and (3, 2)
        V_out[:, :, 2, 3] -= g1 * bsw[None, :, 0]
        V_out[:, :, 3, 2] -= g1 * bsw[None, :, 0]
        # (p_S, p_S) variance: index (3, 3)
        V_out[:, :, 3, 3] += -2.0 * g1 * bsw[None, :, 1] + g2 * wdw[None, :]
        return V_out

    elif mode == "2d":
        # W_batch is (S, 2, N)
        # B_QY @ W^T -> (S, 2, 2)
        bqw = np.einsum("ai,sbi->sab", B_QY, W_batch)
        # B_SY @ W^T -> (S, 2, 2)
        bsw = np.einsum("ai,sbi->sab", B_SY, W_batch)
        # W D W^T -> (S, 2, 2)
        wdw = np.einsum("sai,ij,sbj->sab", W_batch, D, W_batch)

        g1 = gammas[:, None, None, None]
        g2 = (gammas ** 2)[:, None, None, None]
        V_out[:, :, 0:2, 2:4] -= g1 * bqw[None, :, :, :]
        V_out[:, :, 2:4, 0:2] -= g1 * np.swapaxes(bqw, -1, -2)[None, :, :, :]
        V_out[:, :, 2:4, 2:4] += (
            -g1 * (bsw + np.swapaxes(bsw, -1, -2))[None, :, :, :]
            + g2 * wdw[None, :, :, :]
        )
        return V_out
    else:
        raise ValueError(f"Unknown mode: {mode}")


def sample_ols_filters(B_SY, D, V_SS, M, S_MC, rng, mode="2d", cal_noise_I=0.0):
    """
    Simulate S_MC independent zero-mean OLS training runs on M calibration shots.
      Y_tr ~ N(0, D) of shape (S_MC, M, N)
      S_tr = Y_tr W^{*T} + E_tr, E_tr ~ N(0, V_SS_c + cal_noise_I * I)
      W_hat^T = (Y_tr^T Y_tr)^{-1} (Y_tr^T S_tr)
    """
    N = D.shape[0]
    L_D = np.linalg.cholesky(0.5 * (D + D.T))

    if mode == "1d_p":
        b = B_SY[1, :]  # (N,)
        w_star = np.linalg.solve(D, b)  # (N,)
        v_res = float(V_SS[1, 1] - b @ w_star) + float(cal_noise_I)
        sd_res = float(np.sqrt(max(v_res, 0.0)))

        # Process in chunks to keep peak RAM tiny
        W_out = np.empty((S_MC, N), dtype=float)
        chunk = 500
        for i0 in range(0, S_MC, chunk):
            i1 = min(S_MC, i0 + chunk)
            bs = i1 - i0
            Z_Y = rng.standard_normal((bs, M, N))
            Y_tr = Z_Y @ L_D.T  # (bs, M, N)
            E_tr = sd_res * rng.standard_normal((bs, M))
            S_tr = np.einsum("bmn,n->bm", Y_tr, w_star) + E_tr  # (bs, M)
            G_mat = np.einsum("bmi,bmj->bij", Y_tr, Y_tr)       # (bs, N, N)
            rhs = np.einsum("bmi,bm->bi", Y_tr, S_tr)           # (bs, N)
            W_out[i0:i1] = np.linalg.solve(G_mat, rhs[..., None])[..., 0]
        return W_out

    elif mode == "2d":
        W_star = np.linalg.solve(D, B_SY.T).T  # (2, N)
        V_res = V_SS - B_SY @ W_star.T + float(cal_noise_I) * np.eye(2)
        L_res = np.linalg.cholesky(0.5 * (V_res + V_res.T))

        W_out = np.empty((S_MC, 2, N), dtype=float)
        chunk = 500
        for i0 in range(0, S_MC, chunk):
            i1 = min(S_MC, i0 + chunk)
            bs = i1 - i0
            Z_Y = rng.standard_normal((bs, M, N))
            Y_tr = Z_Y @ L_D.T
            E_tr = rng.standard_normal((bs, M, 2)) @ L_res.T
            S_tr = np.einsum("bmn,pn->bmp", Y_tr, W_star) + E_tr  # (bs, M, 2)
            G_mat = np.einsum("bmi,bmj->bij", Y_tr, Y_tr)         # (bs, N, N)
            rhs = np.einsum("bmi,bmp->bip", Y_tr, S_tr)           # (bs, N, 2)
            Wt = np.linalg.solve(G_mat, rhs)                      # (bs, N, 2)
            W_out[i0:i1] = np.swapaxes(Wt, -1, -2)                # (bs, 2, N)
        return W_out
    else:
        raise ValueError(f"Unknown mode: {mode}")


def analytical_wishart_V_fb(V_un, B_QY, B_SY, D, M, gamma, mode="2d", cal_noise_I=0.0):
    """Exact analytical Wishart ensemble-averaged covariance E[V_fb(gamma; W_hat)]."""
    N = D.shape[0]
    c_M = float(N) / float(M - N - 1)
    V_bar = V_un.copy()
    V_SS = V_un[2:4, 2:4]

    if mode == "1d_p":
        b = B_SY[1, :]
        w_star = np.linalg.solve(D, b)
        delta_p = float(b @ w_star)
        v_res = float(V_SS[1, 1] - delta_p) + float(cal_noise_I)
        bqw = B_QY @ w_star
        bsw = B_SY @ w_star
        V_bar[0:2, 3] -= gamma * bqw
        V_bar[3, 0:2] -= gamma * bqw
        V_bar[2, 3] -= gamma * bsw[0]
        V_bar[3, 2] -= gamma * bsw[0]
        V_bar[3, 3] += -gamma * (2.0 - gamma) * delta_p + (gamma ** 2) * c_M * v_res
        return V_bar

    elif mode == "2d":
        W_star = np.linalg.solve(D, B_SY.T).T
        dV_SS = B_SY @ W_star.T
        V_res = V_SS - dV_SS + float(cal_noise_I) * np.eye(2)
        bqw = B_QY @ W_star.T
        V_bar[0:2, 2:4] -= gamma * bqw
        V_bar[2:4, 0:2] -= gamma * bqw.T
        V_bar[2:4, 2:4] += -gamma * (2.0 - gamma) * dV_SS + (gamma ** 2) * c_M * V_res
        return V_bar
    else:
        raise ValueError(f"Unknown mode: {mode}")


def build_crawler_cov(kA=6, kB=2, var_etaA=2.0, var_xiA=0.4, var_etaB=0.6, var_xiB=0.4, cov_AB=1.0):
    """Build K x K correlated crawler error covariance Sigma_eps for Cluster A (kA) and Cluster B (kB)."""
    K = kA + kB
    S = np.zeros((K, K), dtype=float)
    S[:kA, :kA] = var_etaA + var_xiA * np.eye(kA)
    S[kA:, kA:] = var_etaB + var_xiB * np.eye(kB)
    S[:kA, kA:] = cov_AB
    S[kA:, :kA] = cov_AB
    return S


def block_schur_weights(Sigma, gamma, kA=6):
    """
    Cotton block-Schur damped covariance:
      Sigma(gamma) = (1 - gamma) * block_diag(A, D) + gamma * Sigma
    Unconstrained minimum-variance pooling weights w(gamma) = Sigma(gamma)^{-1} 1 / (1^T Sigma(gamma)^{-1} 1).
    Works for a single (K, K) matrix or a batch (..., K, K).
    """
    S_damped = Sigma.copy()
    S_damped[..., :kA, kA:] *= gamma
    S_damped[..., kA:, :kA] *= gamma
    K = Sigma.shape[-1]
    ones = np.ones(Sigma.shape[:-1] + (1,), dtype=float)
    x = np.linalg.solve(S_damped, ones)[..., 0]
    return x / np.sum(x, axis=-1, keepdims=True)


def I_p_eraser_from_delta(delta_p, r0=R0):
    """Exact I(Q:S_fb) in bits for TMSV(r0) with added p_S variance delta_p >= 0 (vectorized)."""
    c = float(np.cosh(2.0 * r0))
    dp = np.asarray(delta_p, dtype=float)
    nu_s = np.sqrt(c * (c + dp))
    nu_qs = np.sqrt(1.0 + c * dp)
    return ent_f(c) + ent_f(nu_s) - ent_f(nu_qs)
