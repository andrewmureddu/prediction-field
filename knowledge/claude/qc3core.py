"""
qc3core.py — Exact Tree-Schur Leaf GP-UCB (Variance-Aware CG-HSTS v2.1),
two-shell zero-mean-split 1,024-leaf 4-spectator quantum trees, Weingarten
Dephase-vs-Reset Release duality, and L in {4, 6, 8} MIPT MBF scaling engine
for Batch QC3.

Implements:
  - Exact two-pass Tree-Schur belief propagation & Variance-Aware CG-HSTS v2.1
    (general depth L, affine-invariant noise regularization, coarse
    heteroscedastic subtree multipliers, Van der Corput bit-reversed tie-break,
    and Posterior-LCB recommendation)
  - Prior-Free CG-HSTS v2.0, Standard UCT (robust most-visited), and Uniform
    Random Search for arbitrary tree depth L and Binomial-shot or Gaussian-GP
    observations
  - Exact 256-leaf QC2-5 quantum tree, 1,024-leaf ultrametric Cantor GP, and
    1,024-leaf 4-spectator (00=1Y, 01=2Y, 10=1X+1Y, 11=2X+2Y) two-shell
    exact zero-mean-split quantum compilation tree
  - Exact Haar 2-frame Weingarten single-measurement Dephase-vs-Reset duality
    and L in {4, 6, 8} pre-scrambled brickwork MIPT & MBF simulation

Pure NumPy + stdlib math only (no scipy, no mpmath).
Author: Gemini 4 Carbon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import math
import numpy as np


# ---------------------------------------------------------------------------
# Basic quantum & information-theory primitives
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=np.complex128)


def vn_entropy_bits(rho: np.ndarray) -> float:
    h = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(h)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def qubit_entropy_from_2x2(rho2: np.ndarray) -> float:
    """Fast exact von Neumann entropy in bits of a normalized 2x2 Hermitian density matrix."""
    tr = float(np.real(rho2[0, 0] + rho2[1, 1]))
    if tr <= 1e-15:
        return 0.0
    a = float(np.real(rho2[0, 0])) / tr
    d = float(np.real(rho2[1, 1])) / tr
    b2 = float(np.abs(rho2[0, 1]) ** 2) / (tr * tr)
    disc = math.sqrt(max(0.0, (a - d) * (a - d) + 4.0 * b2))
    lam1 = 0.5 * (a + d + disc)
    lam2 = 0.5 * (a + d - disc)
    ent = 0.0
    if lam1 > 1e-15:
        ent -= lam1 * math.log2(lam1)
    if lam2 > 1e-15:
        ent -= lam2 * math.log2(lam2)
    return ent


def partial_trace_Q_S(rho: np.ndarray, dim_S: int):
    r = rho.reshape(2, dim_S, 2, dim_S)
    rho_Q = np.einsum("aibi->ab", r)
    rho_S = r[0, :, 0, :] + r[1, :, 1, :]
    return rho_Q, rho_S


def mutual_info_QS(rho: np.ndarray, dim_S: int) -> float:
    rho_Q, rho_S = partial_trace_Q_S(rho, dim_S)
    return qubit_entropy_from_2x2(rho_Q) + vn_entropy_bits(rho_S) - vn_entropy_bits(rho)


def bit_reverse(val: int, n_bits: int) -> int:
    out = 0
    for _ in range(n_bits):
        out = (out << 1) | (val & 1)
        val >>= 1
    return out


def bit_reverse_table(L: int) -> np.ndarray:
    N = 1 << L
    return np.array([bit_reverse(x, L) for x in range(N)], dtype=np.int64)


def paired_t_stat(diff: np.ndarray) -> float:
    """Paired t-statistic for mean(diff) > 0."""
    diff = np.asarray(diff, dtype=np.float64)
    n = len(diff)
    sd = float(np.std(diff, ddof=1))
    if sd <= 1e-15:
        return 0.0
    return float(np.mean(diff) / (sd / math.sqrt(n)))


# ---------------------------------------------------------------------------
# Spectator phasors & quantum compilation trees (N = 256 and N = 1024)
# ---------------------------------------------------------------------------
def spectator_phasors_1d(sigma: float, rho: float, bases, p_ro: float = 0.02, n_gh: int = 64):
    eta_ro = 1.0 - 2.0 * p_ro
    Ka = len(bases)
    x, w = np.polynomial.hermite.hermgauss(n_gh)
    w = w / np.sqrt(np.pi)
    phi_S = np.sqrt(2.0) * sigma * x
    eff = eta_ro * np.exp(-0.5 * (1.0 - rho ** 2) * sigma ** 2)

    trig = np.empty((Ka, n_gh), dtype=np.float64)
    for j, b in enumerate(bases):
        trig[j] = eff * (np.sin(rho * phi_S) if b == "Y" else np.cos(rho * phi_S))

    n_out = 1 << Ka
    M_out = np.empty((n_out, Ka), dtype=np.float64)
    for idx in range(n_out):
        for j in range(Ka):
            M_out[idx, j] = 1.0 if ((idx >> (Ka - 1 - j)) & 1) else -1.0

    probs = np.ones((n_out, n_gh), dtype=np.float64)
    for j in range(Ka):
        probs *= 0.5 * (1.0 + M_out[:, j : j + 1] * trig[j : j + 1, :])

    Z_out = probs @ (np.exp(-1j * phi_S) * w)
    return M_out, Z_out


def build_qc25_tree_coherence(sigma: float = 1.5, rho: float = 1.0, p_ro: float = 0.02) -> np.ndarray:
    """Exact 256-leaf (L = 8) 2Y vs 1X+1Y tree from Batch QC2-5."""
    _, Z_2y = spectator_phasors_1d(sigma, rho, ("Y", "Y"), p_ro=p_ro, n_gh=64)
    _, Z_xy = spectator_phasors_1d(sigma, rho, ("X", "Y"), p_ro=p_ro, n_gh=64)
    C = np.empty(256, dtype=np.float64)
    for x in range(256):
        basis = (x >> 7) & 1
        kp = (((x >> 6) & 1) << 3) | (((x >> 4) & 1) << 2) | (((x >> 2) & 1) << 1) | (x & 1)
        km = (((x >> 5) & 1) << 2) | (((x >> 3) & 1) << 1) | ((x >> 1) & 1)
        tp = (kp + 0.5) * np.pi / 16.0
        tm = (km + 0.5) * np.pi / 8.0
        if basis == 0:
            angs = np.array([-tp, -tm, +tm, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_2y)
        else:
            angs = np.array([-tm, +tm, -tp, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_xy)
        C[x] = float(np.real(zt))
    return C


def build_qc33_4spec_tree_coherence(sigma: float = 1.5, rho: float = 0.95, p_ro: float = 0.02) -> np.ndarray:
    """
    Exact 1,024-leaf (L = 10) 4-spectator two-shell zero-mean-split quantum tree:
      top 2 bits (b1, b0): 00 = 1Y, 01 = 2Y, 10 = 1X+1Y, 11 = 2X+2Y
      lower 8 bits: Morton-interleaved (p2, m2, z1, p1, m1, z0, p0, m0)
        kp in {0..7}, km in {0..7}, k0 in {0..3}.
    All four 256-leaf quadrants share identical coarse mean to machine precision.
    """
    _, Z_1y = spectator_phasors_1d(sigma, rho, ("Y",), p_ro=p_ro, n_gh=64)
    _, Z_2y = spectator_phasors_1d(sigma, rho, ("Y", "Y"), p_ro=p_ro, n_gh=64)
    _, Z_xy = spectator_phasors_1d(sigma, rho, ("X", "Y"), p_ro=p_ro, n_gh=64)
    M_2x2y, Z_2x2y = spectator_phasors_1d(sigma, rho, ("X", "X", "Y", "Y"), p_ro=p_ro, n_gh=64)

    SX = M_2x2y[:, 0] + M_2x2y[:, 1]
    SY = M_2x2y[:, 2] + M_2x2y[:, 3]

    C = np.empty(1024, dtype=np.float64)
    for x in range(1024):
        quad = (x >> 8) & 3
        kp = (((x >> 7) & 1) << 2) | (((x >> 4) & 1) << 1) | ((x >> 1) & 1)
        km = (((x >> 6) & 1) << 2) | (((x >> 3) & 1) << 1) | (x & 1)
        k0 = (((x >> 5) & 1) << 1) | ((x >> 2) & 1)

        tp = (kp + 0.5) * np.pi / 8.0
        tm = (km + 0.5) * np.pi / 8.0
        t0 = (k0 + 0.5) * np.pi / 4.0

        if quad == 0:
            # 1Y: 0=(-), 1=(+)
            angs = np.array([-tp, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_1y)
        elif quad == 1:
            # 2Y: 0=(--), 1=(-+), 2=(+-), 3=(++)
            angs = np.array([-tp, -tm, +tm, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_2y)
        elif quad == 2:
            # 1X+1Y: 0=(--), 1=(-+), 2=(+-), 3=(++)
            angs = np.array([-tm, +tm, -tp, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_xy)
        else:
            # 2X+2Y: bijective (km - kp) mod 8 midpoint on SX=0, SY=+-2; symmetric t0 on SY=0
            tmid = (((km - kp) % 8) + 0.5) * np.pi / 8.0
            angs = np.empty(16, dtype=np.float64)
            for idx in range(16):
                sy = SY[idx]
                sx = SX[idx]
                if sy != 0.0:
                    sgn = 1.0 if sy > 0.0 else -1.0
                    if sx > 0.0:
                        angs[idx] = sgn * tp
                    elif sx < 0.0:
                        angs[idx] = sgn * tm
                    else:
                        angs[idx] = sgn * tmid
                else:
                    angs[idx] = t0 if sx >= 0.0 else (np.pi - t0)
            zt = np.sum(np.exp(1j * angs) * Z_2x2y)
        C[x] = float(np.real(zt))
    return C


def sample_cantor_gp_landscape(L: int, beta: float, rng: np.random.Generator) -> np.ndarray:
    """
    Sample exact ultrametric Cantor GP landscape on N = 2^L leaves with edge
    increments eps_c ~ N(0, 2^(-beta * k)) for shells k = 1..L.
    """
    N = 1 << L
    f_node = np.zeros(2 * N, dtype=np.float64)
    for k in range(1, L + 1):
        sd = math.sqrt(2.0 ** (-beta * k))
        c_start = 1 << k
        c_end = 1 << (k + 1)
        p_start = 1 << (k - 1)
        p_end = 1 << k
        f_node[c_start:c_end] = np.repeat(f_node[p_start:p_end], 2) + rng.normal(0.0, sd, size=(c_end - c_start))
    return f_node[N:].copy()


# ---------------------------------------------------------------------------
# Exact Two-Pass Tree-Schur Belief Propagation & Matrix GP Equivalence Check
# ---------------------------------------------------------------------------
def tree_schur_posterior(
    L: int,
    n_leaf: np.ndarray,
    S_leaf: np.ndarray,
    v_edge: np.ndarray,
    sig2_meas: float,
    mu0: float,
    V0: float,
):
    """
    Exact two-pass upward/downward Tree-Schur belief propagation on binary tree
    of depth L (N = 2^L leaves). Returns (mu_leaf, V_leaf) of length N.
    """
    N = 1 << L
    pi_up = np.zeros(2 * N, dtype=np.float64)
    h_up = np.zeros(2 * N, dtype=np.float64)
    pi_msg = np.zeros(2 * N, dtype=np.float64)
    h_msg = np.zeros(2 * N, dtype=np.float64)

    inv_sig2 = 1.0 / sig2_meas
    pi_up[N:] = n_leaf * inv_sig2
    h_up[N:] = S_leaf * inv_sig2

    for k in range(L, 0, -1):
        c_start = 1 << k
        c_end = 1 << (k + 1)
        denom = 1.0 + v_edge[c_start:c_end] * pi_up[c_start:c_end]
        pm = pi_up[c_start:c_end] / denom
        hm = h_up[c_start:c_end] / denom
        pi_msg[c_start:c_end] = pm
        h_msg[c_start:c_end] = hm
        p_start = 1 << (k - 1)
        p_end = 1 << k
        pi_up[p_start:p_end] = pm[0::2] + pm[1::2]
        h_up[p_start:p_end] = hm[0::2] + hm[1::2]

    pi0 = 1.0 / V0
    h0 = pi0 * mu0
    pi_up[1] += pi0
    h_up[1] += h0

    pi_post = np.zeros(2 * N, dtype=np.float64)
    h_post = np.zeros(2 * N, dtype=np.float64)
    pi_post[1] = pi_up[1]
    h_post[1] = h_up[1]

    for k in range(1, L + 1):
        p_start = 1 << (k - 1)
        p_end = 1 << k
        c_start = 1 << k
        c_end = 1 << (k + 1)
        pp = np.repeat(pi_post[p_start:p_end], 2)
        hp = np.repeat(h_post[p_start:p_end], 2)
        pi_cav = np.maximum(0.0, pp - pi_msg[c_start:c_end])
        h_cav = hp - h_msg[c_start:c_end]
        denom = 1.0 + v_edge[c_start:c_end] * pi_cav
        pi_down = pi_cav / denom
        h_down = h_cav / denom
        pi_post[c_start:c_end] = pi_up[c_start:c_end] + pi_down
        h_post[c_start:c_end] = h_up[c_start:c_end] + h_down

    V_leaf = 1.0 / pi_post[N:]
    mu_leaf = V_leaf * h_post[N:]
    return mu_leaf, V_leaf


def build_ultrametric_cov_matrix(L: int, v_edge: np.ndarray, V0: float) -> np.ndarray:
    """Explicit N x N covariance matrix K_{xy} = V0 + sum_{m=1..LCA(x,y)} v_edge(w_m(x))."""
    N = 1 << L
    K = np.full((N, N), V0, dtype=np.float64)
    for k in range(1, L + 1):
        block_sz = 1 << (L - k)
        c_start = 1 << k
        for idx in range(1 << k):
            v = v_edge[c_start + idx]
            lo = idx * block_sz
            hi = lo + block_sz
            K[lo:hi, lo:hi] += v
    return K


# ---------------------------------------------------------------------------
# Search Algorithms: CG-HSTS v2.1, CG-HSTS v2.0, Standard UCT, Uniform Random
# ---------------------------------------------------------------------------
def _draw_obs(f_val: float, obs_mode: str, obs_param: float, rng: np.random.Generator) -> float:
    if obs_mode == "binomial":
        n_shots = int(obs_param)
        p_plus = min(max(0.5 * (1.0 + f_val), 0.0), 1.0)
        return 2.0 * (rng.binomial(n_shots, p_plus) / n_shots) - 1.0
    else:
        return float(f_val + rng.normal(0.0, obs_param))


def run_cg_hsts_v21(
    f_true: np.ndarray,
    L: int,
    T: int,
    obs_mode: str,
    obs_param: float,
    rng: np.random.Generator,
    c_ucb: float = 0.85,
    beta_lcb: float = 0.50,
) -> int:
    """
    Variance-Aware CG-HSTS v2.1 (exact specification frozen in predictions_qc3.md):
      1. Affine-invariant Empirical-Bayes noise & total signal energy prior tau_{0,k}^2
      2. Bottom-up Haar spectrum + coarse heteroscedastic subtree variance multipliers
      3. Exact two-pass Tree-Schur leaf GP-UCB with Van der Corput bit-reversed tie-break
      4. Posterior-LCB final recommendation among visited leaves
    """
    N = 1 << L
    br_rank = bit_reverse_table(L)

    n_leaf = np.zeros(N, dtype=np.int64)
    S_leaf = np.zeros(N, dtype=np.float64)
    mean_leaf = np.zeros(N, dtype=np.float64)
    M2_leaf = np.zeros(N, dtype=np.float64)
    df_within = 0

    n_node = np.zeros(2 * N, dtype=np.int64)
    S_node = np.zeros(2 * N, dtype=np.float64)
    mean_node = np.zeros(2 * N, dtype=np.float64)
    M2_node = np.zeros(2 * N, dtype=np.float64)

    prior_weights = np.array([2.0 ** (-0.7 * k) for k in range(1, L + 1)], dtype=np.float64)
    prior_weights /= float(np.sum(prior_weights))

    # Coarse shells whose parents have > 128 leaves (k=1 for L=8; k in {1,2} for L=10)
    k_het_max = 1 if L <= 8 else 2

    tau2 = np.zeros(L + 1, dtype=np.float64)
    v_edge = np.zeros(2 * N, dtype=np.float64)

    def compute_posterior():
        n_tot = int(n_node[1])
        V_tot = float(M2_node[1] / (n_tot - 1)) if n_tot >= 2 else 0.50

        if df_within >= 2:
            ss_noise = float(np.sum(M2_leaf))
            df_noise = int(df_within)
        else:
            q_fine = 0.0
            df_fine = 0
            for k in range(L // 2 + 1, L + 1):
                p_start = 1 << (k - 1)
                p_end = 1 << k
                for w in range(p_start, p_end):
                    n0, n1 = int(n_node[2 * w]), int(n_node[2 * w + 1])
                    if n0 > 0 and n1 > 0:
                        dw = 0.5 * (S_node[2 * w] / n0 - S_node[2 * w + 1] / n1)
                        hw = (2.0 * n0 * n1) / (n0 + n1)
                        q_fine += 2.0 * hw * (dw * dw)
                        df_fine += 1
            ss_noise = q_fine
            df_noise = df_fine

        sig2_hat = max((ss_noise + 2.0 * (0.5 * V_tot)) / (df_noise + 2.0), 1e-4)
        V_sig = max(V_tot - sig2_hat, 0.25 * sig2_hat)

        cur_sig2 = sig2_hat
        for k in range(L, 0, -1):
            p_start = 1 << (k - 1)
            p_end = 1 << k
            H_k = 0.0
            D2_k = 0.0
            m_k = 0
            for w in range(p_start, p_end):
                n0, n1 = int(n_node[2 * w]), int(n_node[2 * w + 1])
                if n0 > 0 and n1 > 0:
                    dw = 0.5 * (S_node[2 * w] / n0 - S_node[2 * w + 1] / n1)
                    hw = (2.0 * n0 * n1) / (n0 + n1)
                    H_k += hw
                    D2_k += hw * (dw * dw)
                    m_k += 1
            tau02 = V_sig * prior_weights[k - 1]
            if m_k > 0:
                tau_raw2 = max(0.0, (D2_k - 0.5 * m_k * cur_sig2) / H_k)
                tau2[k] = (m_k * tau_raw2 + 2.0 * tau02) / (m_k + 2.0)
            else:
                tau2[k] = tau02
            cur_sig2 += tau2[k]

        # Coarse heteroscedastic subtree multipliers lambda_c
        lam = np.ones(2 * N, dtype=np.float64)
        for k in range(1, k_het_max + 1):
            sig_int2_glob = max(float(np.sum(tau2[k + 1 : L + 1])), 1e-6)
            p_start = 1 << (k - 1)
            p_end = 1 << k
            for p in range(p_start, p_end):
                ests = []
                for c in (2 * p, 2 * p + 1):
                    nc = int(n_node[c])
                    if nc >= 2:
                        sc2 = max(0.0, float(M2_node[c] / (nc - 1)) - sig2_hat)
                        est = ((nc - 1) * sc2 + 4.0 * sig_int2_glob) / ((nc - 1) + 4.0)
                    else:
                        est = sig_int2_glob
                    ests.append(est)
                avg_est = 0.5 * (ests[0] + ests[1])
                if avg_est > 1e-15:
                    lam[2 * p] = min(max(ests[0] / avg_est, 0.5), 2.0)
                    lam[2 * p + 1] = min(max(ests[1] / avg_est, 0.5), 2.0)

        # Accumulate product of ancestor coarse multipliers down the tree
        cum_mult = np.ones(2 * N, dtype=np.float64)
        for k in range(1, L + 1):
            c_start = 1 << k
            c_end = 1 << (k + 1)
            p_start = 1 << (k - 1)
            p_end = 1 << k
            parent_mult = np.repeat(cum_mult[p_start:p_end], 2)
            v_edge[c_start:c_end] = 2.0 * tau2[k] * parent_mult
            if k <= k_het_max:
                cum_mult[c_start:c_end] = parent_mult * lam[c_start:c_end]
            else:
                cum_mult[c_start:c_end] = parent_mult

        mu0 = float(S_node[1] / n_tot) if n_tot >= 1 else 0.0
        V0 = max(V_tot, sig2_hat, 0.05)
        return tree_schur_posterior(L, n_leaf, S_leaf, v_edge, sig2_hat, mu0, V0)

    for t in range(T):
        mu_leaf, V_leaf = compute_posterior()
        scores = mu_leaf + c_ucb * np.sqrt(V_leaf * math.log(t + 2.0))
        max_sc = float(np.max(scores))
        tied = np.where(scores >= max_sc - 1e-12)[0]
        leaf = int(tied[int(np.argmin(br_rank[tied]))])

        y = _draw_obs(float(f_true[leaf]), obs_mode, obs_param, rng)

        # Update leaf Welford
        cnt = int(n_leaf[leaf]) + 1
        n_leaf[leaf] = cnt
        S_leaf[leaf] += y
        dl = y - mean_leaf[leaf]
        mean_leaf[leaf] += dl / cnt
        M2_leaf[leaf] += dl * (y - mean_leaf[leaf])
        if cnt >= 2:
            df_within += 1

        # Update ancestor Welford in O(L)
        node = N + leaf
        while node >= 1:
            cn = int(n_node[node]) + 1
            n_node[node] = cn
            S_node[node] += y
            dn = y - mean_node[node]
            mean_node[node] += dn / cn
            M2_node[node] += dn * (y - mean_node[node])
            node >>= 1

    mu_leaf, V_leaf = compute_posterior()
    vis = np.where(n_leaf > 0)[0]
    lcb = mu_leaf[vis] - beta_lcb * np.sqrt(V_leaf[vis])
    max_lcb = float(np.max(lcb))
    cands = vis[np.where(lcb >= max_lcb - 1e-12)[0]]
    return int(cands[int(np.argmin(br_rank[cands]))])


def run_cg_hsts_v20(
    f_true: np.ndarray,
    L: int,
    T: int,
    obs_mode: str,
    obs_param: float,
    rng: np.random.Generator,
    c_ucb: float = 1.0,
    gamma_star: float = 0.45,
    K_cap: int = 4,
) -> int:
    """Prior-Free CG-HSTS v2.0 (continuation_trees_oct2026.md §6 + §7.1) for general L."""
    N = 1 << L
    n = np.zeros(2 * N, dtype=np.int64)
    S = np.zeros(2 * N, dtype=np.float64)
    stride_ctr = np.zeros(2 * N, dtype=np.int64)
    leaf_mean = np.zeros(N, dtype=np.float64)
    leaf_M2 = np.zeros(N, dtype=np.float64)
    df_within = 0

    tau2 = np.zeros(L + 1, dtype=np.float64)
    sig2_eff = np.zeros(L + 1, dtype=np.float64)

    def update_spectrum():
        if df_within >= 4:
            sig2_hat = max(float(np.sum(leaf_M2) / df_within), 1e-4)
        else:
            q_fine = 0.0
            df_fine = 0
            for k in range(L // 2 + 1, L + 1):
                start = 1 << (k - 1)
                end = 1 << k
                for w in range(start, end):
                    n0, n1 = n[2 * w], n[2 * w + 1]
                    if n0 > 0 and n1 > 0:
                        dw = 0.5 * (S[2 * w] / n0 - S[2 * w + 1] / n1)
                        hw = (2.0 * n0 * n1) / (n0 + n1)
                        q_fine += 2.0 * hw * (dw * dw)
                        df_fine += 1
            sig2_hat = max(q_fine / df_fine, 1e-4) if df_fine >= 2 else 0.05

        cur_sig2 = sig2_hat
        for k in range(L, 0, -1):
            sig2_eff[k] = cur_sig2
            start = 1 << (k - 1)
            end = 1 << k
            H_k = 0.0
            D2_k = 0.0
            m_k = 0
            for w in range(start, end):
                n0, n1 = n[2 * w], n[2 * w + 1]
                if n0 > 0 and n1 > 0:
                    dw = 0.5 * (S[2 * w] / n0 - S[2 * w + 1] / n1)
                    hw = (2.0 * n0 * n1) / (n0 + n1)
                    H_k += hw
                    D2_k += hw * (dw * dw)
                    m_k += 1
            tau02 = sig2_hat * (2.0 ** (-0.7 * k))
            if m_k > 0:
                tau_raw2 = max(0.0, (D2_k - 0.5 * m_k * cur_sig2) / H_k)
                tau2[k] = (m_k * tau_raw2 + 2.0 * tau02) / (m_k + 2.0)
            else:
                tau2[k] = tau02
            cur_sig2 += tau2[k]

    def stride_leaf(node: int, depth: int) -> int:
        rem = L - depth
        if rem == 0:
            return node - N
        idx = int(stride_ctr[node])
        stride_ctr[node] += 1
        suffix = bit_reverse(idx % (1 << rem), rem)
        return ((node << rem) | suffix) - N

    for _ in range(T):
        update_spectrum()
        w = 1
        mu_w = S[1] / n[1] if n[1] > 0 else 0.0
        u_count = 0
        leaf = None
        for k in range(1, L + 1):
            c0, c1 = 2 * w, 2 * w + 1
            if n[c0] == 0:
                leaf = stride_leaf(c0, k)
                break
            if n[c1] == 0:
                leaf = stride_leaf(c1, k)
                break
            ln_p = math.log(n[c0] + n[c1] + 1.0)
            best_c = c0
            best_sc = -1e18
            best_mu = mu_w
            best_g = 0.0
            for c in (c0, c1):
                g_c = (2.0 * tau2[k]) / (2.0 * tau2[k] + sig2_eff[k] / n[c])
                mu_c = mu_w + g_c * (S[c] / n[c] - mu_w)
                v_c = max(0.0, 2.0 * tau2[k] * (1.0 - g_c))
                sc = mu_c + c_ucb * math.sqrt(v_c * ln_p)
                if sc > best_sc:
                    best_sc = sc
                    best_c = c
                    best_mu = mu_c
                    best_g = g_c
            w = best_c
            mu_w = best_mu
            if best_g < gamma_star:
                u_count += 1
                if u_count >= K_cap and k < L:
                    leaf = stride_leaf(w, k)
                    break
        if leaf is None:
            leaf = w - N

        y = _draw_obs(float(f_true[leaf]), obs_mode, obs_param, rng)
        cnt = n[N + leaf] + 1
        delta = y - leaf_mean[leaf]
        leaf_mean[leaf] += delta / cnt
        leaf_M2[leaf] += delta * (y - leaf_mean[leaf])
        if cnt >= 2:
            df_within += 1

        node = N + leaf
        while node >= 1:
            n[node] += 1
            S[node] += y
            node >>= 1

    update_spectrum()
    best_leaf = -1
    best_post = -1e18
    for x in range(N):
        if n[N + x] == 0:
            continue
        mu_cur = S[1] / n[1]
        node = 1
        for k in range(1, L + 1):
            bit = (x >> (L - k)) & 1
            node = 2 * node + bit
            g_c = (2.0 * tau2[k]) / (2.0 * tau2[k] + sig2_eff[k] / n[node])
            mu_cur = mu_cur + g_c * (S[node] / n[node] - mu_cur)
        if mu_cur > best_post:
            best_post = mu_cur
            best_leaf = x
    return best_leaf


def run_standard_uct(
    f_true: np.ndarray,
    L: int,
    T: int,
    obs_mode: str,
    obs_param: float,
    rng: np.random.Generator,
    c_ucb: float = 0.5,
) -> int:
    """Standard UCT/MCTS with textbook robust most-visited leaf recommendation."""
    N = 1 << L
    n = np.zeros(2 * N, dtype=np.int64)
    S = np.zeros(2 * N, dtype=np.float64)

    for _ in range(T):
        w = 1
        leaf = None
        for k in range(1, L + 1):
            c0, c1 = 2 * w, 2 * w + 1
            if n[c0] == 0 or n[c1] == 0:
                chosen = c0 if n[c0] == 0 else c1
                rem = L - k
                suffix = int(rng.integers(0, 1 << rem)) if rem > 0 else 0
                leaf = ((chosen << rem) | suffix) - N
                break
            ln_p = math.log(n[w])
            sc0 = S[c0] / n[c0] + c_ucb * math.sqrt(ln_p / n[c0])
            sc1 = S[c1] / n[c1] + c_ucb * math.sqrt(ln_p / n[c1])
            w = c0 if sc0 >= sc1 else c1
        if leaf is None:
            leaf = w - N

        y = _draw_obs(float(f_true[leaf]), obs_mode, obs_param, rng)
        node = N + leaf
        while node >= 1:
            n[node] += 1
            S[node] += y
            node >>= 1

    leaf_n = n[N:]
    max_n = int(np.max(leaf_n))
    cands = np.where(leaf_n == max_n)[0]
    means = S[N + cands] / leaf_n[cands]
    return int(cands[int(np.argmax(means))])


def run_uniform_random(
    f_true: np.ndarray,
    L: int,
    T: int,
    obs_mode: str,
    obs_param: float,
    rng: np.random.Generator,
) -> int:
    N = 1 << L
    n = np.zeros(N, dtype=np.int64)
    S = np.zeros(N, dtype=np.float64)
    for _ in range(T):
        leaf = int(rng.integers(0, N))
        y = _draw_obs(float(f_true[leaf]), obs_mode, obs_param, rng)
        n[leaf] += 1
        S[leaf] += y
    vis = np.where(n > 0)[0]
    return int(vis[int(np.argmax(S[vis] / n[vis]))])


# ---------------------------------------------------------------------------
# QC3-4a & QC3-0c: Exact Haar 2-Frame Weingarten Single-Measurement Duality
# ---------------------------------------------------------------------------
def weingarten_iqr_cf(L: int) -> float:
    d = float(1 << L)
    return (3.0 / (4.0 * math.log(2.0))) * (d / (d * d - 1.0))


def sample_haar_2frame_duality(L: int, n_samples: int, rng: np.random.Generator):
    """
    Draw n_samples exact Haar-random 2-frames W = [|psi_0>, |psi_1>] in C^(2^L x 2)
    forming |Psi_{QS}> = (|0>_Q |psi_0>_S + |1>_Q |psi_1>_S)/sqrt(2), and compute
    exact single-measurement I(Q:R), I(Q:S_1), dMBF_deph, and dMBF_reset.
    """
    d = 1 << L
    half = d >> 1
    iqr_arr = np.empty(n_samples, dtype=np.float64)
    iqa_arr = np.empty(n_samples, dtype=np.float64)

    for s in range(n_samples):
        G = (rng.normal(size=(d, 2)) + 1j * rng.normal(size=(d, 2))) / math.sqrt(2.0)
        Q_mat, R_mat = np.linalg.qr(G)
        diag_r = np.diag(R_mat)
        ph = diag_r / np.abs(diag_r)
        W = Q_mat * ph[None, :]  # (d, 2) exact Haar 2-frame

        # Split S = S_1 x B: top half (S_1 = 0) and bottom half (S_1 = 1)
        W0 = W[:half, :]  # (half, 2)
        W1 = W[half:, :]  # (half, 2)

        # Unnormalized Q density matrices M0, M1 for S_1 Z-measurement outcomes r=0, 1
        # |Psi> = sum_{q in {0,1}} (1/sqrt(2)) |q>_Q |psi_q>_S
        # rho_{Q, r=0}[q, q'] = (1/2) <psi_{q'} | Pi_0 | psi_q> = 0.5 * (W0^H W0)^T
        M0 = 0.5 * (W0.conj().T @ W0).T
        M1 = 0.5 * (W1.conj().T @ W1).T
        p0 = float(np.real(M0[0, 0] + M0[1, 1]))
        p1 = float(np.real(M1[0, 0] + M1[1, 1]))
        sq_cond = p0 * qubit_entropy_from_2x2(M0) + p1 * qubit_entropy_from_2x2(M1)
        iqr = 1.0 - sq_cond

        # Exact reduced 4x4 state rho_{Q, S_1} = Tr_B(|Psi><Psi|)
        # |Psi> reshaped as (q in {0,1}, a in {0,1}, b in {0..half-1}):
        # amp[q, 0, b] = W0[b, q] / sqrt(2), amp[q, 1, b] = W1[b, q] / sqrt(2)
        amp = np.empty((4, half), dtype=np.complex128)
        inv_rt2 = 1.0 / math.sqrt(2.0)
        amp[0, :] = W0[:, 0] * inv_rt2  # q=0, a=0
        amp[1, :] = W1[:, 0] * inv_rt2  # q=0, a=1
        amp[2, :] = W0[:, 1] * inv_rt2  # q=1, a=0
        amp[3, :] = W1[:, 1] * inv_rt2  # q=1, a=1
        rho_QA = amp @ amp.conj().T
        rho_A = rho_QA[0:2, 0:2] + rho_QA[2:4, 2:4]
        iqa = 1.0 + qubit_entropy_from_2x2(rho_A) - vn_entropy_bits(rho_QA)

        iqr_arr[s] = iqr
        iqa_arr[s] = iqa

    dmbf_deph = -iqr_arr
    dmbf_reset = iqa_arr - 2.0 * iqr_arr
    return {
        "I_QR": float(np.mean(iqr_arr)),
        "se_I_QR": float(np.std(iqr_arr, ddof=1) / math.sqrt(n_samples)),
        "I_QA": float(np.mean(iqa_arr)),
        "se_I_QA": float(np.std(iqa_arr, ddof=1) / math.sqrt(n_samples)),
        "dMBF_deph": float(np.mean(dmbf_deph)),
        "dMBF_reset": float(np.mean(dmbf_reset)),
        "se_dMBF_reset": float(np.std(dmbf_reset, ddof=1) / math.sqrt(n_samples)),
    }


# ---------------------------------------------------------------------------
# Fast BLAS-Accelerated Brickwork Hybrid Circuits for Arbitrary Even L (4, 6, 8)
# ---------------------------------------------------------------------------
def random_haar_u4(rng: np.random.Generator) -> np.ndarray:
    Z_mat = (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))) / math.sqrt(2.0)
    Q_mat, R_mat = np.linalg.qr(Z_mat)
    d = np.diag(R_mat)
    ph = d / np.abs(d)
    return Q_mat * ph[None, :]


def kron_list(mats) -> np.ndarray:
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


class BrickworkEngine:
    """
    Precomputed index & mask tables for fast exact statevector + density-matrix
    evolution on 1 reference qubit Q + L data qubits S (L even: 4, 6, 8).
    """

    def __init__(self, L: int):
        assert L >= 2 and L % 2 == 0
        self.L = L
        self.dim_S = 1 << L
        self.dim_QS = 2 * self.dim_S

        # Odd-layer cyclic shift on S: (S_0, S_1, ..., S_{L-1}) -> (S_1, ..., S_{L-1}, S_0)
        s_idx = np.arange(self.dim_S, dtype=np.int64)
        # For a state in new order s_new = (S_1 .. S_{L-1} S_0), corresponding old index is:
        # s_old = (s_new >> 1) | ((s_new & 1) << (L - 1))
        self.odd_to_even_S = (s_idx >> 1) | ((s_idx & 1) << (L - 1))
        self.even_to_odd_S = np.argsort(self.odd_to_even_S)

        # Full QS (2 * dim_S) odd-layer permutation (keeping Q as MSB bit L)
        qs_idx = np.arange(self.dim_QS, dtype=np.int64)
        q_bit = qs_idx >> L
        s_part = qs_idx & (self.dim_S - 1)
        self.odd_to_even_QS = (q_bit << L) | self.odd_to_even_S[s_part]
        self.even_to_odd_QS = (q_bit << L) | self.even_to_odd_S[s_part]

        # Precompute Z-measurement masks on S (length dim_S) and QS (length dim_QS)
        self.m0_S = []
        self.m1_S = []
        self.off_mask_QS = []
        self.ix0_QS = []
        self.ix1_QS = []
        for j in range(L):
            bit_pos = L - 1 - j
            b0_s = ((s_idx >> bit_pos) & 1) == 0
            self.m0_S.append(b0_s)
            self.m1_S.append(~b0_s)

            b0_qs = ((qs_idx >> bit_pos) & 1) == 0
            self.off_mask_QS.append(b0_qs[:, None] != b0_qs[None, :])
            ix1 = np.where(~b0_qs)[0]
            ix0 = ix1 ^ (1 << bit_pos)
            self.ix0_QS.append(ix0)
            self.ix1_QS.append(ix1)

    def sample_layer_unitary_S(self, rng: np.random.Generator):
        """Return U_S (dim_S x dim_S) built from L/2 independent Haar U(4) gates."""
        gates = [random_haar_u4(rng) for _ in range(self.L // 2)]
        max_err = max(float(np.linalg.norm(g.conj().T @ g - np.eye(4), ord=2)) for g in gates)
        return kron_list(gates), max_err

    def apply_layer_ket(self, psi: np.ndarray, U_S: np.ndarray, is_odd: bool) -> np.ndarray:
        """Apply layer unitary to pure statevector psi of shape (2, dim_S)."""
        if not is_odd:
            return psi @ U_S.T
        p_sh = psi[:, self.odd_to_even_S]
        p_out = p_sh @ U_S.T
        return p_out[:, self.even_to_odd_S]

    def apply_layer_rho(self, rho: np.ndarray, U_S: np.ndarray, is_odd: bool) -> np.ndarray:
        """Apply layer unitary to density matrix rho of shape (dim_QS, dim_QS) via BLAS zgemm."""
        dS = self.dim_S
        dQS = self.dim_QS
        if is_odd:
            r_work = rho[np.ix_(self.odd_to_even_QS, self.odd_to_even_QS)]
        else:
            r_work = rho

        r3 = r_work.reshape(2, dS, dQS)
        out3 = np.empty_like(r3)
        out3[0] = U_S @ r3[0]
        out3[1] = U_S @ r3[1]

        out2 = out3.reshape(2 * dS, dQS).reshape(2 * dQS, dS) @ U_S.conj().T
        out_mat = out2.reshape(dQS, dQS)
        if is_odd:
            return out_mat[np.ix_(self.even_to_odd_QS, self.even_to_odd_QS)]
        return out_mat

    def initial_bell_ket(self) -> np.ndarray:
        """(|0>_Q |00..0>_S + |1>_Q |10..0>_S) / sqrt(2) in shape (2, dim_S)."""
        psi = np.zeros((2, self.dim_S), dtype=np.complex128)
        inv_rt2 = 1.0 / math.sqrt(2.0)
        psi[0, 0] = inv_rt2
        psi[1, 1 << (self.L - 1)] = inv_rt2
        return psi

    def measure_ket(self, psi: np.ndarray, j: int, u_rand: float, reset: bool) -> np.ndarray:
        m0 = self.m0_S[j]
        m1 = self.m1_S[j]
        p0 = float(np.sum(np.abs(psi[:, m0]) ** 2))
        p0 = min(max(p0, 0.0), 1.0)
        out = psi.copy()
        if u_rand < p0 and p0 > 1e-15:
            out[:, m1] = 0.0
            out /= math.sqrt(p0)
        else:
            p1 = max(1.0 - p0, 1e-15)
            if reset:
                # Collapse to m1, normalize, and flip qubit j -> 0 (m1 -> m0 in exact order!)
                out[:, m0] = out[:, m1] / math.sqrt(p1)
                out[:, m1] = 0.0
            else:
                out[:, m0] = 0.0
                out /= math.sqrt(p1)
        return out

    def forget_rho(self, rho: np.ndarray, j: int, reset: bool) -> None:
        """In-place Forgetting channel on rho (dim_QS, dim_QS): Dephase-Release or Reset-Release."""
        rho[self.off_mask_QS[j]] = 0.0
        if reset:
            ix0 = self.ix0_QS[j]
            ix1 = self.ix1_QS[j]
            rho[np.ix_(ix0, ix0)] += rho[np.ix_(ix1, ix1)]
            rho[ix1, :] = 0.0
            rho[:, ix1] = 0.0


def run_paired_dephase_vs_reset(
    L: int,
    depth: int,
    pre_layers: int,
    p_meas_list,
    n_circuits: int = 80,
    n_born: int = 4,
    seed: int = 30400,
):
    """
    Compare Dephase-Release vs Reset-Release on identical pre-scrambled Haar
    brickwork circuits, identical measurement masks, and identical Born numbers.
    """
    eng = BrickworkEngine(L)
    rng = np.random.default_rng(seed)

    # Pre-generate circuits and evolve shared pre-scrambling pure statevectors!
    psi_pre_list = []
    meas_layers_list = []
    ket0 = eng.initial_bell_ket()
    for _ in range(n_circuits):
        psi = ket0.copy()
        for d in range(pre_layers):
            U_S, _ = eng.sample_layer_unitary_S(rng)
            psi = eng.apply_layer_ket(psi, U_S, is_odd=(d % 2 == 1))
        psi_pre_list.append(psi)
        layers = []
        for d in range(depth):
            U_S, _ = eng.sample_layer_unitary_S(rng)
            layers.append((U_S, ((pre_layers + d) % 2 == 1)))
        meas_layers_list.append(layers)

    out = {}
    for pm in p_meas_list:
        dmbf_deph = np.empty(n_circuits, dtype=np.float64)
        dmbf_rst = np.empty(n_circuits, dtype=np.float64)
        sq_deph = np.empty(n_circuits, dtype=np.float64)
        sq_rst = np.empty(n_circuits, dtype=np.float64)
        ifgt_deph = np.empty(n_circuits, dtype=np.float64)
        ifgt_rst = np.empty(n_circuits, dtype=np.float64)

        for c in range(n_circuits):
            mask = rng.random((depth, L)) < pm
            u_born = rng.random((n_born, depth, L))

            psi0 = psi_pre_list[c]
            vec0 = psi0.reshape(-1)
            rho_deph = np.outer(vec0, vec0.conj())
            rho_rst = rho_deph.copy()

            sq_b_deph = 0.0
            sq_b_rst = 0.0
            for b in range(n_born):
                p_d = psi0.copy()
                p_r = psi0.copy()
                for d in range(depth):
                    U_S, is_odd = meas_layers_list[c][d]
                    p_d = eng.apply_layer_ket(p_d, U_S, is_odd)
                    p_r = eng.apply_layer_ket(p_r, U_S, is_odd)
                    for j in range(L):
                        if mask[d, j]:
                            p_d = eng.measure_ket(p_d, j, float(u_born[b, d, j]), reset=False)
                            p_r = eng.measure_ket(p_r, j, float(u_born[b, d, j]), reset=True)
                sq_b_deph += qubit_entropy_from_2x2(p_d @ p_d.conj().T)
                sq_b_rst += qubit_entropy_from_2x2(p_r @ p_r.conj().T)
            sq_b_deph /= n_born
            sq_b_rst /= n_born

            for d in range(depth):
                U_S, is_odd = meas_layers_list[c][d]
                rho_deph = eng.apply_layer_rho(rho_deph, U_S, is_odd)
                rho_rst = eng.apply_layer_rho(rho_rst, U_S, is_odd)
                for j in range(L):
                    if mask[d, j]:
                        eng.forget_rho(rho_deph, j, reset=False)
                        eng.forget_rho(rho_rst, j, reset=True)

            ig_d = mutual_info_QS(rho_deph, eng.dim_S)
            ig_r = mutual_info_QS(rho_rst, eng.dim_S)

            sq_deph[c] = sq_b_deph
            sq_rst[c] = sq_b_rst
            ifgt_deph[c] = ig_d
            ifgt_rst[c] = ig_r
            dmbf_deph[c] = 2.0 * sq_b_deph - ig_d
            dmbf_rst[c] = 2.0 * sq_b_rst - ig_r

        out[pm] = {
            "S_deph": float(np.mean(sq_deph)),
            "I_mon_deph": float(2.0 * np.mean(sq_deph)),
            "I_fgt_deph": float(np.mean(ifgt_deph)),
            "dMBF_deph": float(np.mean(dmbf_deph)),
            "se_deph": float(np.std(dmbf_deph, ddof=1) / math.sqrt(n_circuits)),
            "S_reset": float(np.mean(sq_rst)),
            "I_mon_reset": float(2.0 * np.mean(sq_rst)),
            "I_fgt_reset": float(np.mean(ifgt_rst)),
            "dMBF_reset": float(np.mean(dmbf_rst)),
            "se_reset": float(np.std(dmbf_rst, ddof=1) / math.sqrt(n_circuits)),
        }
    return out


def run_mipt_mbf_scaling_L(
    L: int,
    depth: int,
    pre_layers: int,
    p_meas_list,
    n_circuits: int = 60,
    n_born: int = 4,
    seed: int = 30500,
):
    """
    Fast exact statevector Monitoring + exact 2^(L+1) x 2^(L+1) density-matrix
    Forgetting (Dephase-Release, p_noise = 0) for L in {4, 6, 8}.
    """
    eng = BrickworkEngine(L)
    rng = np.random.default_rng(seed + 100 * L)

    psi_pre_list = []
    meas_layers_list = []
    ket0 = eng.initial_bell_ket()
    for _ in range(n_circuits):
        psi = ket0.copy()
        for d in range(pre_layers):
            U_S, _ = eng.sample_layer_unitary_S(rng)
            psi = eng.apply_layer_ket(psi, U_S, is_odd=(d % 2 == 1))
        psi_pre_list.append(psi)
        layers = []
        for d in range(depth):
            U_S, _ = eng.sample_layer_unitary_S(rng)
            layers.append((U_S, ((pre_layers + d) % 2 == 1)))
        meas_layers_list.append(layers)

    res = {}
    for pm in p_meas_list:
        sq_arr = np.empty(n_circuits, dtype=np.float64)
        ifgt_arr = np.empty(n_circuits, dtype=np.float64)
        dmbf_arr = np.empty(n_circuits, dtype=np.float64)

        for c in range(n_circuits):
            mask = rng.random((depth, L)) < pm
            u_born = rng.random((n_born, depth, L))
            psi0 = psi_pre_list[c]

            sq_b = 0.0
            for b in range(n_born):
                p_cur = psi0.copy()
                for d in range(depth):
                    U_S, is_odd = meas_layers_list[c][d]
                    p_cur = eng.apply_layer_ket(p_cur, U_S, is_odd)
                    for j in range(L):
                        if mask[d, j]:
                            p_cur = eng.measure_ket(p_cur, j, float(u_born[b, d, j]), reset=False)
                sq_b += qubit_entropy_from_2x2(p_cur @ p_cur.conj().T)
            sq_b /= n_born

            vec0 = psi0.reshape(-1)
            rho = np.outer(vec0, vec0.conj())
            for d in range(depth):
                U_S, is_odd = meas_layers_list[c][d]
                rho = eng.apply_layer_rho(rho, U_S, is_odd)
                for j in range(L):
                    if mask[d, j]:
                        eng.forget_rho(rho, j, reset=False)
            ig = mutual_info_QS(rho, eng.dim_S)

            sq_arr[c] = sq_b
            ifgt_arr[c] = ig
            dmbf_arr[c] = 2.0 * sq_b - ig

        res[pm] = {
            "S_Q_R": float(np.mean(sq_arr)),
            "I_Q_R": float(1.0 - np.mean(sq_arr)),
            "I_mon": float(2.0 * np.mean(sq_arr)),
            "I_fgt": float(np.mean(ifgt_arr)),
            "dMBF": float(np.mean(dmbf_arr)),
            "se_dMBF": float(np.std(dmbf_arr, ddof=1) / math.sqrt(n_circuits)),
        }
    return res
