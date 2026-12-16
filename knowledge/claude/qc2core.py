"""
qc2core.py — Exact standard-QM Kraus, hybrid-circuit, OU-HMM, and CG-HSTS
engine for Batch QC2.

Implements:
  - QC2-1: 4-qubit LNCY Knill-Laflamme amplitude-damping QEC vs Passive 3q DFS & Bare 1q
  - QC2-2: Exact L=4 monitored hybrid brickwork Haar circuits (32x32 density matrices)
  - QC2-3: Centered 2-quadrature Cotton-damped orthogonal 2X+2Y vs clumped 4Y calibration
  - QC2-4: Single-spectator temporal X/Y interleaving under OU phase drift + 101-grid HMM
  - QC2-5: Prior-Free CG-HSTS v2.0 vs Standard UCT & Uniform Random on quantum-shot tree

Pure NumPy only (no scipy, no mpmath).
Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Basic operators & entropies
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def vn_entropy_bits(rho: np.ndarray) -> float:
    h = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(h)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def binary_entropy_bits(p):
    p = np.asarray(p, dtype=np.float64)
    pc = np.clip(p, 1e-15, 1.0 - 1e-15)
    out = -(pc * np.log2(pc) + (1.0 - pc) * np.log2(1.0 - pc))
    return np.where((p <= 0.0) | (p >= 1.0), 0.0, out)


def bell_mi_from_coherence(C):
    p = 0.5 * (1.0 + np.clip(np.abs(C), 0.0, 1.0))
    return 2.0 - binary_entropy_bits(p)


def partial_trace_2_d(rho: np.ndarray, dim_S: int):
    """Return (rho_Q [2x2], rho_S [dim_S x dim_S]) for Q x S density matrix."""
    r = rho.reshape(2, dim_S, 2, dim_S)
    rho_Q = np.einsum("aibi->ab", r)
    rho_S = r[0, :, 0, :] + r[1, :, 1, :]
    return rho_Q, rho_S


def mutual_info_2_d(rho: np.ndarray, dim_S: int) -> float:
    rho_Q, rho_S = partial_trace_2_d(rho, dim_S)
    return vn_entropy_bits(rho_Q) + vn_entropy_bits(rho_S) - vn_entropy_bits(rho)


# ---------------------------------------------------------------------------
# Kraus channel primitives (arbitrary n_qubits)
# ---------------------------------------------------------------------------
def apply_1q_kraus(rho: np.ndarray, kraus_list, target: int, n_qubits: int):
    d = 1 << n_qubits
    r_t = rho.reshape((2,) * (2 * n_qubits))
    out = np.zeros_like(r_t)
    bra_ax = n_qubits + target
    for K in kraus_list:
        tmp = np.tensordot(K, r_t, axes=([1], [target]))
        tmp = np.moveaxis(tmp, 0, target)
        tmp = np.tensordot(K.conj(), tmp, axes=([1], [bra_ax]))
        tmp = np.moveaxis(tmp, 0, bra_ax)
        out += tmp
    return out.reshape((d, d))


def apply_1q_depol(rho: np.ndarray, p: float, target: int, n_qubits: int):
    if p <= 0.0:
        return rho
    ks = [
        np.sqrt(max(0.0, 1.0 - p)) * I2,
        np.sqrt(p / 3.0) * X,
        np.sqrt(p / 3.0) * Y,
        np.sqrt(p / 3.0) * Z,
    ]
    return apply_1q_kraus(rho, ks, target, n_qubits)


def kraus_ad_1q(p_ad: float):
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(max(0.0, 1.0 - p_ad))]], dtype=np.complex128)
    k1 = np.array([[0.0, np.sqrt(max(0.0, p_ad))], [0.0, 0.0]], dtype=np.complex128)
    return [k0, k1]


def kraus_deph_1q(p_z: float):
    return [np.sqrt(max(0.0, 1.0 - p_z)) * I2, np.sqrt(max(0.0, p_z)) * Z]


def kraus_coll_deph_nq(n_data: int, gamma_coll_tau: float):
    dim = 1 << n_data
    m_vals = np.array([n_data - 2 * bin(x).count("1") for x in range(dim)], dtype=np.float64)
    M = np.exp(-0.25 * gamma_coll_tau * (m_vals[:, None] - m_vals[None, :]) ** 2)
    evals, evecs = np.linalg.eigh(M)
    return [np.diag(np.sqrt(ev) * vec).astype(np.complex128) for ev, vec in zip(evals, evecs.T) if ev > 1e-15]


def idle_params(T1: float, T2: float, tau: float, rho_corr: float):
    if np.isinf(T1):
        p_ad = 0.0
        g_phi = 1.0 / T2
    else:
        p_ad = 1.0 - np.exp(-tau / T1)
        g_phi = max(0.0, 1.0 / T2 - 0.5 / T1)
    g_coll_tau = rho_corr * g_phi * tau
    p_z = 0.5 * (1.0 - np.exp(-(1.0 - rho_corr) * g_phi * tau))
    return p_ad, g_coll_tau, p_z


def apply_idle_nq_with_Q(rho_QS: np.ndarray, n_data: int, T1: float, T2: float, tau: float, rho_corr: float):
    """Apply exact T1 + independent Z + collective Z_tot idle noise to n_data qubits (with ref Q at 0)."""
    p_ad, g_coll_tau, p_z = idle_params(T1, T2, tau, rho_corr)
    n_tot = n_data + 1
    out = rho_QS.copy()
    if p_ad > 0.0:
        ks_ad = kraus_ad_1q(p_ad)
        for j in range(n_data):
            out = apply_1q_kraus(out, ks_ad, 1 + j, n_tot)
    if p_z > 0.0:
        ks_z = kraus_deph_1q(p_z)
        for j in range(n_data):
            out = apply_1q_kraus(out, ks_z, 1 + j, n_tot)
    if g_coll_tau > 0.0:
        ks_c = kraus_coll_deph_nq(n_data, g_coll_tau)
        acc = np.zeros_like(out)
        for K in ks_c:
            Kf = np.kron(I2, K)
            acc += Kf @ out @ Kf.conj().T
        out = acc
    return out


# ---------------------------------------------------------------------------
# QC2-1: 4-qubit LNCY amplitude-damping QEC code
# ---------------------------------------------------------------------------
def build_lncy_code_and_recovery():
    """
    4-qubit LNCY code:
      |0_L> = (|0000> + |1111>)/sqrt(2)  [indices 0, 15]
      |1_L> = (|0011> + |1100>)/sqrt(2)  [indices 3, 12]
    Exact 6-Kraus CPTP recovery R_LNCY: P_code, K_E0..K_E3, P_rest.
    """
    ket0L = np.zeros(16, dtype=np.complex128)
    ket0L[0] = ket0L[15] = 1.0 / np.sqrt(2.0)
    ket1L = np.zeros(16, dtype=np.complex128)
    ket1L[3] = ket1L[12] = 1.0 / np.sqrt(2.0)

    P_code = np.outer(ket0L, ket0L.conj()) + np.outer(ket1L, ket1L.conj())

    # Single-qubit T1 jump pairs (e_{j,0}, e_{j,1}) for j = 0,1,2,3
    jump_pairs = [(7, 4), (11, 8), (13, 1), (14, 2)]
    K_jumps = []
    P_sum = P_code.copy()
    for idx0, idx1 in jump_pairs:
        e0 = np.zeros(16, dtype=np.complex128)
        e0[idx0] = 1.0
        e1 = np.zeros(16, dtype=np.complex128)
        e1[idx1] = 1.0
        Kj = np.outer(ket0L, e0.conj()) + np.outer(ket1L, e1.conj())
        K_jumps.append(Kj)
        P_sum += np.outer(e0, e0.conj()) + np.outer(e1, e1.conj())

    P_rest = np.eye(16, dtype=np.complex128) - P_sum
    kraus_16 = [P_code] + K_jumps + [P_rest]
    return ket0L, ket1L, kraus_16


def evolve_lncy_100(T1: float, T2: float, rho_corr: float, p_err: float, n_cycles: int = 100, tau: float = 0.4):
    ket0L, ket1L, ks16 = build_lncy_code_and_recovery()
    ks32 = [np.kron(I2, K) for K in ks16]
    ket_qs = np.zeros(32, dtype=np.complex128)
    ket_qs[:16] = ket0L / np.sqrt(2.0)
    ket_qs[16:] = ket1L / np.sqrt(2.0)
    rho = np.outer(ket_qs, ket_qs.conj())

    for _ in range(n_cycles):
        rho = apply_idle_nq_with_Q(rho, 4, T1, T2, tau, rho_corr)
        if p_err > 0.0:
            for j in range(4):
                rho = apply_1q_depol(rho, p_err, 1 + j, 5)
        acc = np.zeros_like(rho)
        for K in ks32:
            acc += K @ rho @ K.conj().T
        rho = acc
    return mutual_info_2_d(rho, 16)


def evolve_dfs3_100(T1: float, T2: float, rho_corr: float, n_cycles: int = 100, tau: float = 0.4):
    ket_qs = np.zeros(16, dtype=np.complex128)
    ket_qs[4] = 1.0 / np.sqrt(2.0)       # |0>_Q |100>_S
    ket_qs[8 + 2] = 1.0 / np.sqrt(2.0)   # |1>_Q |010>_S
    rho = np.outer(ket_qs, ket_qs.conj())
    # Exact commutation lets us evolve in one step or 100 steps; do 100 steps for direct parity
    for _ in range(n_cycles):
        rho = apply_idle_nq_with_Q(rho, 3, T1, T2, tau, rho_corr)
    return mutual_info_2_d(rho, 8)


def evolve_bare1_100(T1: float, T2: float, n_cycles: int = 100, tau: float = 0.4):
    ket = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
    rho = np.outer(ket, ket.conj())
    for _ in range(n_cycles):
        rho = apply_idle_nq_with_Q(rho, 1, T1, T2, tau, 0.0)
    return mutual_info_2_d(rho, 2)


# ---------------------------------------------------------------------------
# QC2-2: Exact monitored hybrid brickwork circuits (L=4 + ref Q, dim=32)
# ---------------------------------------------------------------------------
def random_haar_u4(rng: np.random.Generator) -> np.ndarray:
    """Exact Haar-distributed U(4) via Mezzadri QR decomposition."""
    Z_mat = (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))) / np.sqrt(2.0)
    Q, R = np.linalg.qr(Z_mat)
    d = np.diag(R)
    ph = d / np.abs(d)
    return Q * ph[None, :]


def embed_2q_unitary_on_5q(U4: np.ndarray, q1: int, q2: int) -> np.ndarray:
    """Build exact 32x32 unitary applying U4 to qubits (q1, q2) of 5 qubits."""
    # Use tensordot on identity reshaped to (2,)*10
    id5 = np.eye(32, dtype=np.complex128).reshape((2,) * 10)
    U_t = U4.reshape(2, 2, 2, 2)
    out = np.tensordot(U_t, id5, axes=([2, 3], [q1, q2]))
    out = np.moveaxis(out, [0, 1], [q1, q2])
    return out.reshape(32, 32)


def precompute_z_masks_5q():
    """Precompute computational-basis masks for Z measurement on data qubits 1..4."""
    idx = np.arange(32)
    m0 = []
    m1 = []
    diag_blk = []
    for j in range(4):
        bit_pos = 4 - (1 + j)  # qubit 1 -> bit 3, ..., qubit 4 -> bit 0
        b0 = ((idx >> bit_pos) & 1) == 0
        b1 = ~b0
        m0.append(b0)
        m1.append(b1)
        blk = np.outer(b0, b0) | np.outer(b1, b1)
        diag_blk.append(blk.astype(np.float64))
    return m0, m1, diag_blk


def run_hybrid_circuit_grid(
    p_meas_list,
    p_noise_list,
    n_circuits: int = 40,
    depth: int = 6,
    seed: int = 202602,
):
    """
    Run paired Monitoring vs Forgetting exact 32x32 density-matrix trajectories
    on L=4 brickwork Haar circuits with reference Q.
    """
    rng = np.random.default_rng(seed)
    m0_list, m1_list, blk_list = precompute_z_masks_5q()

    # Pre-generate n_circuits Haar brickwork layer unitaries (32x32)
    # Even layer: (1,2) and (3,4); Odd layer: (2,3) and (4,1)
    circuits_U = []
    max_unitary_err = 0.0
    for _ in range(n_circuits):
        layers = []
        for d in range(depth):
            u_a = random_haar_u4(rng)
            u_b = random_haar_u4(rng)
            max_unitary_err = max(
                max_unitary_err,
                float(np.linalg.norm(u_a.conj().T @ u_a - np.eye(4), ord=2)),
                float(np.linalg.norm(u_b.conj().T @ u_b - np.eye(4), ord=2)),
            )
            if d % 2 == 0:
                U_layer = np.kron(I2, np.kron(u_a, u_b))
            else:
                U_layer = embed_2q_unitary_on_5q(u_a, 2, 3) @ embed_2q_unitary_on_5q(u_b, 4, 1)
            layers.append(U_layer)
        circuits_U.append(layers)

    # Initial state: (|0>_Q |0000>_S + |1>_Q |1000>_S) / sqrt(2)
    ket0 = np.zeros(32, dtype=np.complex128)
    ket0[0] = 1.0 / np.sqrt(2.0)       # |0>_Q |0000>_S
    ket0[16 + 8] = 1.0 / np.sqrt(2.0)  # |1>_Q |1000>_S
    rho_init = np.outer(ket0, ket0.conj())

    results = {}
    max_purity_err_noiseless = 0.0
    max_i2s_err_noiseless = 0.0

    for p_noise in p_noise_list:
        for p_meas in p_meas_list:
            sq_vals = np.empty(n_circuits)
            imon_vals = np.empty(n_circuits)
            ifgt_vals = np.empty(n_circuits)

            for c in range(n_circuits):
                rho_mon = rho_init.copy()
                rho_fgt = rho_init.copy()
                meas_mask = rng.random((depth, 4)) < p_meas
                u_born = rng.random((depth, 4))

                for d in range(depth):
                    U = circuits_U[c][d]
                    rho_mon = U @ rho_mon @ U.conj().T
                    rho_fgt = U @ rho_fgt @ U.conj().T

                    if p_noise > 0.0:
                        for j in range(4):
                            rho_mon = apply_1q_depol(rho_mon, p_noise, 1 + j, 5)
                            rho_fgt = apply_1q_depol(rho_fgt, p_noise, 1 + j, 5)

                    for j in range(4):
                        if meas_mask[d, j]:
                            # Forgetting: exact Z-dephasing
                            rho_fgt = rho_fgt * blk_list[j]
                            # Monitoring: exact Born collapse
                            diag = np.real(np.diag(rho_mon))
                            p0 = float(np.sum(diag[m0_list[j]]))
                            p0 = min(max(p0, 0.0), 1.0)
                            if u_born[d, j] < p0 and p0 > 1e-15:
                                m = m0_list[j]
                                rho_mon = (rho_mon * np.outer(m, m)) / p0
                            else:
                                m = m1_list[j]
                                p1 = max(1.0 - p0, 1e-15)
                                rho_mon = (rho_mon * np.outer(m, m)) / p1

                rho_Q, _ = partial_trace_2_d(rho_mon, 16)
                sq = vn_entropy_bits(rho_Q)
                im = mutual_info_2_d(rho_mon, 16)
                ig = mutual_info_2_d(rho_fgt, 16)

                if p_noise == 0.0:
                    pur = float(np.real(np.trace(rho_mon @ rho_mon)))
                    max_purity_err_noiseless = max(max_purity_err_noiseless, abs(1.0 - pur))
                    max_i2s_err_noiseless = max(max_i2s_err_noiseless, abs(im - 2.0 * sq))

                sq_vals[c] = sq
                imon_vals[c] = im
                ifgt_vals[c] = ig

            dmbf = imon_vals - ifgt_vals
            results[(p_noise, p_meas)] = {
                "S_Q_R": float(np.mean(sq_vals)),
                "I_mon": float(np.mean(imon_vals)),
                "I_fgt": float(np.mean(ifgt_vals)),
                "dMBF": float(np.mean(dmbf)),
                "se_dMBF": float(np.std(dmbf, ddof=1) / np.sqrt(n_circuits)),
            }

    return {
        "results": results,
        "max_unitary_err": max_unitary_err,
        "max_purity_err_noiseless": max_purity_err_noiseless,
        "max_i2s_err_noiseless": max_i2s_err_noiseless,
    }


# ---------------------------------------------------------------------------
# Spectator phasors (shared by QC2-3, QC2-5)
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


# ---------------------------------------------------------------------------
# QC2-3: Cotton-damped orthogonal 2X+2Y vs clumped 4Y calibration
# ---------------------------------------------------------------------------
def eval_qc23_4Y(rho: float, M: int, gammas: np.ndarray, sigma: float = 1.5, p_ro: float = 0.02, S_mc: int = 2500, seed: int = 23001):
    eta_ro = 1.0 - 2.0 * p_ro
    rng = np.random.default_rng(seed)
    phi_S = rng.normal(0.0, sigma, size=(S_mc, M))
    phi_A = rho * phi_S[:, :, None] + np.sqrt(max(0.0, 1.0 - rho ** 2)) * rng.normal(0.0, sigma, size=(S_mc, M, 4))
    m_S = np.where(rng.random((S_mc, M)) < 0.5 * (1.0 + eta_ro * np.sin(phi_S)), 1.0, -1.0)
    M_A = np.where(rng.random((S_mc, M, 4)) < 0.5 * (1.0 + eta_ro * np.sin(phi_A)), 1.0, -1.0)

    G = np.einsum("smi,smj->sij", M_A, M_A) + 1e-6 * np.eye(4)[None, :, :]
    rhs = np.einsum("smi,sm->si", M_A, m_S)
    w_hat = np.linalg.solve(G, rhs[:, :, None])[:, :, 0]

    M_out, Z_out = spectator_phasors_1d(sigma, rho, ("Y", "Y", "Y", "Y"), p_ro=p_ro, n_gh=64)
    I0 = float(bell_mi_from_coherence(np.exp(-0.5 * sigma ** 2)))
    raw_ang = w_hat @ M_out.T

    gammas = np.asarray(gammas, dtype=np.float64)
    mean_dI = np.empty(len(gammas))
    se_dI = np.empty(len(gammas))
    for i, g in enumerate(gammas):
        zt = np.exp(1j * g * raw_ang) @ Z_out
        dI = bell_mi_from_coherence(np.abs(zt)) - I0
        mean_dI[i] = float(np.mean(dI))
        se_dI[i] = float(np.std(dI, ddof=1) / np.sqrt(S_mc))
    return mean_dI, se_dI


def eval_qc23_2X2Y(rho: float, M: int, gammas: np.ndarray, sigma: float = 1.5, p_ro: float = 0.02, S_mc: int = 2500, seed: int = 23101):
    """
    Centered 2-quadrature complex-phasor binary calibrator:
      M/2 shots on (S_X, 2X) -> c_hat(m_X) = max(mbar_SX, 0.05) + gamma * w_c^T (m_X - mbar_X)
      M/2 shots on (S_Y, 2Y) -> s_hat(m_Y) = gamma * w_s^T m_Y
      theta(m_X, m_Y) = atan2(s_hat, c_hat)
    """
    eta_ro = 1.0 - 2.0 * p_ro
    Mh = M // 2
    rng = np.random.default_rng(seed)

    # X-quadrature calibration shots
    pSx = rng.normal(0.0, sigma, size=(S_mc, Mh))
    pAx = rho * pSx[:, :, None] + np.sqrt(max(0.0, 1.0 - rho ** 2)) * rng.normal(0.0, sigma, size=(S_mc, Mh, 2))
    mSx = np.where(rng.random((S_mc, Mh)) < 0.5 * (1.0 + eta_ro * np.cos(pSx)), 1.0, -1.0)
    MX = np.where(rng.random((S_mc, Mh, 2)) < 0.5 * (1.0 + eta_ro * np.cos(pAx)), 1.0, -1.0)

    mbar_Sx = np.mean(mSx, axis=1)             # (S_mc,)
    c0_hat = np.maximum(mbar_Sx, 0.05)         # physical E[cos phi] > 0 clamp
    mbar_X = np.mean(MX, axis=1)               # (S_mc, 2)
    MX_c = MX - mbar_X[:, None, :]
    mSx_c = mSx - mbar_Sx[:, None]
    Gx = np.einsum("smi,smj->sij", MX_c, MX_c) + 1e-6 * np.eye(2)[None, :, :]
    rx = np.einsum("smi,sm->si", MX_c, mSx_c)
    wc = np.linalg.solve(Gx, rx[:, :, None])[:, :, 0]  # (S_mc, 2)

    # Y-quadrature calibration shots
    pSy = rng.normal(0.0, sigma, size=(S_mc, Mh))
    pAy = rho * pSy[:, :, None] + np.sqrt(max(0.0, 1.0 - rho ** 2)) * rng.normal(0.0, sigma, size=(S_mc, Mh, 2))
    mSy = np.where(rng.random((S_mc, Mh)) < 0.5 * (1.0 + eta_ro * np.sin(pSy)), 1.0, -1.0)
    MY = np.where(rng.random((S_mc, Mh, 2)) < 0.5 * (1.0 + eta_ro * np.sin(pAy)), 1.0, -1.0)

    Gy = np.einsum("smi,smj->sij", MY, MY) + 1e-6 * np.eye(2)[None, :, :]
    ry = np.einsum("smi,sm->si", MY, mSy)
    ws = np.linalg.solve(Gy, ry[:, :, None])[:, :, 0]  # (S_mc, 2)

    # Exact 16-bin test phasors
    M_out, Z_out = spectator_phasors_1d(sigma, rho, ("X", "X", "Y", "Y"), p_ro=p_ro, n_gh=64)
    I0 = float(bell_mi_from_coherence(np.exp(-0.5 * sigma ** 2)))
    M_out_X = M_out[:, :2]  # (16, 2)
    M_out_Y = M_out[:, 2:]  # (16, 2)

    # Precompute linear predictors across all 16 bins: shape (S_mc, 16)
    dc_lin = np.einsum("si,bi->sb", wc, M_out_X) - np.sum(wc * mbar_X, axis=1, keepdims=True)
    ds_lin = np.einsum("si,bi->sb", ws, M_out_Y)

    gammas = np.asarray(gammas, dtype=np.float64)
    mean_dI = np.empty(len(gammas))
    se_dI = np.empty(len(gammas))
    max_imag = 0.0
    for i, g in enumerate(gammas):
        c_pred = c0_hat[:, None] + g * dc_lin
        s_pred = g * ds_lin
        ang = np.arctan2(s_pred, c_pred)
        zt = np.exp(1j * ang) @ Z_out
        max_imag = max(max_imag, float(np.max(np.abs(np.imag(zt)))))
        dI = bell_mi_from_coherence(np.abs(zt)) - I0
        mean_dI[i] = float(np.mean(dI))
        se_dI[i] = float(np.std(dI, ddof=1) / np.sqrt(S_mc))
    return mean_dI, se_dI, max_imag


# ---------------------------------------------------------------------------
# QC2-4: Single-spectator OU phase drift (EWMA & exact 101-grid HMM)
# ---------------------------------------------------------------------------
def simulate_ou_ensemble(sigma: float, a: float, rho: float, p_ro: float, n_ens: int, t_tot: int, seed: int):
    eta_ro = 1.0 - 2.0 * p_ro
    rng = np.random.default_rng(seed)
    phi_S = np.empty((n_ens, t_tot), dtype=np.float64)
    phi_S[:, 0] = rng.normal(0.0, sigma, size=n_ens)
    step_sd = np.sqrt(max(0.0, 1.0 - a ** 2)) * sigma
    eps = rng.normal(0.0, step_sd, size=(n_ens, t_tot - 1))
    for t in range(1, t_tot):
        phi_S[:, t] = a * phi_S[:, t - 1] + eps[:, t - 1]

    zeta = rng.normal(0.0, sigma, size=(n_ens, t_tot))
    phi_A = rho * phi_S + np.sqrt(max(0.0, 1.0 - rho ** 2)) * zeta

    u = rng.random((n_ens, t_tot))
    m_Y = np.where(u < 0.5 * (1.0 + eta_ro * np.sin(phi_A)), 1.0, -1.0)
    # Alternating X on even t, Y on odd t
    is_even = (np.arange(t_tot) % 2) == 0
    trig_alt = np.where(is_even[None, :], np.cos(phi_A), np.sin(phi_A))
    m_alt = np.where(u < 0.5 * (1.0 + eta_ro * trig_alt), 1.0, -1.0)
    return phi_S, m_Y, m_alt


def eval_ewma_Y(phi_S, m_Y, beta: float, gain: float, burn: int = 50) -> float:
    n_ens, t_tot = phi_S.shape
    s = np.zeros(n_ens, dtype=np.float64)
    acc = 0.0 + 0.0j
    for t in range(t_tot):
        s = beta * s + (1.0 - beta) * m_Y[:, t]
        if t >= burn:
            acc += np.sum(np.exp(-1j * (phi_S[:, t] - gain * s)))
    return float(np.abs(acc) / (n_ens * (t_tot - burn)))


def eval_ewma_XY(phi_S, m_alt, beta: float, c0: float, burn: int = 50) -> float:
    n_ens, t_tot = phi_S.shape
    c_est = np.zeros(n_ens, dtype=np.float64)
    s_est = np.zeros(n_ens, dtype=np.float64)
    acc = 0.0 + 0.0j
    for t in range(t_tot):
        if t % 2 == 0:
            c_est = beta * c_est + (1.0 - beta) * m_alt[:, t]
            s_est = beta * s_est
        else:
            s_est = beta * s_est + (1.0 - beta) * m_alt[:, t]
            c_est = beta * c_est
        if t >= burn:
            th = np.arctan2(s_est, c_est + c0)
            acc += np.sum(np.exp(-1j * (phi_S[:, t] - th)))
    return float(np.abs(acc) / (n_ens * (t_tot - burn)))


def eval_hmm_1d(phi_S, m_obs, sigma: float, a: float, rho: float, p_ro: float, alternating: bool, burn: int = 50, n_grid: int = 101) -> float:
    eta_ro = 1.0 - 2.0 * p_ro
    n_ens, t_tot = phi_S.shape
    grid = np.linspace(-5.0 * sigma, 5.0 * sigma, n_grid)
    prior = np.exp(-0.5 * (grid / sigma) ** 2)
    prior /= np.sum(prior)

    if a == 0.0:
        T_mat = np.repeat(prior[:, None], n_grid, axis=1)
    else:
        sd = np.sqrt(1.0 - a ** 2) * sigma
        diff = grid[:, None] - a * grid[None, :]
        T_mat = np.exp(-0.5 * (diff / sd) ** 2)
        T_mat /= np.sum(T_mat, axis=0, keepdims=True)

    eff = eta_ro * np.exp(-0.5 * (1.0 - rho ** 2) * sigma ** 2)
    L_Yp = 0.5 * (1.0 + eff * np.sin(rho * grid))
    L_Ym = 1.0 - L_Yp
    L_Xp = 0.5 * (1.0 + eff * np.cos(rho * grid))
    L_Xm = 1.0 - L_Xp
    e_grid = np.exp(-1j * grid)  # (n_grid,)

    post = np.repeat(prior[:, None], n_ens, axis=1)  # (n_grid, n_ens)
    acc = 0.0 + 0.0j
    for t in range(t_tot):
        if t > 0:
            post = T_mat @ post
        use_X = alternating and (t % 2 == 0)
        mp = m_obs[:, t] > 0.0
        if use_X:
            like = np.where(mp[None, :], L_Xp[:, None], L_Xm[:, None])
        else:
            like = np.where(mp[None, :], L_Yp[:, None], L_Ym[:, None])
        post = post * like
        post /= np.sum(post, axis=0, keepdims=True)
        if t >= burn:
            z_post = e_grid @ post  # (n_ens,)
            th = -np.angle(z_post)
            acc += np.sum(np.exp(-1j * (phi_S[:, t] - th)))
    return float(np.abs(acc) / (n_ens * (t_tot - burn)))


# ---------------------------------------------------------------------------
# QC2-5: Real quantum-shot 256-leaf tree + Prior-Free CG-HSTS v2.0 vs UCT
# ---------------------------------------------------------------------------
def build_qc25_tree_coherence(sigma: float = 1.5, rho: float = 1.0, p_ro: float = 0.02) -> np.ndarray:
    """
    Exact post-ALIGN Bell coherence C(x) = Re(Z_tot) in [-1, 1] for 256 policies:
      bit 0 (MSB, bit 7): basis (0 = 2Y, 1 = 1X+1Y)
      bits (6,4,2,0): 4-bit theta_+ in {(k+0.5)*pi/16}
      bits (5,3,1):   3-bit theta_- in {(j+0.5)*pi/8}
    """
    _, Z_2y = spectator_phasors_1d(sigma, rho, ("Y", "Y"), p_ro=p_ro, n_gh=64)
    _, Z_xy = spectator_phasors_1d(sigma, rho, ("X", "Y"), p_ro=p_ro, n_gh=64)
    # Outcome order from spectator_phasors_1d: 0=(-,-), 1=(-,+), 2=(+,-), 3=(+,+)
    C = np.empty(256, dtype=np.float64)
    for x in range(256):
        basis = (x >> 7) & 1
        kp = (((x >> 6) & 1) << 3) | (((x >> 4) & 1) << 2) | (((x >> 2) & 1) << 1) | (x & 1)
        km = (((x >> 5) & 1) << 2) | (((x >> 3) & 1) << 1) | ((x >> 1) & 1)
        tp = (kp + 0.5) * np.pi / 16.0
        tm = (km + 0.5) * np.pi / 8.0
        if basis == 0:
            # 2Y: (+,+)->+tp, (-,-)->-tp, (+,-)->+tm, (-,+)->-tm
            angs = np.array([-tp, -tm, +tm, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_2y)
        else:
            # 1X+1Y: (+,+)->+tp, (+,-)->-tp, (-,+)->+tm, (-,-)->-tm
            angs = np.array([-tm, +tm, -tp, +tp])
            zt = np.sum(np.exp(1j * angs) * Z_xy)
        C[x] = float(np.real(zt))
    return C


def bit_reverse(val: int, n_bits: int) -> int:
    out = 0
    for _ in range(n_bits):
        out = (out << 1) | (val & 1)
        val >>= 1
    return out


def run_cg_hsts_v2(C_true: np.ndarray, T: int, n_shots: int, rng: np.random.Generator, c_ucb: float = 1.0, gamma_star: float = 0.45, K_cap: int = 4):
    """
    Exact Prior-Free CG-HSTS v2.0 (continuation_trees_oct2026.md §6 + §7.1)
    on binary tree of depth L = 8 (N = 256 leaves).
    """
    L = 8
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
        # Online noise floor: Welford within-leaf if df >= 4, else §7.1 finest shells (k > L/2)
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
            ln_p = np.log(n[c0] + n[c1] + 1.0)
            best_c = c0
            best_sc = -1e18
            best_mu = mu_w
            best_g = 0.0
            for c in (c0, c1):
                g_c = (2.0 * tau2[k]) / (2.0 * tau2[k] + sig2_eff[k] / n[c])
                mu_c = mu_w + g_c * (S[c] / n[c] - mu_w)
                v_c = max(0.0, 2.0 * tau2[k] * (1.0 - g_c))
                sc = mu_c + c_ucb * np.sqrt(v_c * ln_p)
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

        # Quantum Bernoulli shot query
        p_plus = 0.5 * (1.0 + C_true[leaf])
        y = 2.0 * (rng.binomial(n_shots, p_plus) / n_shots) - 1.0

        # Update Welford + tree stats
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

    # Final recommendation: highest Cotton-damped telescoping posterior mean among visited leaves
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


def run_standard_uct(C_true: np.ndarray, T: int, n_shots: int, rng: np.random.Generator, c_ucb: float = 0.5):
    """Standard UCT/MCTS with robust most-visited leaf recommendation (tie-broken by mean)."""
    L = 8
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
            ln_p = np.log(n[w])
            sc0 = S[c0] / n[c0] + c_ucb * np.sqrt(ln_p / n[c0])
            sc1 = S[c1] / n[c1] + c_ucb * np.sqrt(ln_p / n[c1])
            w = c0 if sc0 >= sc1 else c1
        if leaf is None:
            leaf = w - N

        p_plus = 0.5 * (1.0 + C_true[leaf])
        y = 2.0 * (rng.binomial(n_shots, p_plus) / n_shots) - 1.0
        node = N + leaf
        while node >= 1:
            n[node] += 1
            S[node] += y
            node >>= 1

    # Robust recommendation: most-visited leaf, tie-broken by highest empirical mean
    leaf_n = n[N:]
    max_n = int(np.max(leaf_n))
    cands = np.where(leaf_n == max_n)[0]
    means = S[N + cands] / leaf_n[cands]
    return int(cands[int(np.argmax(means))])


def run_uniform_random(C_true: np.ndarray, T: int, n_shots: int, rng: np.random.Generator):
    N = len(C_true)
    n = np.zeros(N, dtype=np.int64)
    S = np.zeros(N, dtype=np.float64)
    for _ in range(T):
        leaf = int(rng.integers(0, N))
        p_plus = 0.5 * (1.0 + C_true[leaf])
        y = 2.0 * (rng.binomial(n_shots, p_plus) / n_shots) - 1.0
        n[leaf] += 1
        S[leaf] += y
    vis = np.where(n > 0)[0]
    means = S[vis] / n[vis]
    return int(vis[int(np.argmax(means))])
