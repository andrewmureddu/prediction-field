"""
qc1core.py — Exact standard-QM Kraus / density-matrix engine for Batch QC1.

Audits Shadow Geometry v1.0 & v1.2 (SACR protocol, Theorem 12.2 Lyapunov
contraction, logical mutual information I(Q:S), spectator shadow spectroscopy,
orthogonal quadrature splitting, and Cotton-damped binary calibration).

Pure NumPy only (no scipy, no mpmath).
Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Basic operators and subspaces
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
PAULIS_1Q = (I2, X, Y, Z)

P0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
P1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)

I8 = np.eye(8, dtype=np.complex128)
I16 = np.eye(16, dtype=np.complex128)

# Weight-1 DFS subspace K_+1 = span{|001>, |010>, |100>} (indices 1, 2, 4)
IDX_K1 = np.array([1, 2, 4], dtype=int)
IDX_Q = np.array([0, 3, 5, 6, 7], dtype=int)

P_K1 = np.zeros((8, 8), dtype=np.complex128)
P_K1[IDX_K1, IDX_K1] = 1.0
Q_K1 = I8 - P_K1

E77 = np.zeros((8, 8), dtype=np.complex128)
E77[7, 7] = 1.0

KET_GHZ = np.zeros(8, dtype=np.complex128)
KET_GHZ[0] = 1.0 / np.sqrt(2.0)
KET_GHZ[7] = 1.0 / np.sqrt(2.0)

KET_PLUS_L = np.zeros(8, dtype=np.complex128)
KET_PLUS_L[4] = 1.0 / np.sqrt(2.0)  # |100>
KET_PLUS_L[2] = 1.0 / np.sqrt(2.0)  # |010>
RHO_RESET = np.outer(KET_PLUS_L, KET_PLUS_L.conj())

# Precompute the 15 non-identity 2-qubit Pauli matrices (4x4) and all 16
PAULIS_2Q_ALL = [np.kron(p1, p2) for p1 in PAULIS_1Q for p2 in PAULIS_1Q]
PAULIS_2Q_NONID = PAULIS_2Q_ALL[1:]

# IBM Sherbrooke defaults (microseconds)
SHERBROOKE = {
    "T1": 100.0,
    "T2": 75.0,
    "tau": 0.4,
    "rho_corr": 0.99,
    "p2q": 0.01,
    "p_ro": 0.02,
}


# ---------------------------------------------------------------------------
# Entropies & mutual information (bits)
# ---------------------------------------------------------------------------
def vn_entropy_bits(rho: np.ndarray) -> float:
    """Von Neumann entropy S(rho) = -Tr(rho log2 rho) in bits."""
    h = 0.5 * (rho + rho.conj().T)
    evals = np.linalg.eigvalsh(h)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def binary_entropy_bits(p):
    """Binary entropy h2(p) in bits, vectorized."""
    p = np.asarray(p, dtype=np.float64)
    p_c = np.clip(p, 1e-15, 1.0 - 1e-15)
    out = -(p_c * np.log2(p_c) + (1.0 - p_c) * np.log2(1.0 - p_c))
    out = np.where((p <= 0.0) | (p >= 1.0), 0.0, out)
    return out


def bell_mi_from_coherence(C):
    """Exact I(Q:S) in bits for dephased Bell state with off-diagonal C/2."""
    p = 0.5 * (1.0 + np.clip(np.abs(C), 0.0, 1.0))
    return 2.0 - binary_entropy_bits(p)


def partial_trace(rho: np.ndarray, dims, keep):
    """Partial trace of density matrix `rho` over subsystems not in `keep`."""
    n = len(dims)
    keep = list(keep)
    trace_out = [i for i in range(n) if i not in keep]
    reshaped = rho.reshape(list(dims) + list(dims))
    # Build einsum indices: ket indices 0..n-1, bra indices n..2n-1
    ket_idx = list(range(n))
    bra_idx = list(range(n, 2 * n))
    for t in trace_out:
        bra_idx[t] = ket_idx[t]
    out_idx = [ket_idx[k] for k in keep] + [bra_idx[k] for k in keep]
    traced = np.einsum(reshaped, ket_idx + bra_idx, out_idx)
    d_keep = int(np.prod([dims[k] for k in keep]))
    return traced.reshape((d_keep, d_keep))


def mutual_info_QS(rho_QS: np.ndarray, dim_Q: int = 2, dim_S: int = 8) -> float:
    """Quantum mutual information I(Q:S) = S(Q) + S(S) - S(QS) in bits."""
    rho_Q = partial_trace(rho_QS, (dim_Q, dim_S), keep=[0])
    rho_S = partial_trace(rho_QS, (dim_Q, dim_S), keep=[1])
    return vn_entropy_bits(rho_Q) + vn_entropy_bits(rho_S) - vn_entropy_bits(rho_QS)


# ---------------------------------------------------------------------------
# Exact Kraus operators & channel primitives
# ---------------------------------------------------------------------------
def kraus_ad_1q(p_ad: float):
    """Single-qubit T1 amplitude damping Kraus operators (|1> -> |0>)."""
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(max(0.0, 1.0 - p_ad))]], dtype=np.complex128)
    k1 = np.array([[0.0, np.sqrt(max(0.0, p_ad))], [0.0, 0.0]], dtype=np.complex128)
    return [k0, k1]


def kraus_deph_1q(p_z: float):
    """Single-qubit Z-dephasing Kraus operators."""
    k0 = np.sqrt(max(0.0, 1.0 - p_z)) * I2
    k1 = np.sqrt(max(0.0, p_z)) * Z
    return [k0, k1]


def kraus_coll_deph_3q(gamma_coll_tau: float):
    """Exact rank-4 diagonal Kraus operators for 3-qubit collective Z_tot dephasing."""
    m_vals = np.array([3 - 2 * bin(x).count("1") for x in range(8)], dtype=np.float64)
    M = np.exp(-0.25 * gamma_coll_tau * (m_vals[:, None] - m_vals[None, :]) ** 2)
    evals, evecs = np.linalg.eigh(M)
    kraus = []
    for ev, vec in zip(evals, evecs.T):
        if ev > 1e-15:
            kraus.append(np.diag(np.sqrt(ev) * vec).astype(np.complex128))
    return kraus


def kraus_2q_depol(p2q: float):
    """Exact 16 Kraus operators for 2-qubit depolarizing channel of strength p2q."""
    ks = [np.sqrt(max(0.0, 1.0 - p2q)) * PAULIS_2Q_ALL[0]]
    w = np.sqrt(max(0.0, p2q) / 15.0)
    for P in PAULIS_2Q_NONID:
        ks.append(w * P)
    return ks


def kraus_completeness_err(kraus_list) -> float:
    """Operator norm ||sum_k K_k^dag K_k - I||_inf."""
    d = kraus_list[0].shape[1]
    acc = np.zeros((d, d), dtype=np.complex128)
    for K in kraus_list:
        acc += K.conj().T @ K
    return float(np.linalg.norm(acc - np.eye(d), ord=2))


def idle_noise_params(T1: float, T2: float, tau: float, rho_corr: float):
    """Compute exact (p_ad, gamma_coll_tau, p_z_ind) keeping marginal T2 invariant."""
    if np.isinf(T1):
        p_ad = 0.0
        gamma_phi = 1.0 / T2
    else:
        p_ad = 1.0 - np.exp(-tau / T1)
        gamma_phi = (1.0 / T2) - (0.5 / T1)
        if gamma_phi < -1e-15:
            raise ValueError(f"Unphysical T2={T2} > 2*T1={2*T1}")
        gamma_phi = max(0.0, gamma_phi)
    gamma_coll_tau = rho_corr * gamma_phi * tau
    p_z_ind = 0.5 * (1.0 - np.exp(-(1.0 - rho_corr) * gamma_phi * tau))
    return p_ad, gamma_coll_tau, p_z_ind


def apply_1q_kraus(rho: np.ndarray, kraus_list, target: int, n_qubits: int, adjoint: bool = False):
    """Apply 1-qubit Kraus map (or its Hilbert-Schmidt adjoint) on `target`."""
    d = 1 << n_qubits
    shape = (2,) * (2 * n_qubits)
    r_t = rho.reshape(shape)
    out = np.zeros_like(r_t)
    bra_axis = n_qubits + target
    for K in kraus_list:
        A = K.conj().T if adjoint else K
        # Contract ket axis `target` with A (out_ket, in_ket)
        tmp = np.tensordot(A, r_t, axes=([1], [target]))
        tmp = np.moveaxis(tmp, 0, target)
        # Contract bra axis `bra_axis` with A.conj() (out_bra, in_bra)
        tmp = np.tensordot(A.conj(), tmp, axes=([1], [bra_axis]))
        tmp = np.moveaxis(tmp, 0, bra_axis)
        out += tmp
    return out.reshape((d, d))


def apply_2q_op(rho: np.ndarray, op4: np.ndarray, q1: int, q2: int, n_qubits: int):
    """Apply 2-qubit operator op4 on qubits (q1, q2): op4 @ rho @ op4^dag."""
    d = 1 << n_qubits
    shape = (2,) * (2 * n_qubits)
    r_t = rho.reshape(shape)
    op_t = op4.reshape(2, 2, 2, 2)
    # Ket side
    tmp = np.tensordot(op_t, r_t, axes=([2, 3], [q1, q2]))
    tmp = np.moveaxis(tmp, [0, 1], [q1, q2])
    # Bra side
    tmp = np.tensordot(op_t.conj(), tmp, axes=([2, 3], [n_qubits + q1, n_qubits + q2]))
    tmp = np.moveaxis(tmp, [0, 1], [n_qubits + q1, n_qubits + q2])
    return tmp.reshape((d, d))


def apply_2q_depol(rho: np.ndarray, q1: int, q2: int, p2q: float, n_qubits: int):
    """Apply 2-qubit depolarizing channel on (q1, q2) (self-adjoint)."""
    if p2q == 0.0:
        return rho.copy()
    out = (1.0 - p2q) * rho
    w = p2q / 15.0
    for P in PAULIS_2Q_NONID:
        out = out + w * apply_2q_op(rho, P, q1, q2, n_qubits)
    return out


CNOT_4 = np.array(
    [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ],
    dtype=np.complex128,
)


def apply_noisy_cnot(rho: np.ndarray, ctrl: int, targ: int, p2q: float, n_qubits: int):
    """Ideal CNOT(ctrl -> targ) followed by 2Q depolarizing noise p2q."""
    r = apply_2q_op(rho, CNOT_4, ctrl, targ, n_qubits)
    return apply_2q_depol(r, ctrl, targ, p2q, n_qubits)


def apply_noisy_cnot_adjoint(H: np.ndarray, ctrl: int, targ: int, p2q: float, n_qubits: int):
    """Exact Hilbert-Schmidt adjoint of noisy CNOT: Depol first, then CNOT^dag."""
    h1 = apply_2q_depol(H, ctrl, targ, p2q, n_qubits)
    return apply_2q_op(h1, CNOT_4, ctrl, targ, n_qubits)


def apply_idle_3q(
    rho: np.ndarray,
    T1: float,
    T2: float,
    tau: float,
    rho_corr: float,
    has_ref_Q: bool = False,
    adjoint: bool = False,
):
    """Apply exact 3-qubit idle noise (T1 AD + independent Z + collective Z_tot)."""
    p_ad, g_coll_tau, p_z_ind = idle_noise_params(T1, T2, tau, rho_corr)
    n_qubits = 4 if has_ref_Q else 3
    offset = 1 if has_ref_Q else 0
    out = rho.copy()

    # Exact commutation holds between AD, ind-Z, and coll-Z; apply in clean order
    # (reverse order for adjoint anyway for extra rigor)
    ks_ad = kraus_ad_1q(p_ad) if p_ad > 0.0 else None
    ks_z = kraus_deph_1q(p_z_ind) if p_z_ind > 0.0 else None
    ks_coll = kraus_coll_deph_3q(g_coll_tau) if g_coll_tau > 0.0 else None

    if not adjoint:
        if ks_ad is not None:
            for j in range(3):
                out = apply_1q_kraus(out, ks_ad, offset + j, n_qubits, adjoint=False)
        if ks_z is not None:
            for j in range(3):
                out = apply_1q_kraus(out, ks_z, offset + j, n_qubits, adjoint=False)
        if ks_coll is not None:
            acc = np.zeros_like(out)
            for K3 in ks_coll:
                Kfull = np.kron(I2, K3) if has_ref_Q else K3
                acc += Kfull @ out @ Kfull.conj().T
            out = acc
    else:
        if ks_coll is not None:
            acc = np.zeros_like(out)
            for K3 in ks_coll:
                Kfull = np.kron(I2, K3) if has_ref_Q else K3
                acc += Kfull.conj().T @ out @ Kfull
            out = acc
        if ks_z is not None:
            for j in range(3):
                out = apply_1q_kraus(out, ks_z, offset + j, n_qubits, adjoint=True)
        if ks_ad is not None:
            for j in range(3):
                out = apply_1q_kraus(out, ks_ad, offset + j, n_qubits, adjoint=True)
    return out


def apply_idle_1q(rho: np.ndarray, T1: float, T2: float, tau: float, has_ref_Q: bool = False):
    """Exact 1-qubit idle channel (T1 + T2) on qubit 0 (or qubit 1 if has_ref_Q)."""
    p_ad, _, p_z = idle_noise_params(T1, T2, tau, rho_corr=0.0)
    n_qubits = 2 if has_ref_Q else 1
    targ = 1 if has_ref_Q else 0
    out = rho.copy()
    if p_ad > 0.0:
        out = apply_1q_kraus(out, kraus_ad_1q(p_ad), targ, n_qubits)
    if p_z > 0.0:
        out = apply_1q_kraus(out, kraus_deph_1q(p_z), targ, n_qubits)
    return out


# ---------------------------------------------------------------------------
# v1.0 SENSE & v1.2 SACR CPTP Channels
# ---------------------------------------------------------------------------
def apply_noiseless_v10_sense(rho_3q: np.ndarray):
    """
    Noiseless v1.0 SENSE: CNOT(0->a), CNOT(1->a), CNOT(2->a), Measure(a)
    (projective Z0 Z1 Z2 parity measurement, tracing out the ancilla).
    """
    sigma = np.kron(rho_3q, P0)
    for j in range(3):
        sigma = apply_2q_op(sigma, CNOT_4, j, 3, 4)
    # Projective measurement of ancilla in {|0>, |1>} and trace out ancilla
    # Equivalent to retaining diagonal ancilla blocks <0|sigma|0> + <1|sigma|1>
    rho_0 = sigma[0::2, 0::2]
    rho_1 = sigma[1::2, 1::2]
    return rho_0 + rho_1


def apply_sacr_cycle(
    rho: np.ndarray,
    T1: float = 100.0,
    T2: float = 75.0,
    tau: float = 0.4,
    rho_corr: float = 0.99,
    p2q: float = 0.01,
    p_ro: float = 0.02,
    mode: str = "D0",
    has_ref_Q: bool = False,
):
    """
    One complete CPTP SACR cycle:
      1. Idle noise on 3 data qubits.
      2. Attach ancilla |0><0|_a and run 3 noisy CNOTs (data[j] -> a).
      3. Projective membership POVM (`1anc` or `D0`) with classical readout flip p_ro.
      4. Keep on `pass` (trace out ancilla); blind reset data to |+_L><+_L| on `fail`.
    """
    rho1 = apply_idle_3q(rho, T1, T2, tau, rho_corr, has_ref_Q=has_ref_Q)
    sigma = np.kron(rho1, P0)
    n_qubits = 5 if has_ref_Q else 4
    offset = 1 if has_ref_Q else 0
    anc = n_qubits - 1

    for j in range(3):
        sigma = apply_noisy_cnot(sigma, offset + j, anc, p2q, n_qubits)

    if mode == "1anc":
        M_pass_16 = np.kron(I8, P1)
    elif mode == "D0":
        M_pass_16 = np.kron(I8 - E77, P1)
    else:
        raise ValueError(f"Unknown SACR mode: {mode}")
    M_fail_16 = I16 - M_pass_16
    E_fail_16 = p_ro * M_pass_16 + (1.0 - p_ro) * M_fail_16

    if not has_ref_Q:
        sigma_pass = (
            (1.0 - p_ro) * (M_pass_16 @ sigma @ M_pass_16)
            + p_ro * (M_fail_16 @ sigma @ M_fail_16)
        )
        rho_keep = sigma_pass[0::2, 0::2] + sigma_pass[1::2, 1::2]
        p_fail = float(np.real(np.trace(E_fail_16 @ sigma)))
        return rho_keep + p_fail * RHO_RESET
    else:
        M_pass_32 = np.kron(I2, M_pass_16)
        M_fail_32 = np.kron(I2, M_fail_16)
        E_fail_32 = np.kron(I2, E_fail_16)
        sigma_pass = (
            (1.0 - p_ro) * (M_pass_32 @ sigma @ M_pass_32)
            + p_ro * (M_fail_32 @ sigma @ M_fail_32)
        )
        # Trace out ancilla (last qubit): even/odd stride 2
        rho_keep = sigma_pass[0::2, 0::2] + sigma_pass[1::2, 1::2]
        # Compute Tr_{SA}(E_fail_32 @ sigma) as 2x2 matrix on Q
        fail_block = (E_fail_32 @ sigma).reshape(2, 16, 2, 16)
        rho_Q_fail = np.einsum("aibi->ab", fail_block)
        return rho_keep + np.kron(rho_Q_fail, RHO_RESET)


def sacr_adjoint_Q(
    T1: float = 100.0,
    T2: float = 75.0,
    tau: float = 0.4,
    rho_corr: float = 0.99,
    p2q: float = 0.01,
    p_ro: float = 0.02,
    mode: str = "D0",
):
    """
    Compute exact 8x8 operator A = Phi^dag(Q_K1) so V(Phi(rho)) = Tr(A rho).
    Returns dict with A, eta_star, q_star, V_inf, cross_norm, diag_err.
    """
    if mode == "1anc":
        H = (1.0 - p_ro) * np.kron(Q_K1, P1) + p_ro * np.kron(Q_K1, P0)
    elif mode == "D0":
        H = (1.0 - p_ro) * np.kron(Q_K1 - E77, P1) + p_ro * (
            np.kron(E77, P1) + np.kron(Q_K1, P0)
        )
    else:
        raise ValueError(f"Unknown SACR mode: {mode}")

    # Adjoint of CNOT2, then CNOT1, then CNOT0
    for j in (2, 1, 0):
        H = apply_noisy_cnot_adjoint(H, j, 3, p2q, 4)

    # Contract ancilla |0><0|_a (even indices)
    A_pre = H[0::2, 0::2]

    # Adjoint of 3-qubit idle noise
    A = apply_idle_3q(A_pre, T1, T2, tau, rho_corr, has_ref_Q=False, adjoint=True)
    A = 0.5 * (A + A.conj().T)

    A_K = A[np.ix_(IDX_K1, IDX_K1)]
    A_Q = A[np.ix_(IDX_Q, IDX_Q)]
    eta_star = float(np.max(np.linalg.eigvalsh(A_K)))
    q_star = float(np.max(np.linalg.eigvalsh(A_Q)))
    V_inf = eta_star / (1.0 - q_star)
    cross_norm = float(np.max(np.abs(A[np.ix_(IDX_K1, IDX_Q)])))
    diag_err = float(np.max(np.abs(A - np.diag(np.diag(A)))))

    return {
        "A": A,
        "diag": np.real(np.diag(A)),
        "eta_star": eta_star,
        "q_star": q_star,
        "V_inf": V_inf,
        "cross_norm": cross_norm,
        "diag_err": diag_err,
    }


def misalignment_V(rho_3q: np.ndarray) -> float:
    """Shadow misalignment Lyapunov functional V(rho) = Tr(Q_K1 rho)."""
    return float(np.real(np.trace(Q_K1 @ rho_3q)))


# ---------------------------------------------------------------------------
# Spectator-qubit SENSE + ALIGN shadow spectroscopy (QC1-4, QC1-5)
# ---------------------------------------------------------------------------
def spectator_1a_closed_form(sigma: float, rho: float, theta: float, p_ro: float = 0.02) -> float:
    """Exact 1-Y-spectator post-ALIGN coherence C_ALIGN(theta)."""
    eta_ro = 1.0 - 2.0 * p_ro
    return float(
        np.exp(-0.5 * sigma ** 2) * np.cos(theta)
        + eta_ro * np.exp(-sigma ** 2) * np.sinh(rho * sigma ** 2) * np.sin(theta)
    )


def spectator_1a_optimal(sigma: float, rho: float, p_ro: float = 0.02):
    """Exact optimal angle theta*, C_max, C0, I_max, I0 for 1 Y-spectator."""
    eta_ro = 1.0 - 2.0 * p_ro
    a = np.exp(-0.5 * sigma ** 2)
    b = eta_ro * np.exp(-sigma ** 2) * np.sinh(rho * sigma ** 2)
    theta_star = float(np.arctan2(b, a))
    C_max = float(np.hypot(a, b))
    C0 = float(a)
    I_max = float(bell_mi_from_coherence(C_max))
    I0 = float(bell_mi_from_coherence(C0))
    return {"theta_star": theta_star, "C_max": C_max, "C0": C0, "I_max": I_max, "I0": I0}


def spectator_1a_quad2d(sigma: float, rho: float, theta: float, p_ro: float = 0.02, n_gh: int = 40) -> float:
    """Exact 2D Gauss-Hermite quadrature over (phi_S, zeta) for 1 Y-spectator."""
    eta_ro = 1.0 - 2.0 * p_ro
    x, w = np.polynomial.hermite.hermgauss(n_gh)
    w = w / np.sqrt(np.pi)
    z1 = np.sqrt(2.0) * sigma * x  # phi_S
    z2 = np.sqrt(2.0) * sigma * x  # zeta
    phi_S = z1[:, None]
    phi_A = rho * phi_S + np.sqrt(max(0.0, 1.0 - rho ** 2)) * z2[None, :]
    p_plus = 0.5 * (1.0 + eta_ro * np.sin(phi_A))
    p_minus = 1.0 - p_plus
    # Re(exp(i*theta)*p_plus*exp(-i*phi_S) + exp(-i*theta)*p_minus*exp(-i*phi_S))
    integrand = p_plus * np.cos(phi_S - theta) + p_minus * np.cos(phi_S + theta)
    return float(np.sum((w[:, None] * w[None, :]) * integrand))


def spectator_phasors_1d(sigma: float, rho: float, bases, p_ro: float = 0.02, n_gh: int = 64):
    """
    Exact conditional complex phasors Z(m) = E[P(m|phi_S) exp(-i phi_S)] for
    K_a conditionally independent spectators phi_{A_j} = rho*phi_S + sqrt(1-rho^2)*zeta_j.
    `bases` is a sequence of 'X' or 'Y' of length K_a.
    Returns (M_outcomes [2^Ka x Ka in {-1, +1}], Z [2^Ka complex]).
    """
    eta_ro = 1.0 - 2.0 * p_ro
    Ka = len(bases)
    x, w = np.polynomial.hermite.hermgauss(n_gh)
    w = w / np.sqrt(np.pi)
    phi_S = np.sqrt(2.0) * sigma * x  # shape (n_gh,)
    damp = np.exp(-0.5 * (1.0 - rho ** 2) * sigma ** 2)
    eff = eta_ro * damp

    # Conditional expectation of spectator spin given phi_S: shape (Ka, n_gh)
    trig = np.empty((Ka, n_gh), dtype=np.float64)
    for j, b in enumerate(bases):
        if b == "Y":
            trig[j] = eff * np.sin(rho * phi_S)
        elif b == "X":
            trig[j] = eff * np.cos(rho * phi_S)
        else:
            raise ValueError(f"Unknown basis {b}")

    # Enumerate all 2^Ka outcomes in {-1, +1}^Ka
    n_out = 1 << Ka
    M_out = np.empty((n_out, Ka), dtype=np.float64)
    for idx in range(n_out):
        for j in range(Ka):
            M_out[idx, j] = 1.0 if ((idx >> (Ka - 1 - j)) & 1) else -1.0

    # Probabilities P(m | phi_S): shape (n_out, n_gh)
    probs = np.ones((n_out, n_gh), dtype=np.float64)
    for j in range(Ka):
        probs *= 0.5 * (1.0 + M_out[:, j : j + 1] * trig[j : j + 1, :])

    phasor = np.exp(-1j * phi_S) * w  # shape (n_gh,)
    Z_out = probs @ phasor  # shape (n_out,)
    return M_out, Z_out


def spectator_bayes_coherence(sigma: float, rho: float, bases, p_ro: float = 0.02, n_gh: int = 64) -> float:
    """Exact Bayes-optimal post-ALIGN coherence sum_m |Z(m)|."""
    _, Z_out = spectator_phasors_1d(sigma, rho, bases, p_ro=p_ro, n_gh=n_gh)
    return float(np.sum(np.abs(Z_out)))


def bisect_sigma_crossover(rho: float = 1.0, p_ro: float = 0.02, lo: float = 0.5, hi: float = 1.5, tol: float = 1e-11):
    """Bisect sigma_x where C_{XY}(sigma) == C_{YY}(sigma)."""
    def diff(s):
        return (
            spectator_bayes_coherence(s, rho, ("X", "Y"), p_ro=p_ro)
            - spectator_bayes_coherence(s, rho, ("Y", "Y"), p_ro=p_ro)
        )

    f_lo = diff(lo)
    f_hi = diff(hi)
    if f_lo * f_hi > 0:
        raise RuntimeError(f"Bracket failed: diff({lo})={f_lo}, diff({hi})={f_hi}")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f_mid = diff(mid)
        if f_lo * f_mid <= 0:
            hi, f_hi = mid, f_mid
        else:
            lo, f_lo = mid, f_mid
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# QC1-5: Finite-sample binary OLS + Cotton Schur damping
# ---------------------------------------------------------------------------
def calibrate_and_eval_qc15(
    rho: float,
    M: int,
    gammas: np.ndarray,
    sigma: float = 1.0,
    p_ro: float = 0.02,
    Ka: int = 4,
    S_mc: int = 2500,
    seed: int = 20261216,
    ridge: float = 1e-6,
):
    """
    Sample S_mc training sets of M binary Y-basis calibration shots on (S, A1..AKa),
    fit ridge OLS w_hat = (M_A^T M_A + ridge I)^{-1} (M_A^T m_S), and evaluate exact
    test-time mutual information gain Delta I(gamma) for theta(m_A) = gamma * w_hat^T m_A.
    """
    eta_ro = 1.0 - 2.0 * p_ro
    rng = np.random.default_rng(seed)

    phi_S = rng.normal(0.0, sigma, size=(S_mc, M))
    zeta = rng.normal(0.0, sigma, size=(S_mc, M, Ka))
    phi_A = rho * phi_S[:, :, None] + np.sqrt(max(0.0, 1.0 - rho ** 2)) * zeta

    p_S = 0.5 * (1.0 + eta_ro * np.sin(phi_S))
    p_A = 0.5 * (1.0 + eta_ro * np.sin(phi_A))

    m_S = np.where(rng.random((S_mc, M)) < p_S, 1.0, -1.0)
    M_A = np.where(rng.random((S_mc, M, Ka)) < p_A, 1.0, -1.0)

    # Batch ridge OLS solve: (M_A^T M_A + ridge I) w = M_A^T m_S
    G = np.einsum("smi,smj->sij", M_A, M_A) + ridge * np.eye(Ka)[None, :, :]
    rhs = np.einsum("smi,sm->si", M_A, m_S)
    w_hat = np.linalg.solve(G, rhs[:, :, None])[:, :, 0]  # (S_mc, Ka)

    # Exact test phasors over all 2^Ka binary outcomes
    M_out, Z_out = spectator_phasors_1d(sigma, rho, ("Y",) * Ka, p_ro=p_ro, n_gh=64)
    I0 = float(bell_mi_from_coherence(np.exp(-0.5 * sigma ** 2)))
    raw_angles = w_hat @ M_out.T  # (S_mc, 2^Ka)

    gammas = np.asarray(gammas, dtype=np.float64)
    mean_dI = np.empty(len(gammas), dtype=np.float64)
    se_dI = np.empty(len(gammas), dtype=np.float64)
    max_imag = 0.0
    neg_frac_max = 0.0

    for idx, g in enumerate(gammas):
        Z_tot = np.exp(1j * g * raw_angles) @ Z_out  # (S_mc,)
        max_imag = max(max_imag, float(np.max(np.abs(np.imag(Z_tot)))))
        neg_frac_max = max(neg_frac_max, float(np.mean(np.real(Z_tot) < 0.0)))
        I_draws = bell_mi_from_coherence(np.abs(Z_tot))
        dI = I_draws - I0
        mean_dI[idx] = float(np.mean(dI))
        se_dI[idx] = float(np.std(dI, ddof=1) / np.sqrt(S_mc))

    return {
        "gammas": gammas,
        "mean_dI": mean_dI,
        "se_dI": se_dI,
        "I0": I0,
        "max_imag": max_imag,
        "neg_frac_max": neg_frac_max,
        "w_hat_mean": np.mean(w_hat, axis=0),
    }
