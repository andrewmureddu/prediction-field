"""
indep_qc1.py — Clean-room independent audit for Batch QC1.

Imports NOTHING from qc1core.py or qc1score.py.
Uses completely independent algorithms:
  - Explicit matrix Kronecker products (no tensordot reshapes) for CNOT & Paulis;
  - Explicit Gaussian-phase Simpson quadrature for collective dephasing (no Hadamard eig);
  - Forward-channel optimization over basis + Haar-random pure states for q*, eta* (no adjoint);
  - SVD singular values for von Neumann entropy;
  - Direct Monte Carlo sampling of (phi_S, phi_A, outcomes) for QC1-4;
  - Independent RNG + np.linalg.lstsq + independent test-set MC for QC1-5.

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np


# ---------------------------------------------------------------------------
# Basic linear algebra (explicit Kronecker construction)
# ---------------------------------------------------------------------------
def kron_all(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


I2 = np.eye(2, dtype=np.complex128)
PX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
PY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
PZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
P1Q = [I2, PX, PY, PZ]
PROJ0 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
PROJ1 = np.array([[0, 0], [0, 1]], dtype=np.complex128)


def op_on_qubit(op, q, n):
    mats = [I2] * n
    mats[q] = op
    return kron_all(mats)


def cnot_matrix(ctrl, targ, n):
    m0 = [I2] * n
    m0[ctrl] = PROJ0
    m1 = [I2] * n
    m1[ctrl] = PROJ1
    m1[targ] = PX
    return kron_all(m0) + kron_all(m1)


def pauli_2q_matrices(q1, q2, n):
    """Return the 15 non-identity Pauli matrices acting on (q1, q2) in n-qubit space."""
    out = []
    for a in range(4):
        for b in range(4):
            if a == 0 and b == 0:
                continue
            mats = [I2] * n
            mats[q1] = P1Q[a]
            mats[q2] = P1Q[b]
            out.append(kron_all(mats))
    return out


def svd_entropy_bits(rho):
    """Von Neumann entropy via SVD singular values (independent of eigvalsh)."""
    s = np.linalg.svd(0.5 * (rho + rho.conj().T), compute_uv=False)
    s = s[s > 1e-15]
    return float(-np.sum(s * np.log2(s)))


def ptrace_2_8(rho16):
    """Return (rho_Q [2x2], rho_S [8x8]) from 16x16 matrix on Q x S."""
    r = rho16.reshape(2, 8, 2, 8)
    rho_Q = np.zeros((2, 2), dtype=np.complex128)
    for i in range(8):
        rho_Q += r[:, i, :, i]
    rho_S = r[0, :, 0, :] + r[1, :, 1, :]
    return rho_Q, rho_S


def ptrace_2_2(rho4):
    r = rho4.reshape(2, 2, 2, 2)
    rho_Q = r[:, 0, :, 0] + r[:, 1, :, 1]
    rho_S = r[0, :, 0, :] + r[1, :, 1, :]
    return rho_Q, rho_S


def mi_2_8(rho16):
    rq, rs = ptrace_2_8(rho16)
    return svd_entropy_bits(rq) + svd_entropy_bits(rs) - svd_entropy_bits(rho16)


def mi_2_2(rho4):
    rq, rs = ptrace_2_2(rho4)
    return svd_entropy_bits(rq) + svd_entropy_bits(rs) - svd_entropy_bits(rho4)


# ---------------------------------------------------------------------------
# Explicit channel builders (Simpson Gaussian phase average for collective Z)
# ---------------------------------------------------------------------------
def build_idle_3q_ops(T1, T2, tau, rho_corr, n_qubits, offset):
    if np.isinf(T1):
        p_ad = 0.0
        g_phi = 1.0 / T2
    else:
        p_ad = 1.0 - np.exp(-tau / T1)
        g_phi = 1.0 / T2 - 0.5 / T1
    var_coll = 2.0 * rho_corr * g_phi * tau
    p_z = 0.5 * (1.0 - np.exp(-(1.0 - rho_corr) * g_phi * tau))

    ad_ops = []
    if p_ad > 0.0:
        k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - p_ad)]], dtype=np.complex128)
        k1 = np.array([[0.0, np.sqrt(p_ad)], [0.0, 0.0]], dtype=np.complex128)
        for j in range(3):
            ad_ops.append((op_on_qubit(k0, offset + j, n_qubits), op_on_qubit(k1, offset + j, n_qubits)))

    z_ops = []
    if p_z > 0.0:
        for j in range(3):
            z_ops.append((p_z, op_on_qubit(PZ, offset + j, n_qubits)))

    # Collective Z_tot diagonal eigenvalues
    Ztot = (
        op_on_qubit(PZ, offset, n_qubits)
        + op_on_qubit(PZ, offset + 1, n_qubits)
        + op_on_qubit(PZ, offset + 2, n_qubits)
    )
    zdiag = np.real(np.diag(Ztot))

    return ad_ops, z_ops, var_coll, zdiag


def apply_idle_explicit(rho, ops):
    ad_ops, z_ops, var_coll, zdiag = ops
    out = rho.copy()
    # Collective dephasing via direct Gaussian-phase Simpson quadrature
    if var_coll > 0.0:
        sig = np.sqrt(var_coll)
        L = 10.0 * sig
        N = 120  # even for Simpson
        xs = np.linspace(-L, L, N + 1)
        h = (2.0 * L) / N
        sw = np.ones(N + 1)
        sw[1:-1:2] = 4.0
        sw[2:-2:2] = 2.0
        weights = sw * (h / 3.0) * np.exp(-0.5 * (xs / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        acc = np.zeros_like(out)
        for x, w in zip(xs, weights):
            phase = np.exp(-0.5j * x * zdiag)
            acc += w * (phase[:, None] * out * phase[None, :].conj())
        out = acc
    for p_z, Zj in z_ops:
        out = (1.0 - p_z) * out + p_z * (Zj @ out @ Zj)
    for K0, K1 in ad_ops:
        out = K0 @ out @ K0.conj().T + K1 @ out @ K1.conj().T
    return out


class ExplicitSACR:
    """Explicit 16x16 or 32x32 matrix-multiplication SACR channel."""

    def __init__(self, T1, T2, tau, rho_corr, p2q, p_ro, mode="D0", has_ref_Q=False):
        self.mode = mode
        self.has_ref_Q = has_ref_Q
        self.p2q = p2q
        self.p_ro = p_ro
        n_data = 4 if has_ref_Q else 3
        offset = 1 if has_ref_Q else 0
        self.idle_ops = build_idle_3q_ops(T1, T2, tau, rho_corr, n_data, offset)

        n_full = n_data + 1
        anc = n_full - 1
        self.cnots = [cnot_matrix(offset + j, anc, n_full) for j in range(3)]
        self.paulis = [pauli_2q_matrices(offset + j, anc, n_full) for j in range(3)]

        # Projectors on (data, ancilla)
        e77 = np.zeros((8, 8), dtype=np.complex128)
        e77[7, 7] = 1.0
        if mode == "1anc":
            mp16 = np.kron(np.eye(8), PROJ1)
        else:
            mp16 = np.kron(np.eye(8) - e77, PROJ1)
        mf16 = np.eye(16) - mp16
        ef16 = p_ro * mp16 + (1.0 - p_ro) * mf16

        if has_ref_Q:
            self.M_pass = np.kron(I2, mp16)
            self.M_fail = np.kron(I2, mf16)
            self.E_fail = np.kron(I2, ef16)
        else:
            self.M_pass = mp16
            self.M_fail = mf16
            self.E_fail = ef16

        ket_pl = np.zeros(8, dtype=np.complex128)
        ket_pl[4] = 1.0 / np.sqrt(2.0)
        ket_pl[2] = 1.0 / np.sqrt(2.0)
        self.rho_reset = np.outer(ket_pl, ket_pl.conj())

    def step(self, rho):
        r1 = apply_idle_explicit(rho, self.idle_ops)
        sig = np.kron(r1, PROJ0)
        for U, plist in zip(self.cnots, self.paulis):
            sig = U @ sig @ U.conj().T
            if self.p2q > 0.0:
                acc = (1.0 - self.p2q) * sig
                w = self.p2q / 15.0
                for P in plist:
                    acc += w * (P @ sig @ P)
                sig = acc
        sig_pass = (
            (1.0 - self.p_ro) * (self.M_pass @ sig @ self.M_pass)
            + self.p_ro * (self.M_fail @ sig @ self.M_fail)
        )
        rho_keep = sig_pass[0::2, 0::2] + sig_pass[1::2, 1::2]
        if not self.has_ref_Q:
            p_fail = float(np.real(np.trace(self.E_fail @ sig)))
            return rho_keep + p_fail * self.rho_reset
        else:
            eb = (self.E_fail @ sig).reshape(2, 16, 2, 16)
            rho_q_fail = np.zeros((2, 2), dtype=np.complex128)
            for i in range(16):
                rho_q_fail += eb[:, i, :, i]
            return rho_keep + np.kron(rho_q_fail, self.rho_reset)


def audit_qc1_1():
    print("=" * 72)
    print("INDEP AUDIT QC1-1: v1.0 SENSE & CORRELATION THRESHOLD")
    print("=" * 72)
    ket_ghz = np.zeros(8, dtype=np.complex128)
    ket_ghz[0] = ket_ghz[7] = 1.0 / np.sqrt(2.0)
    ket_dfs = np.zeros(8, dtype=np.complex128)
    ket_dfs[4] = ket_dfs[2] = 1.0 / np.sqrt(2.0)

    # Noiseless v1.0 SENSE via explicit 16x16 CNOT product
    U_sense = cnot_matrix(2, 3, 4) @ cnot_matrix(1, 3, 4) @ cnot_matrix(0, 3, 4)
    def sense(rho8):
        s = U_sense @ np.kron(rho8, PROJ0) @ U_sense.conj().T
        return s[0::2, 0::2] + s[1::2, 1::2]

    rg = sense(np.outer(ket_ghz, ket_ghz.conj()))
    rd = sense(np.outer(ket_dfs, ket_dfs.conj()))
    print(f"  Noiseless SENSE: GHZ coh={2*abs(rg[0,7]):.3e}, DFS coh={2*abs(rd[4,2]):.15f}")

    for rc in (0.0, 0.50, 0.99):
        ops = build_idle_3q_ops(np.inf, 75.0, 75.0, rc, 3, 0)
        d_f = apply_idle_explicit(np.outer(ket_dfs, ket_dfs.conj()), ops)
        g_f = apply_idle_explicit(np.outer(ket_ghz, ket_ghz.conj()), ops)
        gd = -np.log(2.0 * abs(d_f[4, 2]))
        gg = -np.log(2.0 * abs(g_f[0, 7]))
        print(f"  rho={rc:4.2f}: G_DFS/G_1q={gd:.8f} (boost={1/gd:.4f}x), G_GHZ/G_1q={gg:.8f}")


def audit_qc1_2():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC1-2: FORWARD-CHANNEL MAXIMIZATION FOR (q*, eta*, V_inf)")
    print("=" * 72)
    idx_K = [1, 2, 4]
    idx_Q = [0, 3, 5, 6, 7]
    Q_mat = np.diag([1, 0, 0, 1, 0, 1, 1, 1]).astype(np.complex128)
    rng = np.random.default_rng(7771)

    def forward_lyap(p2q, mode):
        ch = ExplicitSACR(100.0, 75.0, 0.4, 0.99, p2q, 0.02, mode=mode, has_ref_Q=False)
        eta_max = 0.0
        for idx in idx_K:
            v = np.zeros(8, dtype=np.complex128)
            v[idx] = 1.0
            out = ch.step(np.outer(v, v.conj()))
            eta_max = max(eta_max, float(np.real(np.trace(Q_mat @ out))))
        for _ in range(80):
            c = rng.normal(size=3) + 1j * rng.normal(size=3)
            c /= np.linalg.norm(c)
            v = np.zeros(8, dtype=np.complex128)
            v[idx_K] = c
            out = ch.step(np.outer(v, v.conj()))
            eta_max = max(eta_max, float(np.real(np.trace(Q_mat @ out))))

        q_max = 0.0
        for idx in idx_Q:
            v = np.zeros(8, dtype=np.complex128)
            v[idx] = 1.0
            out = ch.step(np.outer(v, v.conj()))
            q_max = max(q_max, float(np.real(np.trace(Q_mat @ out))))
        for _ in range(80):
            c = rng.normal(size=5) + 1j * rng.normal(size=5)
            c /= np.linalg.norm(c)
            v = np.zeros(8, dtype=np.complex128)
            v[idx_Q] = c
            out = ch.step(np.outer(v, v.conj()))
            q_max = max(q_max, float(np.real(np.trace(Q_mat @ out))))

        return eta_max, q_max, eta_max / (1.0 - q_max)

    e1, q1, v1 = forward_lyap(0.01, "1anc")
    print(f"  1anc (p2q=0.01): eta*={e1:.6f}, q*={q1:.6f}, V_inf={v1:.6f}")
    v_map = {}
    for p2q in (0.01, 0.03, 0.05):
        ed, qd, vd = forward_lyap(p2q, "D0")
        v_map[p2q] = vd
        print(f"  D0   (p2q={p2q:4.2f}): eta*={ed:.6f}, q*={qd:.6f}, V_inf={vd:.6f}")
    sr = (v_map[0.05] - v_map[0.03]) / (v_map[0.03] - v_map[0.01])
    print(f"  Forward slope ratio (0.05-0.03)/(0.03-0.01) = {sr:.6f}")


def audit_qc1_3():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC1-3: 100-CYCLE EXPLICIT 32x32 EVOLUTION + SVD ENTROPY")
    print("=" * 72)
    ket_qs = np.zeros(16, dtype=np.complex128)
    ket_qs[4] = 1.0 / np.sqrt(2.0)
    ket_qs[8 + 2] = 1.0 / np.sqrt(2.0)
    rho_sacr = np.outer(ket_qs, ket_qs.conj())
    rho_dfs = rho_sacr.copy()

    ket_1q = np.array([1, 0, 0, 1], dtype=np.complex128) / np.sqrt(2.0)
    rho_1q = np.outer(ket_1q, ket_1q.conj())

    ch = ExplicitSACR(100.0, 75.0, 0.4, 0.99, 0.01, 0.02, mode="D0", has_ref_Q=True)
    idle_dfs = ch.idle_ops

    # 1-qubit idle ops on qubit 1 of 2-qubit system
    p_ad = 1.0 - np.exp(-0.4 / 100.0)
    g_phi = 1.0 / 75.0 - 0.5 / 100.0
    p_z = 0.5 * (1.0 - np.exp(-g_phi * 0.4))
    K0_1 = np.kron(I2, np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - p_ad)]], dtype=np.complex128))
    K1_1 = np.kron(I2, np.array([[0.0, np.sqrt(p_ad)], [0.0, 0.0]], dtype=np.complex128))
    Z_1 = np.kron(I2, PZ)

    for _ in range(100):
        rho_sacr = ch.step(rho_sacr)
        rho_dfs = apply_idle_explicit(rho_dfs, idle_dfs)
        rho_1q = (1.0 - p_z) * rho_1q + p_z * (Z_1 @ rho_1q @ Z_1)
        rho_1q = K0_1 @ rho_1q @ K0_1.conj().T + K1_1 @ rho_1q @ K1_1.conj().T

    Q_mat = np.diag([1, 0, 0, 1, 0, 1, 1, 1]).astype(np.complex128)
    _, rho_S_sacr = ptrace_2_8(rho_sacr)
    align_100 = 1.0 - float(np.real(np.trace(Q_mat @ rho_S_sacr)))
    I_sacr = mi_2_8(rho_sacr)
    I_dfs = mi_2_8(rho_dfs)
    I_1q = mi_2_2(rho_1q)
    print(
        f"  100 cycles (40 us): 1-V_SACR={align_100:.6f} | "
        f"I_SACR={I_sacr:.6f} | I_DFS={I_dfs:.6f} | I_1q={I_1q:.6f} | "
        f"ratio={I_dfs/I_sacr:.2f}x"
    )


def audit_qc1_4():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC1-4: MONTE CARLO SPECTATOR DENSITY-MATRIX AVERAGE")
    print("=" * 72)
    rng = np.random.default_rng(44401)
    N = 400_000
    eta_ro = 0.96

    def mi_from_c(c):
        p = 0.5 * (1.0 + min(1.0, abs(c)))
        if p <= 0.0 or p >= 1.0:
            return 2.0
        return float(2.0 + p * np.log2(p) + (1.0 - p) * np.log2(1.0 - p))

    # (a) Ka=1, sigma=1.0, rho=0.95
    phi_S = rng.normal(0.0, 1.0, N)
    zeta = rng.normal(0.0, 1.0, N)
    phi_A = 0.95 * phi_S + np.sqrt(1.0 - 0.95 ** 2) * zeta
    mA = np.where(rng.random(N) < 0.5 * (1.0 + eta_ro * np.sin(phi_A)), 1, -1)
    # Estimate conditional phasors directly from MC samples
    z_p = np.mean(np.exp(-1j * phi_S)[mA == 1]) * np.mean(mA == 1)
    z_m = np.mean(np.exp(-1j * phi_S)[mA == -1]) * np.mean(mA == -1)
    C_1a = abs(z_p) + abs(z_m)
    C0_1a = abs(np.mean(np.exp(-1j * phi_S)))
    dI_95 = mi_from_c(C_1a) - mi_from_c(C0_1a)
    print(f"  (a) MC (N={N}): rho=0.95 C0={C0_1a:.5f} -> C_max={C_1a:.5f}, dI={dI_95:+.5f} bits")

    # (b) Ka=2, rho=1.0 at sigma=0.5, 1.0, 1.2, 1.5
    for sig in (0.5, 1.0, 1.2, 1.5):
        ph = rng.normal(0.0, sig, N)
        e_ph = np.exp(-1j * ph)
        mY1 = np.where(rng.random(N) < 0.5 * (1.0 + eta_ro * np.sin(ph)), 1, -1)
        mY2 = np.where(rng.random(N) < 0.5 * (1.0 + eta_ro * np.sin(ph)), 1, -1)
        mX1 = np.where(rng.random(N) < 0.5 * (1.0 + eta_ro * np.cos(ph)), 1, -1)
        C_yy = 0.0
        C_xy = 0.0
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                mask_yy = (mY1 == s1) & (mY2 == s2)
                C_yy += abs(np.sum(e_ph[mask_yy])) / N
                mask_xy = (mX1 == s1) & (mY2 == s2)
                C_xy += abs(np.sum(e_ph[mask_xy])) / N
        print(f"  (b) MC sigma={sig:4.2f}: C_YY={C_yy:.5f}, C_XY={C_xy:.5f}, diff={C_xy - C_yy:+.5f}")


def audit_qc1_5():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC1-5: LSTSQ + INDEPENDENT MC TEST EVALUATION")
    print("=" * 72)
    rng = np.random.default_rng(55501)
    eta_ro = 0.96
    sigma = 1.0
    Ka = 4
    S_mc = 1500
    N_test = 40_000

    def mi_vec(c):
        p = 0.5 * (1.0 + np.clip(np.abs(c), 0.0, 1.0))
        pc = np.clip(p, 1e-15, 1.0 - 1e-15)
        return 2.0 + pc * np.log2(pc) + (1.0 - pc) * np.log2(1.0 - pc)

    I0 = float(mi_vec(np.exp(-0.5 * sigma ** 2)))
    gammas = np.round(np.arange(0.0, 1.3001, 0.05), 4)

    for rho, M in [(0.35, 16), (0.35, 32), (0.35, 100), (0.70, 16), (0.95, 16)]:
        # Independent large test sample to estimate empirical 16 phasors (no GH quadrature!)
        pS_t = rng.normal(0.0, sigma, N_test)
        pA_t = rho * pS_t[:, None] + np.sqrt(1.0 - rho ** 2) * rng.normal(0.0, sigma, (N_test, Ka))
        mA_t = np.where(rng.random((N_test, Ka)) < 0.5 * (1.0 + eta_ro * np.sin(pA_t)), 1.0, -1.0)
        # Map binary vector to index 0..15
        bits = (mA_t > 0).astype(int)
        codes = bits[:, 0] * 8 + bits[:, 1] * 4 + bits[:, 2] * 2 + bits[:, 3]
        M_out = np.array([[1.0 if ((idx >> (3 - j)) & 1) else -1.0 for j in range(4)] for idx in range(16)])
        Z_mc = np.array([np.sum(np.exp(-1j * pS_t[codes == idx])) / N_test for idx in range(16)])
        # Symmetrize Z_mc slightly? No — keep completely raw MC estimate!

        # Fit S_mc draws via np.linalg.lstsq
        W = np.empty((S_mc, Ka), dtype=np.float64)
        for s in range(S_mc):
            pS = rng.normal(0.0, sigma, M)
            pA = rho * pS[:, None] + np.sqrt(1.0 - rho ** 2) * rng.normal(0.0, sigma, (M, Ka))
            mS = np.where(rng.random(M) < 0.5 * (1.0 + eta_ro * np.sin(pS)), 1.0, -1.0)
            mA = np.where(rng.random((M, Ka)) < 0.5 * (1.0 + eta_ro * np.sin(pA)), 1.0, -1.0)
            W[s], _, _, _ = np.linalg.lstsq(mA, mS, rcond=None)

        raw_ang = W @ M_out.T
        means = []
        for g in gammas:
            zt = np.exp(1j * g * raw_ang) @ Z_mc
            means.append(float(np.mean(mi_vec(np.abs(zt)) - I0)))
        means = np.array(means)
        i_best = int(np.argmax(means))
        i_1 = int(np.argmin(np.abs(gammas - 1.0)))
        print(
            f"  rho={rho:4.2f}, M={M:3d}: dI(g=1.0)={means[i_1]:+.5f} | "
            f"g*={gammas[i_best]:.2f}, dI(g*)={means[i_best]:+.5f}"
        )


def main():
    t0 = time.perf_counter()
    audit_qc1_1()
    audit_qc1_2()
    audit_qc1_3()
    audit_qc1_4()
    audit_qc1_5()
    print(f"\nINDEP AUDIT COMPLETE | elapsed = {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
