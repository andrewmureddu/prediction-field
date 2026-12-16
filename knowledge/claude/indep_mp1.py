"""
Independent clean-room audit for Batch MP1 (`indep_mp1.py`).

Imports NOTHING from mp1core.py, mp1score.py, ajcore.py, or akcore.py.
Independent routes:
  - Explicit global 2(N+2) x 2(N+2) symplectic propagator matrix multiplication
    (first-order Euler slices R(omega dt) @ M(0, sqrt(dt))) to construct (V_un, B, D)
    directly from the full unitary dilation of (Q, S, E_1, ..., E_N).
  - Bosonic entropies computed from |eigvals(1j * Omega @ V)| (no Cholesky).
  - Direct joint (Y_tr, S_tr) simulation from full joint Cholesky + np.linalg.lstsq
    (no conditional regression shortcut or Wishart shortcut), with independent RNG seeds.

Author: Gemini 4 Neon (Antigravity), 2026-12-16.
"""
import time
import numpy as np

R0 = 0.5
LN2 = float(np.log(2.0))


def omega_2m(m):
    J1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    return np.kron(np.eye(m), J1)


def f_boson(nu):
    if nu <= 1.0 + 1e-14:
        return 0.0
    t = 0.5 * (nu - 1.0)
    return ((1.0 + t) * np.log(1.0 + t) - t * np.log(t)) / LN2


def S_eig(V):
    """Bosonic entropy from |eigvals(1j * Omega @ V)| (no Cholesky)."""
    m = V.shape[0] // 2
    ev = np.abs(np.linalg.eigvals(1j * (omega_2m(m) @ V)))
    ev = np.sort(ev)[::2]  # eigenvalues come in +-nu pairs, so |ev| has duplicates [nu1, nu1, nu2, nu2]
    return sum(f_boson(float(x)) for x in ev)


def I_qs_eig(V4):
    return S_eig(V4[:2, :2]) + S_eig(V4[2:, 2:]) - S_eig(V4)


def global_propagator_qsy(T, N, omega=0.0, alpha=0.0, r0=R0):
    """
    Build the full 2(N+2) x 2(N+2) symplectic matrix U acting on (Q, S, E_1, ..., E_N)
    using first-order Euler slice ordering (collision then rotation, independent of Strang),
    propagate V_init = V_TMSV(r0) (+) I_{2N}, and read out homodyne quadrature alpha on each E_k.
    """
    dt = float(T) / int(N)
    g = float(np.sqrt(dt))
    c, s = float(np.cosh(2.0 * r0)), float(np.sinh(2.0 * r0))

    dim = 2 * (N + 2)
    V_init = np.eye(dim, dtype=float)
    V_init[:4, :4] = np.array([
        [c, 0.0, s, 0.0],
        [0.0, c, 0.0, -s],
        [s, 0.0, c, 0.0],
        [0.0, -s, 0.0, c],
    ], dtype=float)

    # Accumulate total propagator U on (Q, S, E_1, ..., E_N)
    # Track linear transform of rows (2, 3) and E_k rows directly via matrix ops
    U = np.eye(dim, dtype=float)
    co, so = float(np.cos(omega * dt)), float(np.sin(omega * dt))
    R_step = np.array([[co, so], [-so, co]], dtype=float)

    for k in range(N):
        ek = 4 + 2 * k
        # QND collision M(0, g):
        # p_S' = p_S - g p_Ek; x_Ek' = x_Ek + g x_S
        row_xS = U[2, :].copy()
        row_pE = U[ek + 1, :].copy()
        U[3, :] -= g * row_pE
        U[ek, :] += g * row_xS
        # Full Euler rotation on S
        if omega != 0.0:
            U[2:4, :] = R_step @ U[2:4, :]

    # Global covariance of (Q, S, E_1', ..., E_N')
    V_full = U @ V_init @ U.T
    V_full = 0.5 * (V_full + V_full.T)

    # Measurement projection P mapping (Q, S, E_1', ..., E_N') -> (Q, S, y_1, ..., y_N)
    P = np.zeros((4 + N, dim), dtype=float)
    P[:4, :4] = np.eye(4)
    ca, sa = float(np.cos(alpha)), float(np.sin(alpha))
    for k in range(N):
        ek = 4 + 2 * k
        P[4 + k, ek] = ca
        P[4 + k, ek + 1] = sa

    Cov = P @ V_full @ P.T
    Cov = 0.5 * (Cov + Cov.T)
    return Cov[:4, :4], Cov[:2, 4:], Cov[2:4, 4:], Cov[4:, 4:]


def kl_vecchia_direct(D, m):
    N = D.shape[0]
    sign, logdet = np.linalg.slogdet(D)
    assert sign > 0
    s2 = []
    for k in range(N):
        lo = max(0, k - m)
        if lo == k:
            s2.append(D[k, k])
        else:
            sub = D[lo:k, lo:k]
            rhs = D[lo:k, k]
            s2.append(float(D[k, k] - rhs @ np.linalg.solve(sub, rhs)))
    return 0.5 * (float(np.sum(np.log(s2))) - float(logdet))


def fb_cov_single(V_un, B_QY, B_SY, D, W, gamma, mode):
    V = V_un.copy()
    if mode == "1d_p":
        # W is (N,)
        bqw = B_QY @ W
        bsw = B_SY @ W
        wdw = float(W @ D @ W)
        V[0:2, 3] -= gamma * bqw
        V[3, 0:2] -= gamma * bqw
        V[2, 3] -= gamma * bsw[0]
        V[3, 2] -= gamma * bsw[0]
        V[3, 3] += -2.0 * gamma * bsw[1] + (gamma ** 2) * wdw
    else:
        # W is (2, N)
        bqw = B_QY @ W.T
        bsw = B_SY @ W.T
        wdw = W @ D @ W.T
        V[0:2, 2:4] -= gamma * bqw
        V[2:4, 0:2] -= gamma * bqw.T
        V[2:4, 2:4] += -gamma * (bsw + bsw.T) + (gamma ** 2) * wdw
    return 0.5 * (V + V.T)


def joint_lstsq_sim(V_un, B_QY, B_SY, D, M, S_MC, rng, mode, cal_noise_I=0.0):
    """Sample joint (Y_tr, S_tr) directly from full joint covariance and solve via np.linalg.lstsq."""
    N = D.shape[0]
    if mode == "1d_p":
        Joint = np.zeros((N + 1, N + 1), dtype=float)
        Joint[:N, :N] = D
        Joint[:N, N] = B_SY[1, :]
        Joint[N, :N] = B_SY[1, :]
        Joint[N, N] = V_un[3, 3] + cal_noise_I
        Lj = np.linalg.cholesky(0.5 * (Joint + Joint.T))
        Ws = []
        for _ in range(S_MC):
            Z = rng.standard_normal((M, N + 1)) @ Lj.T
            w, _, _, _ = np.linalg.lstsq(Z[:, :N], Z[:, N], rcond=None)
            Ws.append(w)
        return Ws
    else:
        Joint = np.zeros((N + 2, N + 2), dtype=float)
        Joint[:N, :N] = D
        Joint[:N, N:] = B_SY.T
        Joint[N:, :N] = B_SY
        Joint[N:, N:] = V_un[2:4, 2:4] + cal_noise_I * np.eye(2)
        Lj = np.linalg.cholesky(0.5 * (Joint + Joint.T))
        Ws = []
        for _ in range(S_MC):
            Z = rng.standard_normal((M, N + 2)) @ Lj.T
            Wt, _, _, _ = np.linalg.lstsq(Z[:, :N], Z[:, N:], rcond=None)
            Ws.append(Wt.T)
        return Ws


def main():
    t0 = time.time()
    print("Independent clean-room audit for Batch MP1 (global Euler propagator + |eig(i Omega V)| + lstsq)")
    print("=" * 78)

    # 1. MP1-1: Vecchia z-stream crossover & exponential decay rate
    _, _, _, D0 = global_propagator_qsy(10.0, 160, omega=0.0, alpha=0.0)
    _, _, _, D1 = global_propagator_qsy(10.0, 160, omega=1.0, alpha=0.0)
    kl0_0 = kl_vecchia_direct(D0, 0)
    kl1_0 = kl_vecchia_direct(D1, 0)
    kl1_3 = kl_vecchia_direct(D1, 48)
    kl0_7 = kl_vecchia_direct(D0, 112)
    kl1_7 = kl_vecchia_direct(D1, 112)
    alpha_eff = -0.25 * float(np.log((kl1_7 / 3.0) / (kl1_3 / 7.0)))
    print(
        f"[Audit MP1-1] KL(0): w=0 {kl0_0:.4f}, w=1 {kl1_0:.4f} | "
        f"KL(7): w=0 {kl0_7:.5f}, w=1 {kl1_7:.5f} (ratio={kl1_7 / kl0_7:.4f}) | "
        f"alpha_eff={alpha_eff:.5f}"
    )

    # 2. MP1-2: 1D p-eraser M=60 (S_MC=800 independent lstsq draws)
    rng = np.random.default_rng(77701)
    V_u1, Bq1, Bs1, D_1 = global_propagator_qsy(1.0, 32, omega=0.0, alpha=0.5 * np.pi)
    I_u1 = I_qs_eig(V_u1)
    Ws_60 = joint_lstsq_sim(V_u1, Bq1, Bs1, D_1, 60, 800, rng, mode="1d_p", cal_noise_I=0.0)
    dI_60_1 = float(np.mean([I_qs_eig(fb_cov_single(V_u1, Bq1, Bs1, D_1, w, 1.0, "1d_p")) for w in Ws_60])) - I_u1
    g_scan = np.linspace(0.20, 0.50, 16)
    vals_60 = [float(np.mean([I_qs_eig(fb_cov_single(V_u1, Bq1, Bs1, D_1, w, g, "1d_p")) for w in Ws_60])) - I_u1 for g in g_scan]
    ib = int(np.argmax(vals_60))
    print(f"[Audit MP1-2] M=60: dI(g=1)={dI_60_1:+.5f}, best g={g_scan[ib]:.2f} -> dI={vals_60[ib]:+.5f} (I_un={I_u1:.5f})")

    # 3. MP1-3: 2D oscillating p-eraser M=64 heterodyne vs noiseless (S_MC=600)
    V_u2, Bq2, Bs2, D_2 = global_propagator_qsy(4.0, 32, omega=1.0, alpha=0.5 * np.pi)
    I_u2 = I_qs_eig(V_u2)
    Ws_het = joint_lstsq_sim(V_u2, Bq2, Bs2, D_2, 64, 600, rng, mode="2d", cal_noise_I=1.0)
    Ws_id = joint_lstsq_sim(V_u2, Bq2, Bs2, D_2, 64, 600, rng, mode="2d", cal_noise_I=0.0)
    dI_het_1 = float(np.mean([I_qs_eig(fb_cov_single(V_u2, Bq2, Bs2, D_2, w, 1.0, "2d")) for w in Ws_het])) - I_u2
    gs3 = np.linspace(0.30, 0.65, 15)
    v_het = [float(np.mean([I_qs_eig(fb_cov_single(V_u2, Bq2, Bs2, D_2, w, g, "2d")) for w in Ws_het])) - I_u2 for g in gs3]
    v_id = [float(np.mean([I_qs_eig(fb_cov_single(V_u2, Bq2, Bs2, D_2, w, g, "2d")) for w in Ws_id])) - I_u2 for g in gs3]
    ih, ii = int(np.argmax(v_het)), int(np.argmax(v_id))
    print(
        f"[Audit MP1-3] M=64: het dI(1)={dI_het_1:+.5f}, g_het*={gs3[ih]:.3f} (dI={v_het[ih]:+.5f}) | "
        f"g_ideal*={gs3[ii]:.3f} (dI={v_id[ii]:+.5f}) | shift={gs3[ii] - gs3[ih]:+.3f}"
    )

    # 4. MP1-4: M=36 m=20 vs m=32 (S_MC=600)
    for m_chk in (16, 20, 32):
        sl = slice(32 - m_chk, 32)
        Ws_m = joint_lstsq_sim(V_u2, Bq2[:, sl], Bs2[:, sl], D_2[sl, sl], 36, 600, rng, mode="2d", cal_noise_I=1.0)
        gs4 = np.linspace(0.02, 0.40, 20)
        vm = [float(np.mean([I_qs_eig(fb_cov_single(V_u2, Bq2[:, sl], Bs2[:, sl], D_2[sl, sl], w, g, "2d")) for w in Ws_m])) - I_u2 for g in gs4]
        im = int(np.argmax(vm))
        print(f"[Audit MP1-4] M=36, m={m_chk:2d}: best g={gs4[im]:.2f} -> dI={vm[im]:+.5f}")

    # 5. MP1-5: Multi-crawler K=8 pooling at M=20 (S_MC=3000)
    Sig = np.zeros((8, 8))
    Sig[:6, :6] = 2.0 + 0.4 * np.eye(6)
    Sig[6:, 6:] = 0.6 + 0.4 * np.eye(2)
    Sig[:6, 6:] = 1.0
    Sig[6:, :6] = 1.0
    Ls = np.linalg.cholesky(Sig)
    c = float(np.cosh(2.0 * R0))
    ones = np.ones(8)

    def I_from_dp(dp):
        return f_boson(c) + f_boson(np.sqrt(c * (c + dp))) - f_boson(np.sqrt(1.0 + c * dp))

    S_hats = []
    for _ in range(3000):
        E = rng.standard_normal((20, 8)) @ Ls.T
        S_hats.append((E.T @ E) / 20.0)
    for g in (0.0, 0.35, 0.60, 0.85, 0.90, 0.95, 1.0):
        vs, Is = [], []
        for Sh in S_hats:
            Sd = Sh.copy()
            Sd[:6, 6:] *= g
            Sd[6:, :6] *= g
            w = np.linalg.solve(Sd, ones)
            w /= np.sum(w)
            vo = float(w @ Sig @ w)
            vs.append(vo)
            Is.append(I_from_dp(vo))
        print(f"[Audit MP1-5] M=20, g={g:.2f}: mean_var={np.mean(vs):.5f}, mean_I={np.mean(Is):.5f}")

    print(f"Audit finished in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
