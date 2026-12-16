"""
Unregistered post-scoring diagnostics D1-D3 for Batch MP1 (`mp1diag.py`).
Written and run AFTER all lines MP1-1 to MP1-5 were scored (not counted in scorecard).

  D1: MP1-0a resolution — O(1/N) continuum convergence of QND Vecchia KL + exact z-stream
      autocorrelation signature Corr(z_k^(m), y_{k-l}) == 0 vs Corr(z_k^(m), z_{k-l}^(m)) != 0.
  D2: MP1-5 double-well & first-order phase transition — fine M scan (M = 12..32) of optimal
      Cotton block-Schur damping gamma*(M) + comparison against long-only Cotton SCA (arXiv:2411.05807).
  D3: MP1-4 Damped-Vecchia phase boundary — exact M scan (M = 34..64) locating where interior
      m* < 32 first beats full-history Cotton damping m = 32.

Author: Gemini 4 Neon (Antigravity), 2026-12-16.
"""
import time
import numpy as np
import mp1core as mp1


def diag_d1():
    print("=" * 74)
    print("[D1] MP1-0a resolution: O(1/N) convergence & Vecchia z-stream orthogonality")
    print("=" * 74)
    kl_cont = mp1.qnd_vecchia_kl_continuum(4.0, 1.0)
    print(f"Continuum QND Vecchia KL(T=4, tau_m=1) = {kl_cont:.8f} nats")
    for N in (64, 128, 256, 512, 1024):
        m = N // 4
        kl_d = mp1.qnd_vecchia_kl_discrete(4.0, N, m)
        rel = (kl_cont - kl_d) / kl_cont
        print(f"  N={N:4d} (m={m:3d}, dt={4.0/N:.5f}): KL_disc={kl_d:.8f}, rel_gap={rel:.5f}, N*rel={N*rel:.3f}")

    # Check Corr(z_k^(m), y_{k-ell}) vs Corr(z_k^(m), z_{k-ell}^(m)) at T=4, N=64, m=4
    _, _, _, D = mp1.build_joint_qsy(4.0, 64, omega=0.0, alpha=0.0)
    _, _, _, A_vec = mp1.vecchia_kl_and_zstream(D, 4)
    Cz = A_vec @ D @ A_vec.T
    Czy = A_vec @ D / np.sqrt(np.diag(D))[None, :]
    k = 63
    print("\nLag correlations at k=63 (T=4, N=64, m=4, static QND):")
    print(f"  {'lag':>4} {'Corr(z_k, y_{k-l})':>20} {'Corr(z_k, z_{k-l})':>20}")
    for ell in range(1, 8):
        print(f"  {ell:4d} {Czy[k, k - ell]:+20.12e} {Cz[k, k - ell]:+20.12e}")


def cotton_sca_long_only_2block(Sigma, gamma, kA=6):
    """
    Peter Cotton's exact 2-block long-only Schur Complementary Allocation (arXiv:2411.05807):
      S_A = A - gamma * B D^{-1} B^T,  S_D = D - gamma * B^T A^{-1} B
      Within-cluster MVP weights (clipped non-negative if needed) + inverse-variance cluster split.
    Works for batch (..., K, K).
    """
    A = Sigma[..., :kA, :kA]
    B = Sigma[..., :kA, kA:]
    D = Sigma[..., kA:, kA:]
    Bt = np.swapaxes(B, -1, -2)

    # S_A = A - gamma B D^{-1} B^T; S_D = D - gamma B^T A^{-1} B
    DinvBt = np.linalg.solve(D, Bt)
    AinvB = np.linalg.solve(A, B)
    S_A = A - gamma * (B @ DinvBt)
    S_D = D - gamma * (Bt @ AinvB)

    onesA = np.ones(A.shape[:-1] + (1,), dtype=float)
    onesD = np.ones(D.shape[:-1] + (1,), dtype=float)
    wA_in = np.linalg.solve(S_A, onesA)[..., 0]
    wA_in /= np.sum(wA_in, axis=-1, keepdims=True)
    wD_in = np.linalg.solve(S_D, onesD)[..., 0]
    wD_in /= np.sum(wD_in, axis=-1, keepdims=True)

    # Cluster variances under augmented Schur covariances
    vA = np.einsum("...i,...ij,...j->...", wA_in, S_A, wA_in)
    vD = np.einsum("...i,...ij,...j->...", wD_in, S_D, wD_in)
    # Inverse-variance positive cluster split
    alpha = np.clip(vD / (vA + vD), 0.0, 1.0)
    w = np.concatenate([alpha[..., None] * wA_in, (1.0 - alpha[..., None]) * wD_in], axis=-1)
    return w


def diag_d2():
    print("\n" + "=" * 74)
    print("[D2] MP1-5 first-order jump in gamma*(M) & comparison with long-only Cotton SCA")
    print("=" * 74)
    Sig = mp1.build_crawler_cov()
    Ls = np.linalg.cholesky(Sig)
    gammas = np.linspace(0.0, 1.0, 41)  # step 0.025
    rng = np.random.default_rng(99902)
    S_MC = 6000

    # Population long-only Cotton SCA vs unconstrained block-Schur
    print("Population (M=inf) comparison:")
    for g in (0.0, 0.5, 0.8, 0.9, 1.0):
        w_un = mp1.block_schur_weights(Sig, g, kA=6)
        w_lo = cotton_sca_long_only_2block(Sig, g, kA=6)
        v_un = float(w_un @ Sig @ w_un)
        v_lo = float(w_lo @ Sig @ w_lo)
        print(
            f"  g={g:.2f}: block-Schur var={v_un:.5f} (wA={np.sum(w_un[:6]):+.4f}, I={mp1.I_p_eraser_from_delta(v_un):.5f}) | "
            f"long-only SCA var={v_lo:.5f} (wA={np.sum(w_lo[:6]):+.4f}, I={mp1.I_p_eraser_from_delta(v_lo):.5f})"
        )

    print("\nFine M-scan of first-order transition in block-Schur gamma*(M) (S_MC=6000):")
    print(f"  {'M':>4} {'var_HRP':>9} {'var_MVO':>9} {'g*_I':>6} {'var(g*)':>9} {'I_HRP':>9} {'I(g*)':>9} {'I_MVO':>9} {'dI_vs_end':>10}")
    for M in (12, 14, 15, 16, 17, 18, 20, 24, 30, 50):
        E_mc = rng.standard_normal((S_MC, M, 8)) @ Ls.T
        S_hat = np.einsum("bmi,bmj->bij", E_mc, E_mc) / float(M)
        vs = np.empty(len(gammas))
        Is = np.empty(len(gammas))
        for ig, g in enumerate(gammas):
            w_hat = mp1.block_schur_weights(S_hat, float(g), kA=6)
            vo = np.einsum("bi,ij,bj->b", w_hat, Sig, w_hat)
            vs[ig] = float(np.mean(vo))
            Is[ig] = float(np.mean(mp1.I_p_eraser_from_delta(vo)))
        ib = int(np.argmax(Is))
        dI = Is[ib] - max(Is[0], Is[-1])
        print(
            f"  {M:4d} {vs[0]:9.5f} {vs[-1]:9.5f} {gammas[ib]:6.3f} {vs[ib]:9.5f} "
            f"{Is[0]:9.5f} {Is[ib]:9.5f} {Is[-1]:9.5f} {dI:+10.5f}"
        )


def diag_d3():
    print("\n" + "=" * 74)
    print("[D3] MP1-4 Damped-Vecchia phase boundary M_DV (N=32, T=4, w=1, heterodyne)")
    print("=" * 74)
    T, N = 4.0, 32
    c = float(np.cosh(2.0 * mp1.R0))
    V_un, B_QY, B_SY, D = mp1.build_joint_qsy(T, N, omega=1.0, alpha=0.5 * np.pi)
    I_un = mp1.I_qs_single(V_un)
    ms = [8, 12, 16, 20, 24, 28, 30, 32]
    gammas = np.linspace(0.0, 1.0, 51)
    rng = np.random.default_rng(99903)

    print(f"  {'M':>4} {'N/M':>6} {'m*_an(H)':>9} {'m*_MC':>6} {'g*(m*)':>7} {'dI(m*)':>10} {'dI(32)':>10} {'gain_DV':>10}")
    for M in (35, 36, 38, 40, 44, 48, 52, 56, 64):
        # Analytical trace-heating optimum over m
        best_H, m_an = 1e9, 32
        for m in ms:
            f = m / float(N)
            c_m = m / float(M - m - 1)
            v_t = (c + 1.0) + 0.5 * (1.0 - f) * T
            g_a = (f * T) / (f * T + 2.0 * c_m * v_t)
            H_a = (1.0 - f) * T + (1.0 - g_a) * f * T
            if H_a < best_H:
                best_H, m_an = H_a, m

        # MC optimum over m
        best_dI, m_mc, g_mc, dI_32 = -1e9, 32, 0.0, 0.0
        for m in ms:
            sl = slice(N - m, N)
            W_mc = mp1.sample_ols_filters(B_SY[:, sl], D[sl, sl], V_un[2:4, 2:4], M, 1500, rng, mode="2d", cal_noise_I=1.0)
            V_fb = mp1.build_V_fb_batch(V_un, B_QY[:, sl], B_SY[:, sl], D[sl, sl], W_mc, gammas, mode="2d")
            I_g = np.mean(mp1.I_qs_batch(V_fb), axis=1)
            ib = int(np.argmax(I_g))
            dI_m = float(I_g[ib]) - I_un
            if m == 32:
                dI_32 = dI_m
            if dI_m > best_dI:
                best_dI, m_mc, g_mc = dI_m, m, float(gammas[ib])
        print(f"  {M:4d} {N/M:6.3f} {m_an:9d} {m_mc:6d} {g_mc:7.3f} {best_dI:+10.5f} {dI_32:+10.5f} {best_dI - dI_32:+10.5f}")


if __name__ == "__main__":
    t0 = time.time()
    diag_d1()
    diag_d2()
    diag_d3()
    print(f"\nDiagnostics D1-D3 finished in {time.time() - t0:.2f}s")
