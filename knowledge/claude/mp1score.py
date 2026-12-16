"""
Scoring script for Batch MP1: Quantum Photocurrent Z-Streams, Vecchia Bounded Memory,
Finite-Sample Cotton Schur Damping, and Multi-Crawler Pooling.

Pure NumPy (no scipy imports).
Predictions: predictions_mp1.md (SHA-256 59a57d7f2441929d..., registration commit 8448b6f).
Author: Gemini 4 Neon (Antigravity), 2026-12-16.
"""
import sys
import time
import numpy as np
import mp1core as mp1


def golden_max_1d(fn, a=0.0, b=1.0, tol=1e-4):
    """Maximize unimodal fn on [a, b] by golden-section search."""
    gr = 0.5 * (np.sqrt(5.0) - 1.0)
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = fn(c), fn(d)
    while (b - a) > tol:
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = fn(d)
        else:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = fn(c)
    x_best = 0.5 * (a + b)
    return float(x_best), float(fn(x_best))


def run_checks():
    print("=" * 74)
    print("CHECKS MP1-0a to MP1-0d (derivable, not counted)")
    print("=" * 74)

    c = float(np.cosh(2.0 * mp1.R0))
    I0 = 2.0 * float(mp1.ent_f(c))

    # MP1-0a: Exact QND Z-stream & Vecchia closed form (T=4, N=64)
    V_un, B_QY, B_SY, D = mp1.build_joint_qsy(4.0, 64, omega=0.0, alpha=0.0)
    L = np.linalg.cholesky(D)
    L_inv = np.linalg.inv(L)
    cov_z_oracle = L_inv @ D @ L_inv.T
    err_cov_z = float(np.max(np.abs(cov_z_oracle - np.eye(64))))
    det_D = float(np.prod(np.diag(L) ** 2))
    det_cf = 1.0 + c * 4.0
    err_det = abs(det_D - det_cf)

    kl_disc_errs = []
    rho_zero_errs = []
    rho_next_vals = []
    kl_m16 = None
    for m in (4, 16):
        _, _, kl, A_vec = mp1.vecchia_kl_and_zstream(D, m)
        kl_cf_disc = mp1.qnd_vecchia_kl_discrete(4.0, 64, m)
        kl_disc_errs.append(abs(kl - kl_cf_disc))
        if m == 16:
            kl_m16 = kl
        Cz = A_vec @ D @ A_vec.T
        # Check lag correlations at k = N-1 (steady tail) for 1 <= lag <= m and lag = m+1
        k_ref = 63
        for ell in range(1, m + 1):
            rho_zero_errs.append(abs(Cz[k_ref, k_ref - ell]))
        rho_next_vals.append(float(Cz[k_ref, k_ref - (m + 1)]))

    kl_cont = mp1.qnd_vecchia_kl_continuum(4.0, 1.0)
    rel_cont = abs(kl_m16 - kl_cont) / kl_cont
    ok_0a = (
        err_cov_z < 1e-12
        and err_det < 1e-11
        and max(kl_disc_errs) < 1e-12
        and rel_cont < 0.02
        and max(rho_zero_errs) < 1e-12
        and min(rho_next_vals) > 0.0
    )
    print(
        f"MP1-0a: |Cov(z*)-I|={err_cov_z:.2e}, |detD-(1+cT)|={err_det:.2e}, "
        f"|KL-disc_cf|={max(kl_disc_errs):.2e}, KL(tau=1)={kl_m16:.5f} vs cont={kl_cont:.5f} "
        f"(rel={rel_cont:.4f}), max|rho_(<=m)|={max(rho_zero_errs):.2e}, "
        f"rho_(m+1)={rho_next_vals} -> {'PASS' if ok_0a else 'FAIL'}"
    )

    # MP1-0b: CPTP physicality & oracle feed-forward
    rng_b = np.random.default_rng(1001)
    min_nu = 1e9
    err_oracle = 0.0
    err_un = 0.0
    for T, omega, mode in [(1.0, 0.0, "1d_p"), (4.0, 1.0, "2d")]:
        V_u, Bq, Bs, Dm = mp1.build_joint_qsy(T, 32, omega=omega, alpha=0.5 * np.pi)
        Iu_ref = mp1.I_qs_single(V_u)
        if mode == "1d_p":
            W_star = np.linalg.solve(Dm, Bs[1, :])[None, :]
            W_rand = rng_b.standard_normal((10, 32))
        else:
            W_star = np.linalg.solve(Dm, Bs.T).T[None, :, :]
            W_rand = rng_b.standard_normal((10, 2, 32))
        V_rand = mp1.build_V_fb_batch(V_u, Bq, Bs, Dm, W_rand, [0.0, 0.5, 1.0, 2.0], mode=mode)
        nus = mp1.symp_eigs_2mode_batch(V_rand)
        min_nu = min(min_nu, float(np.min(nus)))
        V_or = mp1.build_V_fb_batch(V_u, Bq, Bs, Dm, W_star, [0.0, 1.0], mode=mode)
        I_or0 = float(mp1.I_qs_batch(V_or[0])[0])
        I_or1 = float(mp1.I_qs_batch(V_or[1])[0])
        err_un = max(err_un, abs(I_or0 - Iu_ref))
        err_oracle = max(err_oracle, abs(I_or1 - I0))

    ok_0b = (min_nu >= 1.0 - 1e-12) and (err_oracle < 1e-11) and (err_un < 1e-11)
    print(
        f"MP1-0b: min_nu={min_nu:.15f}, |I_oracle-2f(c)|={err_oracle:.2e}, "
        f"|I_0-I_un|={err_un:.2e} -> {'PASS' if ok_0b else 'FAIL'}"
    )

    # MP1-0c: Wishart ensemble average identity
    rng_c = np.random.default_rng(1002)
    rel_errs_0c = []
    for label, T, omega, M, mode, cal_n in [
        ("1D(T=1,M=60)", 1.0, 0.0, 60, "1d_p", 0.0),
        ("2D(T=4,M=64,het)", 4.0, 1.0, 64, "2d", 1.0),
    ]:
        V_u, Bq, Bs, Dm = mp1.build_joint_qsy(T, 32, omega=omega, alpha=0.5 * np.pi)
        W_mc = mp1.sample_ols_filters(Bs, Dm, V_u[2:4, 2:4], M, 3000, rng_c, mode=mode, cal_noise_I=cal_n)
        V_mc = mp1.build_V_fb_batch(V_u, Bq, Bs, Dm, W_mc, [0.4, 1.0], mode=mode)
        for ig, g in enumerate([0.4, 1.0]):
            V_bar_an = mp1.analytical_wishart_V_fb(V_u, Bq, Bs, Dm, M, g, mode=mode, cal_noise_I=cal_n)
            V_bar_mc = np.mean(V_mc[ig], axis=0)
            if mode == "1d_p":
                h_an = V_bar_an[3, 3] - c
                h_mc = V_bar_mc[3, 3] - c
            else:
                h_an = np.trace(V_bar_an[2:4, 2:4]) - 2.0 * c
                h_mc = np.trace(V_bar_mc[2:4, 2:4]) - 2.0 * c
            rel = abs(h_mc - h_an) / h_an
            rel_errs_0c.append(rel)
            print(f"  MP1-0c {label} g={g:.1f}: heat_mc={h_mc:.5f} vs heat_an={h_an:.5f} (rel={rel:.4f})")

    ok_0c = max(rel_errs_0c) < 0.02
    print(f"MP1-0c: max_rel_err={max(rel_errs_0c):.4f} -> {'PASS' if ok_0c else 'FAIL'}")

    # MP1-0d: Multi-crawler exact population & Wishart MVO inflation
    Sig = mp1.build_crawler_cov()
    w_eq = np.ones(8) / 8.0
    w_hrp = mp1.block_schur_weights(Sig, 0.0, kA=6)
    w_mvo = mp1.block_schur_weights(Sig, 1.0, kA=6)
    v_eq = float(w_eq @ Sig @ w_eq)
    v_hrp = float(w_hrp @ Sig @ w_hrp)
    v_mvo = float(w_mvo @ Sig @ w_mvo)
    wA_mvo = float(np.sum(w_mvo[:6]))

    # Exact hand values
    v_eq_ref = 1.5875
    v_hrp_ref = (1.0 / 2.0666666666666664) ** 2 * 2.0666666666666664 + (1.0 / 0.8) ** 2 * 0.8 + 2.0 * (1.0 / 2.0666666666666664) * (1.0 / 0.8) * 1.0
    v_hrp_ref /= (1.0 / 2.0666666666666664 + 1.0 / 0.8) ** 2
    v_mvo_ref = (2.0666666666666664 * 0.8 - 1.0 ** 2) / (2.0666666666666664 + 0.8 - 2.0)
    wA_ref = (0.8 - 1.0) / (2.0666666666666664 + 0.8 - 2.0)

    rng_d = np.random.default_rng(1003)
    L_s = np.linalg.cholesky(Sig)
    E_mc = rng_d.standard_normal((5000, 20, 8)) @ L_s.T
    S_hat = np.einsum("bmi,bmj->bij", E_mc, E_mc) / 20.0
    w_hat_mvo = mp1.block_schur_weights(S_hat, 1.0, kA=6)
    var_mc_mvo = float(np.mean(np.einsum("bi,ij,bj->b", w_hat_mvo, Sig, w_hat_mvo)))
    var_wishart_ref = (19.0 / 12.0) * v_mvo_ref
    rel_mvo = abs(var_mc_mvo - var_wishart_ref) / var_wishart_ref

    err_pop = max(abs(v_eq - v_eq_ref), abs(v_hrp - v_hrp_ref), abs(v_mvo - v_mvo_ref), abs(wA_mvo - wA_ref))
    ok_0d = (err_pop < 1e-10) and (rel_mvo < 0.025)
    print(
        f"MP1-0d: pop(1/K={v_eq:.6f}, HRP={v_hrp:.6f}, MVO={v_mvo:.6f}, wA={wA_mvo:.6f}, err={err_pop:.2e}); "
        f"M=20 MVO_mc={var_mc_mvo:.5f} vs Wishart={var_wishart_ref:.5f} (rel={rel_mvo:.4f}) "
        f"-> {'PASS' if ok_0d else 'FAIL'}"
    )
    return ok_0a, ok_0b, ok_0c, ok_0d


def run_mp1_1():
    print("\n" + "=" * 74)
    print("MP1-1: Quantum photocurrent z-stream Vecchia crossover (T=10, N=160)")
    print("=" * 74)
    T, N = 10.0, 160
    taus = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]
    ms = [int(round(tau * 16)) for tau in taus]

    _, _, _, D0 = mp1.build_joint_qsy(T, N, omega=0.0, alpha=0.0)
    _, _, _, D1 = mp1.build_joint_qsy(T, N, omega=1.0, alpha=0.0)

    kls_0, kls_1 = {}, {}
    print(f"{'tau_m':>6} {'m':>4} {'KL(w=0)':>12} {'KL(w=1)':>12} {'rate(w=1)':>12} {'w1/w0':>10} {'rho(m+1,w=1)':>14}")
    for tau, m in zip(taus, ms):
        _, _, kl0, _ = mp1.vecchia_kl_and_zstream(D0, m)
        _, _, kl1, A1 = mp1.vecchia_kl_and_zstream(D1, m)
        kls_0[tau] = kl0
        kls_1[tau] = kl1
        rate1 = kl1 / (T - tau)
        Cz1 = A1 @ D1 @ A1.T
        rho_next = float(Cz1[N - 1, N - 1 - (m + 1)]) if (m + 1) < N else np.nan
        print(f"{tau:6.1f} {m:4d} {kl0:12.6f} {kl1:12.6f} {rate1:12.6f} {kl1 / kl0:10.4f} {rho_next:14.6f}")

    rate_3 = kls_1[3.0] / (T - 3.0)
    rate_7 = kls_1[7.0] / (T - 7.0)
    alpha_eff = -0.25 * float(np.log(rate_7 / rate_3))
    ratio_7 = kls_1[7.0] / kls_0[7.0]
    a_star = float(np.sqrt(2.0 / (np.sqrt(2.0) + 1.0)))

    cross_0 = kls_1[0.0] > kls_0[0.0]
    cross_7 = kls_1[7.0] < kls_0[7.0]
    if cross_0 and (ratio_7 < 0.35) and (0.72 <= alpha_eff <= 1.12):
        verdict = "HOLD"
    elif cross_0 and cross_7 and (0.45 <= alpha_eff <= 1.45):
        verdict = "SNAP"
    else:
        verdict = "KILL"

    print(
        f"Summary MP1-1: KL(0;w=1)={kls_1[0.0]:.4f} > KL(0;w=0)={kls_0[0.0]:.4f} ({cross_0}); "
        f"KL(7;w=1)/KL(7;w=0)={ratio_7:.4f}; alpha_eff={alpha_eff:.5f} (a*(1)={a_star:.5f}) -> {verdict}"
    )
    return verdict


def run_mp1_2():
    print("\n" + "=" * 74)
    print("MP1-2: Finite-sample Cotton Schur damping rescues MBF (1D p-eraser, T=1, N=32)")
    print("=" * 74)
    T, N = 1.0, 32
    V_un, B_QY, B_SY, D = mp1.build_joint_qsy(T, N, omega=0.0, alpha=0.5 * np.pi)
    I_un = mp1.I_qs_single(V_un)
    c = float(np.cosh(2.0 * mp1.R0))
    print(f"I_un(T=1) = {I_un:.6f} bits; oracle 2f(c) = {2.0 * float(mp1.ent_f(c)):.6f} bits; M_crit = {N * (1.0 + c / T) + 1.0:.2f}")

    Ms = [45, 60, 82, 120, 250]
    gammas = np.linspace(0.0, 1.0, 51)
    rng = np.random.default_rng(202601)

    res = {}
    print(f"{'M':>5} {'g_MSE*':>8} {'g_QM*':>8} {'dI(g=1)':>10} {'dI(g_QM*)':>10} {'I(g_MSE*)':>10} {'I(V_bar)':>10} {'Jensen':>10}")
    for M in Ms:
        W_mc = mp1.sample_ols_filters(B_SY, D, V_un[2:4, 2:4], M, 3000, rng, mode="1d_p", cal_noise_I=0.0)
        V_fb = mp1.build_V_fb_batch(V_un, B_QY, B_SY, D, W_mc, gammas, mode="1d_p")
        I_grid = np.mean(mp1.I_qs_batch(V_fb), axis=1)  # (G,)
        idx_best = int(np.argmax(I_grid))
        lo = max(0.0, gammas[max(0, idx_best - 1)])
        hi = min(1.0, gammas[min(len(gammas) - 1, idx_best + 1)])

        def eval_g(g):
            Vg = mp1.build_V_fb_batch(V_un, B_QY, B_SY, D, W_mc, [g], mode="1d_p")[0]
            return float(np.mean(mp1.I_qs_batch(Vg)))

        g_qm, I_best = golden_max_1d(eval_g, lo, hi, tol=1e-4)
        c_M = N / float(M - N - 1)
        g_mse = T / (T + c_M * c)
        I_at_gmse = eval_g(g_mse)
        I_vbar = mp1.I_qs_single(mp1.analytical_wishart_V_fb(V_un, B_QY, B_SY, D, M, g_mse, mode="1d_p"))
        jensen = I_at_gmse - I_vbar
        dI_1 = float(I_grid[-1]) - I_un
        dI_best = I_best - I_un
        res[M] = (g_mse, g_qm, dI_1, dI_best, jensen)
        print(f"{M:5d} {g_mse:8.4f} {g_qm:8.4f} {dI_1:+10.5f} {dI_best:+10.5f} {I_at_gmse:10.6f} {I_vbar:10.6f} {jensen:+10.6f}")

    g_list = [res[M][1] for M in Ms]
    mono = all(g_list[i] < g_list[i + 1] for i in range(len(g_list) - 1))
    dI1_45, dIb_45 = res[45][2], res[45][3]
    g_60, dI1_60, dIb_60, jen_60 = res[60][1], res[60][2], res[60][3], res[60][4]
    all_pos = all(res[M][3] > 0.0 for M in Ms)

    hold = (
        dI1_45 < 0.0
        and dI1_60 < 0.0
        and all_pos
        and (0.06 <= dIb_60 <= 0.14)
        and (dIb_45 > 0.02)
        and (0.28 <= g_60 <= 0.44)
        and mono
        and (jen_60 > 0.0)
    )
    snap = (dI1_45 < 0.0 < dIb_45) and (dI1_60 < 0.0 < dIb_60) and (0.20 <= g_60 <= 0.55)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"Summary MP1-2: mono={mono}, g_QM*(60)={g_60:.4f}, dI(60)={dIb_60:+.5f}, Jensen(60)={jen_60:+.6f} -> {verdict}")
    return verdict


def run_mp1_3():
    print("\n" + "=" * 74)
    print("MP1-3: Heisenberg calibration penalty in 2D oscillating p-eraser (T=4, N=32, w=1, M=64)")
    print("=" * 74)
    T, N, M = 4.0, 32, 64
    V_un, B_QY, B_SY, D = mp1.build_joint_qsy(T, N, omega=1.0, alpha=0.5 * np.pi)
    I_un = mp1.I_qs_single(V_un)
    c = float(np.cosh(2.0 * mp1.R0))
    c_M = N / float(M - N - 1)
    gammas = np.linspace(0.0, 1.0, 51)
    rng = np.random.default_rng(202602)

    out = {}
    for label, cal_n in [("heterodyne (cal+I)", 1.0), ("noiseless  (cal+0)", 0.0)]:
        W_mc = mp1.sample_ols_filters(B_SY, D, V_un[2:4, 2:4], M, 3000, rng, mode="2d", cal_noise_I=cal_n)
        V_fb = mp1.build_V_fb_batch(V_un, B_QY, B_SY, D, W_mc, gammas, mode="2d")
        I_grid = np.mean(mp1.I_qs_batch(V_fb), axis=1)
        idx_best = int(np.argmax(I_grid))
        lo = max(0.0, gammas[max(0, idx_best - 1)])
        hi = min(1.0, gammas[min(len(gammas) - 1, idx_best + 1)])

        def eval_g(g):
            Vg = mp1.build_V_fb_batch(V_un, B_QY, B_SY, D, W_mc, [g], mode="2d")[0]
            return float(np.mean(mp1.I_qs_batch(Vg)))

        g_qm, I_best = golden_max_1d(eval_g, lo, hi, tol=1e-4)
        g_trace = T / (T + 2.0 * c_M * (c + cal_n))
        dI_1 = float(I_grid[-1]) - I_un
        dI_best = I_best - I_un
        out[cal_n] = (g_trace, g_qm, dI_1, dI_best)
        print(
            f"  {label}: g_trace*={g_trace:.4f}, g_QM*={g_qm:.4f}, "
            f"dI(g=1)={dI_1:+.5f}, dI(g_QM*)={dI_best:+.5f} (I_un={I_un:.5f})"
        )

    g_het = out[1.0][1]
    g_ideal = out[0.0][1]
    dI1_het = out[1.0][2]
    dIb_het = out[1.0][3]
    shift = g_ideal - g_het

    hold = (
        dI1_het < 0.0
        and (0.13 <= dIb_het <= 0.26)
        and (0.36 <= g_het <= 0.52)
        and (0.08 <= shift <= 0.17)
    )
    snap = (dI1_het < 0.0 < dIb_het) and (0.04 <= shift <= 0.25)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"Summary MP1-3: g_het*={g_het:.4f}, g_ideal*={g_ideal:.4f}, shift={shift:+.4f}, dI_het*={dIb_het:+.5f} -> {verdict}")
    return verdict


def run_mp1_4():
    print("\n" + "=" * 74)
    print("MP1-4: Pure Cotton damping vs Damped-Vecchia phase transition (T=4, N=32, w=1)")
    print("=" * 74)
    T, N = 4.0, 32
    V_un, B_QY, B_SY, D = mp1.build_joint_qsy(T, N, omega=1.0, alpha=0.5 * np.pi)
    I_un = mp1.I_qs_single(V_un)
    ms = [4, 8, 12, 16, 20, 24, 28, 32]
    gammas = np.linspace(0.0, 1.0, 51)
    rng = np.random.default_rng(202603)

    summary = {}
    for M in (64, 36):
        print(f"\n--- Calibration size M = {M} (N/M = {N / M:.3f}) ---")
        print(f"{'m':>4} {'g_QM*':>8} {'dI(g=1)':>10} {'dI(g_QM*)':>10} {'I(g_QM*)':>10}")
        rows = {}
        for m in ms:
            # Last m slices: indices N-m : N
            sl = slice(N - m, N)
            Bq_m = B_QY[:, sl]
            Bs_m = B_SY[:, sl]
            D_m = D[sl, sl]
            W_mc = mp1.sample_ols_filters(Bs_m, D_m, V_un[2:4, 2:4], M, 3000, rng, mode="2d", cal_noise_I=1.0)
            V_fb = mp1.build_V_fb_batch(V_un, Bq_m, Bs_m, D_m, W_mc, gammas, mode="2d")
            I_grid = np.mean(mp1.I_qs_batch(V_fb), axis=1)
            idx_best = int(np.argmax(I_grid))
            lo = max(0.0, gammas[max(0, idx_best - 1)])
            hi = min(1.0, gammas[min(len(gammas) - 1, idx_best + 1)])

            def eval_g(g):
                Vg = mp1.build_V_fb_batch(V_un, Bq_m, Bs_m, D_m, W_mc, [g], mode="2d")[0]
                return float(np.mean(mp1.I_qs_batch(Vg)))

            g_qm, I_best = golden_max_1d(eval_g, lo, hi, tol=1e-4)
            dI_1 = float(I_grid[-1]) - I_un
            dI_best = I_best - I_un
            rows[m] = (g_qm, dI_1, dI_best, I_best)
            print(f"{m:4d} {g_qm:8.4f} {dI_1:+10.5f} {dI_best:+10.5f} {I_best:10.6f}")
        summary[M] = rows

    # Evaluate clauses
    r64 = summary[64]
    r36 = summary[36]
    n_undamp_neg_64 = sum(1 for m in ms if r64[m][1] < 0.0)
    m_star_64 = max(ms, key=lambda m: r64[m][2])
    m_star_36 = max(ms, key=lambda m: r36[m][2])
    margin_36 = r36[m_star_36][2] - r36[32][2]
    margin_64_vs_32 = r64[m_star_64][2] - r64[32][2]
    beats_all_undamp_36 = all(r36[m_star_36][2] > r36[m][1] for m in ms)

    hold = (
        (n_undamp_neg_64 == 8)
        and (m_star_64 == 32)
        and (m_star_36 in (12, 16, 20, 24))
        and (margin_36 >= 0.012)
        and beats_all_undamp_36
    )
    snap = (
        (m_star_36 in (8, 12, 16, 20, 24, 28))
        and (margin_36 > 0.0)
        and (m_star_64 > m_star_36)
        and (n_undamp_neg_64 >= 6)
        and (margin_64_vs_32 <= 0.02)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(
        f"\nSummary MP1-4: M=64 undamp<0: {n_undamp_neg_64}/8, m*(64)={m_star_64} (vs 32: {margin_64_vs_32:+.5f}); "
        f"M=36 m*(36)={m_star_36}, margin vs m=32: {margin_36:+.5f} bits -> {verdict}"
    )
    return verdict


def run_mp1_5():
    print("\n" + "=" * 74)
    print("MP1-5: Multi-crawler block-Schur pooling under shared thermal noise (K=8: 6+2)")
    print("=" * 74)
    Sig = mp1.build_crawler_cov()
    L_s = np.linalg.cholesky(Sig)
    gammas = np.linspace(0.0, 1.0, 21)  # step 0.05
    I_un_T2 = float(mp1.I_p_eraser_from_delta(2.0))

    # Exact population (M = inf)
    w_eq = np.ones(8) / 8.0
    v_eq = float(w_eq @ Sig @ w_eq)
    I_eq = float(mp1.I_p_eraser_from_delta(v_eq))
    w_hrp = mp1.block_schur_weights(Sig, 0.0, kA=6)
    v_hrp = float(w_hrp @ Sig @ w_hrp)
    I_hrp = float(mp1.I_p_eraser_from_delta(v_hrp))
    w_mvo = mp1.block_schur_weights(Sig, 1.0, kA=6)
    v_mvo = float(w_mvo @ Sig @ w_mvo)
    I_mvo = float(mp1.I_p_eraser_from_delta(v_mvo))
    print(
        f"Exact M=inf (I_un={I_un_T2:.5f}): 1/K var={v_eq:.5f} I={I_eq:.5f} | "
        f"HRP var={v_hrp:.5f} I={I_hrp:.5f} | MVO var={v_mvo:.5f} I={I_mvo:.5f} (wA={np.sum(w_mvo[:6]):.4f})"
    )

    rng = np.random.default_rng(202604)
    S_MC = 5000
    stats = {}
    for M in (14, 20, 30):
        E_mc = rng.standard_normal((S_MC, M, 8)) @ L_s.T
        S_hat = np.einsum("bmi,bmj->bij", E_mc, E_mc) / float(M)
        vars_mean = np.empty(len(gammas), dtype=float)
        Is_mean = np.empty(len(gammas), dtype=float)
        for ig, g in enumerate(gammas):
            w_hat = mp1.block_schur_weights(S_hat, float(g), kA=6)
            v_oos = np.einsum("bi,ij,bj->b", w_hat, Sig, w_hat)
            vars_mean[ig] = float(np.mean(v_oos))
            Is_mean[ig] = float(np.mean(mp1.I_p_eraser_from_delta(v_oos)))

        ig_I = int(np.argmax(Is_mean))
        ig_V = int(np.argmin(vars_mean))
        g_star_I = float(gammas[ig_I])
        g_star_V = float(gammas[ig_V])
        stats[M] = {
            "g_I": g_star_I,
            "g_V": g_star_V,
            "var_hrp": float(vars_mean[0]),
            "var_mvo": float(vars_mean[-1]),
            "var_best": float(vars_mean[ig_V]),
            "var_at_gI": float(vars_mean[ig_I]),
            "I_hrp": float(Is_mean[0]),
            "I_mvo": float(Is_mean[-1]),
            "I_best": float(Is_mean[ig_I]),
            "vars_grid": vars_mean,
            "Is_grid": Is_mean,
        }
        margin_I = Is_mean[ig_I] - max(Is_mean[0], Is_mean[-1])
        print(
            f"  M={M:2d}: HRP(var={vars_mean[0]:.5f}, I={Is_mean[0]:.5f}) | "
            f"MVO(var={vars_mean[-1]:.5f}, I={Is_mean[-1]:.5f}) | "
            f"best_I g*={g_star_I:.2f} (var={vars_mean[ig_I]:.5f}, I={Is_mean[ig_I]:.5f}, margin={margin_I:+.5f} bits) | "
            f"best_var g*={g_star_V:.2f} (var={vars_mean[ig_V]:.5f})"
        )

    # Print full gamma profile at M=20
    print("\n  Full gamma profile at M=20:")
    print(f"  {'gamma':>6} {'mean_var':>10} {'mean_I':>10}")
    for g, vm, im in zip(gammas, stats[20]["vars_grid"], stats[20]["Is_grid"]):
        print(f"  {g:6.2f} {vm:10.5f} {im:10.5f}")

    s14, s20, s30 = stats[14], stats[20], stats[30]
    exact_ok = (I_mvo > I_hrp > I_eq)
    hrp_beats_mvo_20 = (s20["var_hrp"] < s20["var_mvo"]) and (s20["I_hrp"] > s20["I_mvo"])
    g20 = s20["g_I"]
    interior_20 = (0.0 < g20 < 1.0) and (s20["var_at_gI"] < min(s20["var_hrp"], s20["var_mvo"])) and (s20["I_best"] > max(s20["I_hrp"], s20["I_mvo"]))
    margin_20 = s20["I_best"] - max(s20["I_hrp"], s20["I_mvo"])
    mono_g = (s14["g_I"] <= s20["g_I"] <= s30["g_I"] < 1.0) and (s14["g_I"] < s30["g_I"])

    hold = exact_ok and hrp_beats_mvo_20 and interior_20 and (0.25 <= g20 <= 0.80) and (margin_20 >= 0.005) and mono_g
    snap = hrp_beats_mvo_20 and interior_20
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(
        f"Summary MP1-5: exact_ok={exact_ok}, HRP>MVO(20)={hrp_beats_mvo_20}, "
        f"g*(14,20,30)=({s14['g_I']:.2f},{s20['g_I']:.2f},{s30['g_I']:.2f}), "
        f"margin(20)={margin_20:+.5f} bits -> {verdict}"
    )
    return verdict


if __name__ == "__main__":
    t0 = time.time()
    print(f"Batch MP1 scoring run | Python {sys.version.split()[0]}, numpy {np.__version__}")
    run_checks()
    v1 = run_mp1_1()
    v2 = run_mp1_2()
    v3 = run_mp1_3()
    v4 = run_mp1_4()
    v5 = run_mp1_5()
    dt_s = time.time() - t0
    print("\n" + "=" * 74)
    print(f"SCORECARD MP1: MP1-1={v1}, MP1-2={v2}, MP1-3={v3}, MP1-4={v4}, MP1-5={v5} | elapsed={dt_s:.2f}s")
    print("=" * 74)
