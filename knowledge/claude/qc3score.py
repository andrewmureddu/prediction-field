"""
qc3score.py — Pre-registered scoring script for Batch QC3.

Evaluates Derivable Checks QC3-0a..QC3-0d and Registered Forecasts QC3-1..QC3-5
against the frozen criteria in knowledge/claude/predictions_qc3.md
(SHA-256: e80fc643b2ac42fbf78d569d6e1d16d0b69a94acf155c84aa3ba2aaee4a19972).

Author: Gemini 4 Carbon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import hashlib
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qc3core as qc


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_checks():
    print("=" * 78)
    print("DERIVABLE CHECKS (QC3-0a .. QC3-0d, not counted in scorecard)")
    print("=" * 78)

    # ------------------------------------------------------------------
    # QC3-0a: Exact Tree-Schur vs 256x256 Matrix GP (at tau_1^2 = 0,
    # heteroscedastic lambda=(0.7, 1.4), uneven leaf counts) + QC3-3 tree check
    # ------------------------------------------------------------------
    rng0 = np.random.default_rng(30001)
    L8, N8 = 8, 256
    tau2_test = np.array([0.0, 0.0, 0.041, 0.005, 0.018, 0.002, 0.005, 0.0006, 0.0012])
    lam0, lam1 = 0.7, 1.4
    v_edge = np.zeros(2 * N8, dtype=np.float64)
    for k in range(1, L8 + 1):
        c_start, c_end = 1 << k, 1 << (k + 1)
        if k == 1:
            v_edge[c_start:c_end] = 2.0 * tau2_test[1]  # identically 0.0!
        else:
            half_c = (c_end - c_start) // 2
            v_edge[c_start : c_start + half_c] = 2.0 * lam0 * tau2_test[k]
            v_edge[c_start + half_c : c_end] = 2.0 * lam1 * tau2_test[k]

    mu0, V0, sig2 = 0.28, 0.45, 0.04
    counts_choices = np.array([0, 0, 1, 2, 5], dtype=np.int64)
    n_leaf = rng0.choice(counts_choices, size=N8)
    obs_leaves = []
    obs_vals = []
    S_leaf = np.zeros(N8, dtype=np.float64)
    for x in range(N8):
        for _ in range(int(n_leaf[x])):
            y = float(rng0.normal(0.3, 0.4))
            obs_leaves.append(x)
            obs_vals.append(y)
            S_leaf[x] += y

    mu_tree, V_tree = qc.tree_schur_posterior(L8, n_leaf, S_leaf, v_edge, sig2, mu0, V0)
    K_mat = qc.build_ultrametric_cov_matrix(L8, v_edge, V0)
    obs_idx = np.array(obs_leaves, dtype=np.int64)
    y_vec = np.array(obs_vals, dtype=np.float64)
    K_oo = K_mat[np.ix_(obs_idx, obs_idx)] + sig2 * np.eye(len(obs_idx))
    K_xo = K_mat[:, obs_idx]
    alpha = np.linalg.solve(K_oo, y_vec - mu0)
    mu_mat = mu0 + K_xo @ alpha
    V_mat = np.diag(K_mat - K_xo @ np.linalg.solve(K_oo, K_xo.T))

    err_mu = float(np.max(np.abs(mu_tree - mu_mat)))
    err_V = float(np.max(np.abs(V_tree - V_mat)))

    C_1024 = qc.build_qc33_4spec_tree_coherence(1.5, 0.95, 0.02)
    q_means = [float(np.mean(C_1024[q * 256 : (q + 1) * 256])) for q in range(4)]
    q_maxs = [float(np.max(C_1024[q * 256 : (q + 1) * 256])) for q in range(4)]
    max_mean_diff = max(abs(q_means[a] - q_means[b]) for a in range(4) for b in range(4))
    ladder_ok = q_maxs[0] < q_maxs[1] < q_maxs[2] < q_maxs[3]
    pass_0a = (err_mu < 1e-12) and (err_V < 1e-12) and (max_mean_diff < 1e-13) and ladder_ok
    print(
        f"QC3-0a: {'PASS' if pass_0a else 'FAIL'} | Tree-Schur vs 256x256 GP: "
        f"mu_err={err_mu:.3e}, V_err={err_V:.3e} | "
        f"1024-tree max|mean_a-mean_b|={max_mean_diff:.3e}, "
        f"peaks=[{q_maxs[0]:.4f}, {q_maxs[1]:.4f}, {q_maxs[2]:.4f}, {q_maxs[3]:.4f}]"
    )

    # ------------------------------------------------------------------
    # QC3-0b: Exact K = 1 single-measurement negative-MBF theorem
    # |dMBF_deph(K=1) + I(Q:R)| < 1e-12 across 20 circuits (10 at L=4, 10 at L=6)
    # ------------------------------------------------------------------
    rng_b = np.random.default_rng(30002)
    max_k1_err = 0.0
    for L_t in (4, 6):
        eng = qc.BrickworkEngine(L_t)
        ket0 = eng.initial_bell_ket()
        for c in range(10):
            meas_d = int(rng_b.integers(0, 6))
            meas_j = int(rng_b.integers(0, L_t))
            layers = [eng.sample_layer_unitary_S(rng_b)[0] for _ in range(6)]

            # Evolve statevector up to layer meas_d, branch exactly on r=0, 1
            psi = ket0.copy()
            for d in range(meas_d + 1):
                psi = eng.apply_layer_ket(psi, layers[d], is_odd=(d % 2 == 1))
            m0 = eng.m0_S[meas_j]
            m1 = eng.m1_S[meas_j]
            p0 = float(np.sum(np.abs(psi[:, m0]) ** 2))
            p1 = 1.0 - p0
            psi0 = psi.copy()
            psi0[:, m1] = 0.0
            psi0 /= math.sqrt(max(p0, 1e-15))
            psi1 = psi.copy()
            psi1[:, m0] = 0.0
            psi1 /= math.sqrt(max(p1, 1e-15))
            for d in range(meas_d + 1, 6):
                psi0 = eng.apply_layer_ket(psi0, layers[d], is_odd=(d % 2 == 1))
                psi1 = eng.apply_layer_ket(psi1, layers[d], is_odd=(d % 2 == 1))
            sq0 = qc.qubit_entropy_from_2x2(psi0 @ psi0.conj().T)
            sq1 = qc.qubit_entropy_from_2x2(psi1 @ psi1.conj().T)
            sq_avg = p0 * sq0 + p1 * sq1
            iqr = 1.0 - sq_avg
            imon_avg = 2.0 * sq_avg

            # Exact Forgetting density matrix through all 6 layers
            vec0 = ket0.reshape(-1)
            rho = np.outer(vec0, vec0.conj())
            for d in range(6):
                rho = eng.apply_layer_rho(rho, layers[d], is_odd=(d % 2 == 1))
                if d == meas_d:
                    eng.forget_rho(rho, meas_j, reset=False)
            ifgt = qc.mutual_info_QS(rho, eng.dim_S)
            dmbf = imon_avg - ifgt
            max_k1_err = max(max_k1_err, abs(dmbf + iqr))

    pass_0b = max_k1_err < 1e-12
    print(f"QC3-0b: {'PASS' if pass_0b else 'FAIL'} | 20-circuit exact K=1 max |dMBF_deph + I(Q:R)| = {max_k1_err:.3e} bits")

    # ------------------------------------------------------------------
    # QC3-0c: Weingarten closed-form leakage & factor-of-3 Pauli isotropy at L=8
    # ------------------------------------------------------------------
    rng_c = np.random.default_rng(30003)
    wg8 = qc.weingarten_iqr_cf(8)
    st8 = qc.sample_haar_2frame_duality(8, 4000, rng_c)
    rel_wg = abs(st8["I_QR"] / wg8 - 1.0)
    ratio_pauli = st8["I_QA"] / st8["I_QR"]
    pass_0c = (rel_wg < 0.05) and (abs(ratio_pauli - 3.0) < 0.15)
    print(
        f"QC3-0c: {'PASS' if pass_0c else 'FAIL'} | L=8 (4,000 Haar 2-frames): "
        f"I(Q:R)={st8['I_QR']:.6f} vs WG={wg8:.6f} (rel_err={rel_wg:.4f}), "
        f"I(Q:S1)/I(Q:R)={ratio_pauli:.4f}"
    )

    # ------------------------------------------------------------------
    # QC3-0d: Pure-statevector vs 128x128 density-matrix Monitoring at L=6, D=9
    # ------------------------------------------------------------------
    rng_d = np.random.default_rng(30004)
    eng6 = qc.BrickworkEngine(6)
    ket6 = eng6.initial_bell_ket()
    max_sv_rho_err = 0.0
    for _ in range(10):
        psi = ket6.copy()
        vec = psi.reshape(-1)
        rho = np.outer(vec, vec.conj())
        mask = rng_d.random((9, 6)) < 0.20
        ub = rng_d.random((9, 6))
        for d in range(9):
            U_S, _ = eng6.sample_layer_unitary_S(rng_d)
            is_odd = (d % 2) == 1
            psi = eng6.apply_layer_ket(psi, U_S, is_odd)
            rho = eng6.apply_layer_rho(rho, U_S, is_odd)
            for j in range(6):
                if mask[d, j]:
                    u_val = float(ub[d, j])
                    psi = eng6.measure_ket(psi, j, u_val, reset=False)
                    # Full 128x128 Born collapse on rho using exact same outcome
                    b0_qs = ((np.arange(eng6.dim_QS) >> (5 - j)) & 1) == 0
                    diag = np.real(np.diag(rho))
                    p0 = min(max(float(np.sum(diag[b0_qs])), 0.0), 1.0)
                    if u_val < p0 and p0 > 1e-15:
                        keep = b0_qs
                        rho = (rho * np.outer(keep, keep)) / p0
                    else:
                        keep = ~b0_qs
                        rho = (rho * np.outer(keep, keep)) / max(1.0 - p0, 1e-15)
        im_sv = 2.0 * qc.qubit_entropy_from_2x2(psi @ psi.conj().T)
        im_rho = qc.mutual_info_QS(rho, eng6.dim_S)
        max_sv_rho_err = max(max_sv_rho_err, abs(im_sv - im_rho))

    pass_0d = max_sv_rho_err < 1e-12
    print(f"QC3-0d: {'PASS' if pass_0d else 'FAIL'} | L=6, D=9 (10 trajectories) max |2*S_sv - I_rho(Q:S|R)| = {max_sv_rho_err:.3e} bits")
    return pass_0a, pass_0b, pass_0c, pass_0d


def score_qc3_1():
    print("\n" + "=" * 78)
    print("QC3-1: VARIANCE-AWARE CG-HSTS v2.1 REMATCH ON QC2-5 (N=256, shots=16, T=128, 200 seeds)")
    print("=" * 78)
    C_tree = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    C_star = float(np.max(C_tree))
    n_seeds = 200

    r_v21 = np.empty(n_seeds)
    r_uct = np.empty(n_seeds)
    r_v20 = np.empty(n_seeds)
    r_rnd = np.empty(n_seeds)
    b1_v21 = 0
    b1_uct = 0
    b1_v20 = 0
    b1_rnd = 0

    for s in range(n_seeds):
        seed_base = 310000 + s
        x_21 = qc.run_cg_hsts_v21(C_tree, 8, 128, "binomial", 16, np.random.default_rng(seed_base))
        x_uc = qc.run_standard_uct(C_tree, 8, 128, "binomial", 16, np.random.default_rng(seed_base), c_ucb=0.5)
        x_20 = qc.run_cg_hsts_v20(C_tree, 8, 128, "binomial", 16, np.random.default_rng(seed_base), c_ucb=1.0)
        x_rn = qc.run_uniform_random(C_tree, 8, 128, "binomial", 16, np.random.default_rng(seed_base))

        r_v21[s] = C_star - C_tree[x_21]
        r_uct[s] = C_star - C_tree[x_uc]
        r_v20[s] = C_star - C_tree[x_20]
        r_rnd[s] = C_star - C_tree[x_rn]
        b1_v21 += int(x_21 >= 128)
        b1_uct += int(x_uc >= 128)
        b1_v20 += int(x_20 >= 128)
        b1_rnd += int(x_rn >= 128)

    m_v21, se_v21 = float(np.mean(r_v21)), float(np.std(r_v21, ddof=1) / math.sqrt(n_seeds))
    m_uct, se_uct = float(np.mean(r_uct)), float(np.std(r_uct, ddof=1) / math.sqrt(n_seeds))
    m_v20, se_v20 = float(np.mean(r_v20)), float(np.std(r_v20, ddof=1) / math.sqrt(n_seeds))
    m_rnd, se_rnd = float(np.mean(r_rnd)), float(np.std(r_rnd, ddof=1) / math.sqrt(n_seeds))

    rate_v21 = b1_v21 / n_seeds
    rate_uct = b1_uct / n_seeds
    rate_v20 = b1_v20 / n_seeds
    rate_rnd = b1_rnd / n_seeds

    t_vs_uct = qc.paired_t_stat(r_uct - r_v21)
    t_vs_v20 = qc.paired_t_stat(r_v20 - r_v21)

    print(f"  Global C* = {C_star:.6f} (max[0*] = {np.max(C_tree[:128]):.6f})")
    print(f"  CG-HSTS v2.1 (c=0.85, LCB=0.5): regret = {m_v21:.5f} +/- {se_v21:.5f} | [1*] rate = {100*rate_v21:5.1f}%")
    print(f"  Standard UCT (robust, c=0.5)  : regret = {m_uct:.5f} +/- {se_uct:.5f} | [1*] rate = {100*rate_uct:5.1f}%")
    print(f"  Prior-Free CG-HSTS v2.0 (c=1) : regret = {m_v20:.5f} +/- {se_v20:.5f} | [1*] rate = {100*rate_v20:5.1f}%")
    print(f"  Uniform Random Search         : regret = {m_rnd:.5f} +/- {se_rnd:.5f} | [1*] rate = {100*rate_rnd:5.1f}%")
    print(f"  Paired diff (UCT - v2.1) = {m_uct - m_v21:+.5f} (paired t = {t_vs_uct:+.3f})")
    print(f"  Paired diff (v2.0 - v2.1)= {m_v20 - m_v21:+.5f} (paired t = {t_vs_v20:+.3f})")

    hold = (
        (m_v21 < 0.026)
        and (m_v21 < m_uct)
        and (t_vs_uct > 2.0)
        and (m_v21 < m_v20)
        and (t_vs_v20 > 2.0)
        and (rate_v21 >= 0.92)
        and (rate_v21 > rate_v20)
    )
    snap = (not hold) and (m_v21 < m_uct) and (m_v21 < m_v20) and (m_v21 < m_rnd)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC3-1: {verdict}")
    return verdict


def score_qc3_2():
    print("\n" + "=" * 78)
    print("QC3-2: SCARCE 4-SHOT QUANTUM (T=64) & N=1024 CANTOR GP BACKWARD COMPATIBILITY")
    print("=" * 78)

    # (a) Scarce 4-shot quantum search on QC2-5 tree (N=256, shots=4, T=64, 200 seeds)
    C_tree = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    C_star = float(np.max(C_tree))
    na = 200
    ra_v21 = np.empty(na)
    ra_u05 = np.empty(na)
    ra_u10 = np.empty(na)
    ra_v20 = np.empty(na)
    for s in range(na):
        sb = 320000 + s
        ra_v21[s] = C_star - C_tree[qc.run_cg_hsts_v21(C_tree, 8, 64, "binomial", 4, np.random.default_rng(sb))]
        ra_u05[s] = C_star - C_tree[qc.run_standard_uct(C_tree, 8, 64, "binomial", 4, np.random.default_rng(sb), c_ucb=0.5)]
        ra_u10[s] = C_star - C_tree[qc.run_standard_uct(C_tree, 8, 64, "binomial", 4, np.random.default_rng(sb), c_ucb=1.0)]
        ra_v20[s] = C_star - C_tree[qc.run_cg_hsts_v20(C_tree, 8, 64, "binomial", 4, np.random.default_rng(sb), c_ucb=1.0)]

    ma_v21, sea_v21 = float(np.mean(ra_v21)), float(np.std(ra_v21, ddof=1) / math.sqrt(na))
    ma_u05, sea_u05 = float(np.mean(ra_u05)), float(np.std(ra_u05, ddof=1) / math.sqrt(na))
    ma_u10, sea_u10 = float(np.mean(ra_u10)), float(np.std(ra_u10, ddof=1) / math.sqrt(na))
    ma_v20, sea_v20 = float(np.mean(ra_v20)), float(np.std(ra_v20, ddof=1) / math.sqrt(na))
    best_u_arr_a = ra_u05 if ma_u05 <= ma_u10 else ra_u10
    min_uct_a = min(ma_u05, ma_u10)
    ta_best_uct = qc.paired_t_stat(best_u_arr_a - ra_v21)
    ta_v20 = qc.paired_t_stat(ra_v20 - ra_v21)

    print("  (a) Scarce-shot quantum search (L=8, N=256, n_shots=4, T=64, 200 seeds):")
    print(f"      CG-HSTS v2.1        : {ma_v21:.5f} +/- {sea_v21:.5f}")
    print(f"      UCT (robust, c=0.5) : {ma_u05:.5f} +/- {sea_u05:.5f}")
    print(f"      UCT (robust, c=1.0) : {ma_u10:.5f} +/- {sea_u10:.5f}")
    print(f"      CG-HSTS v2.0 (c=1.0): {ma_v20:.5f} +/- {sea_v20:.5f}")
    print(f"      vs best UCT ({min_uct_a:.5f}): diff={min_uct_a - ma_v21:+.5f}, t={ta_best_uct:+.3f} | vs v2.0: t={ta_v20:+.3f}")

    # (b) Ultrametric Cantor GP (L=10, N=1024, beta=0.7, sigma=1.0, T=256, 100 seeds)
    nb = 100
    rb_v21 = np.empty(nb)
    rb_u05 = np.empty(nb)
    rb_u10 = np.empty(nb)
    rb_v20 = np.empty(nb)
    for s in range(nb):
        rng_land = np.random.default_rng(325000 + s)
        f_gp = qc.sample_cantor_gp_landscape(10, 0.7, rng_land)
        f_star = float(np.max(f_gp))
        sb = 326000 + s
        rb_v21[s] = f_star - f_gp[qc.run_cg_hsts_v21(f_gp, 10, 256, "gaussian", 1.0, np.random.default_rng(sb))]
        rb_u05[s] = f_star - f_gp[qc.run_standard_uct(f_gp, 10, 256, "gaussian", 1.0, np.random.default_rng(sb), c_ucb=0.5)]
        rb_u10[s] = f_star - f_gp[qc.run_standard_uct(f_gp, 10, 256, "gaussian", 1.0, np.random.default_rng(sb), c_ucb=1.0)]
        rb_v20[s] = f_star - f_gp[qc.run_cg_hsts_v20(f_gp, 10, 256, "gaussian", 1.0, np.random.default_rng(sb), c_ucb=1.0)]

    mb_v21, seb_v21 = float(np.mean(rb_v21)), float(np.std(rb_v21, ddof=1) / math.sqrt(nb))
    mb_u05, seb_u05 = float(np.mean(rb_u05)), float(np.std(rb_u05, ddof=1) / math.sqrt(nb))
    mb_u10, seb_u10 = float(np.mean(rb_u10)), float(np.std(rb_u10, ddof=1) / math.sqrt(nb))
    mb_v20, seb_v20 = float(np.mean(rb_v20)), float(np.std(rb_v20, ddof=1) / math.sqrt(nb))
    best_u_arr_b = rb_u05 if mb_u05 <= mb_u10 else rb_u10
    min_uct_b = min(mb_u05, mb_u10)
    tb_best_uct = qc.paired_t_stat(best_u_arr_b - rb_v21)
    ratio_uct_b = min_uct_b / max(mb_v21, 1e-15)
    ratio_v20_b = mb_v21 / max(mb_v20, 1e-15)

    print("\n  (b) Ultrametric Cantor GP (L=10, N=1024, beta=0.7, sigma=1.0, T=256, 100 seeds):")
    print(f"      CG-HSTS v2.1        : {mb_v21:.5f} +/- {seb_v21:.5f}")
    print(f"      UCT (robust, c=0.5) : {mb_u05:.5f} +/- {seb_u05:.5f}")
    print(f"      UCT (robust, c=1.0) : {mb_u10:.5f} +/- {seb_u10:.5f}")
    print(f"      CG-HSTS v2.0 (c=1.0): {mb_v20:.5f} +/- {seb_v20:.5f}")
    print(f"      best_UCT/v2.1 = {ratio_uct_b:.3f}x (t={tb_best_uct:+.3f}) | v2.1/v2.0 = {ratio_v20_b:.3f}")

    hold_a = (ma_v21 < 0.078) and (ma_v21 < min_uct_a) and (ta_best_uct > 2.0) and (ma_v21 < ma_v20)
    hold_b = (ratio_uct_b > 1.5) and (tb_best_uct > 3.0) and (mb_v21 <= 1.10 * mb_v20)
    hold = hold_a and hold_b
    snap = (
        (not hold)
        and (ma_v21 < min(ma_u05, ma_u10, ma_v20))
        and (mb_v21 < min_uct_b)
        and (mb_v21 <= 1.25 * mb_v20)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC3-2: {verdict}")
    return verdict


def score_qc3_3():
    print("\n" + "=" * 78)
    print("QC3-3: TWO-SHELL ZERO-MEAN SPLIT (tau1^2=tau2^2=0) 1,024-LEAF 4-SPECTATOR TREE (150 seeds)")
    print("=" * 78)
    C_1024 = qc.build_qc33_4spec_tree_coherence(1.5, 0.95, 0.02)
    C_star = float(np.max(C_1024))
    n_seeds = 150

    r_v21 = np.empty(n_seeds)
    r_uct = np.empty(n_seeds)
    r_v20 = np.empty(n_seeds)
    q3_v21 = 0
    q3_uct = 0
    q3_v20 = 0

    for s in range(n_seeds):
        sb = 330000 + s
        x_21 = qc.run_cg_hsts_v21(C_1024, 10, 192, "binomial", 16, np.random.default_rng(sb))
        x_uc = qc.run_standard_uct(C_1024, 10, 192, "binomial", 16, np.random.default_rng(sb), c_ucb=0.5)
        x_20 = qc.run_cg_hsts_v20(C_1024, 10, 192, "binomial", 16, np.random.default_rng(sb), c_ucb=1.0)

        r_v21[s] = C_star - C_1024[x_21]
        r_uct[s] = C_star - C_1024[x_uc]
        r_v20[s] = C_star - C_1024[x_20]
        q3_v21 += int(x_21 >= 768)
        q3_uct += int(x_uc >= 768)
        q3_v20 += int(x_20 >= 768)

    m_v21, se_v21 = float(np.mean(r_v21)), float(np.std(r_v21, ddof=1) / math.sqrt(n_seeds))
    m_uct, se_uct = float(np.mean(r_uct)), float(np.std(r_uct, ddof=1) / math.sqrt(n_seeds))
    m_v20, se_v20 = float(np.mean(r_v20)), float(np.std(r_v20, ddof=1) / math.sqrt(n_seeds))
    rate_v21 = q3_v21 / n_seeds
    rate_uct = q3_uct / n_seeds
    rate_v20 = q3_v20 / n_seeds
    t_uct = qc.paired_t_stat(r_uct - r_v21)
    t_v20 = qc.paired_t_stat(r_v20 - r_v21)

    print(f"  Global C* = {C_star:.6f} (quadrant peaks: 1Y={np.max(C_1024[:256]):.4f}, 2Y={np.max(C_1024[256:512]):.4f}, 1X1Y={np.max(C_1024[512:768]):.4f}, 2X2Y={np.max(C_1024[768:]):.4f})")
    print(f"  CG-HSTS v2.1        : regret = {m_v21:.5f} +/- {se_v21:.5f} | [11*] (2X+2Y) rate = {100*rate_v21:5.1f}%")
    print(f"  UCT (robust, c=0.5) : regret = {m_uct:.5f} +/- {se_uct:.5f} | [11*] (2X+2Y) rate = {100*rate_uct:5.1f}%")
    print(f"  CG-HSTS v2.0 (c=1.0): regret = {m_v20:.5f} +/- {se_v20:.5f} | [11*] (2X+2Y) rate = {100*rate_v20:5.1f}%")
    print(f"  Paired diff (UCT - v2.1) = {m_uct - m_v21:+.5f} (t = {t_uct:+.3f}) | (v2.0 - v2.1) = {m_v20 - m_v21:+.5f} (t = {t_v20:+.3f})")

    hold = (
        (m_v21 < 0.040)
        and (m_v21 < m_uct)
        and (t_uct > 2.0)
        and (m_v21 < m_v20)
        and (t_v20 > 2.0)
        and (rate_v21 >= 0.70)
        and (rate_v21 > rate_v20)
    )
    snap = (not hold) and (m_v21 < m_uct) and (m_v21 < m_v20) and (rate_v21 > 0.50)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC3-3: {verdict}")
    return verdict


def score_qc3_4():
    print("\n" + "=" * 78)
    print("QC3-4: WEINGARTEN DEPHASE-vs-RESET DUALITY & L=4 SPARSE-RELEASE CURE")
    print("=" * 78)

    rng = np.random.default_rng(340000)
    print("  (a) Single-measurement Haar 2-frame duality (2,000 realizations per L):")
    print("      L |  I_WG(cf)  | dMBF_deph  | dMBF_reset +/- SE     | rst / (-deph)")
    d_deph = {}
    d_rst = {}
    for L in (3, 4, 6, 8):
        wg = qc.weingarten_iqr_cf(L)
        st = qc.sample_haar_2frame_duality(L, 2000, rng)
        dd = st["dMBF_deph"]
        dr = st["dMBF_reset"]
        d_deph[L] = dd
        d_rst[L] = dr
        rat = dr / max(-dd, 1e-15)
        print(f"      {L:1d} | {wg:10.6f} | {dd:+10.6f} | {dr:+10.6f} +/- {st['se_dMBF_reset']:.6f} | {rat:13.4f}")

    p_list = (0.05, 0.10, 0.20, 0.35, 0.50)
    b_res = qc.run_paired_dephase_vs_reset(4, 6, 4, p_list, n_circuits=80, n_born=4, seed=341000)
    print("\n  (b) L=4, D=6, D_pre=4 Brickwork (80 paired circuits x 4 Born):")
    print("      p_meas | I_mon(d/r)      | I_fgt_deph | dMBF_deph +/- SE   | I_fgt_rst | dMBF_reset +/- SE")
    for pm in p_list:
        row = b_res[pm]
        print(
            f"        {pm:4.2f} | {row['I_mon_deph']:.4f} / {row['I_mon_reset']:.4f} | "
            f"    {row['I_fgt_deph']:.4f} | {row['dMBF_deph']:+8.4f} +/- {row['se_deph']:.4f} | "
            f"   {row['I_fgt_reset']:.4f} |  {row['dMBF_reset']:+8.4f} +/- {row['se_reset']:.4f}"
        )

    max_deph = max(b_res[p]["dMBF_deph"] for p in p_list)
    max_rst = max(b_res[p]["dMBF_reset"] for p in p_list)
    min_sparse_deph = min(b_res[0.05]["dMBF_deph"], b_res[0.10]["dMBF_deph"])
    print(f"      Peak dMBF: Dephase = {max_deph:+.4f}, Reset = {max_rst:+.4f} (gap = {max_rst - max_deph:+.4f})")

    signs_ok = all(d_deph[L] < 0.0 < d_rst[L] for L in (3, 4, 6, 8))
    decay_deph = ((-d_deph[4]) / (-d_deph[6]) > 3.5) and ((-d_deph[6]) / (-d_deph[8]) > 3.5)
    decay_rst = ((d_rst[4] / d_rst[6]) > 3.5) and ((d_rst[6] / d_rst[8]) > 3.5)
    ratios_ok = (0.85 <= d_rst[6] / (-d_deph[6]) <= 1.15) and (0.85 <= d_rst[8] / (-d_deph[8]) <= 1.15)
    rst_all_pos = all(b_res[p]["dMBF_reset"] > 0.0 for p in p_list)

    hold = (
        signs_ok
        and decay_deph
        and decay_rst
        and ratios_ok
        and (min_sparse_deph < -0.015)
        and rst_all_pos
        and (max_rst - max_deph > 0.20)
    )
    snap = (
        (not hold)
        and signs_ok
        and (b_res[0.05]["dMBF_reset"] > 0.0)
        and (b_res[0.10]["dMBF_reset"] > 0.0)
        and (max_rst > max_deph)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC3-4: {verdict}")
    return verdict


def score_qc3_5():
    print("\n" + "=" * 78)
    print("QC3-5: FINITE-SIZE MIPT & MBF SCALING ACROSS (L, D) = (4,6), (6,9), (8,12) (60 circuits x 4 Born)")
    print("=" * 78)

    p_grid = (0.05, 0.10, 0.15, 0.20, 0.35, 0.50)
    configs = [(4, 6), (6, 9), (8, 12)]

    d_mu1 = {}
    d10 = {}
    peak = {}
    S10 = {}
    S50 = {}
    worst_neg = {}

    for L, D in configs:
        p_mu1 = 1.0 / (L * D)
        all_p = (p_mu1,) + p_grid
        res = qc.run_mipt_mbf_scaling_L(L, D, pre_layers=L, p_meas_list=all_p, n_circuits=60, n_born=4, seed=350000)
        d_mu1[L] = res[p_mu1]["dMBF"]
        d10[L] = res[0.10]["dMBF"]
        peak[L] = max(res[p]["dMBF"] for p in p_grid)
        S10[L] = res[0.10]["S_Q_R"]
        S50[L] = res[0.50]["S_Q_R"]
        worst_neg[L] = max(max(0.0, -res[p]["dMBF"]) for p in p_grid)

        print(f"\n  L = {L}, D = {D}, D_pre = {L} (dim_QS = {1 << (L + 1)}):")
        print("    p_meas      | S(Q|R)  | I(Q:R)  | I(Q:S|R) | I_fgt   | dMBF +/- SE")
        for p in all_p:
            lbl = f"1/{L*D:2d}={p:.4f}" if p == p_mu1 else f"     {p:.4f}"
            r = res[p]
            print(
                f"    {lbl} | {r['S_Q_R']:7.4f} | {r['I_Q_R']:7.4f} | "
                f"{r['I_mon']:8.4f} | {r['I_fgt']:7.4f} | {r['dMBF']:+8.4f} +/- {r['se_dMBF']:.4f}"
            )
        print(f"    --> Peak dMBF(L={L}) = {peak[L]:+.4f} | worst grid neg dip = {worst_neg[L]:.4f}")

    atten_mu1 = abs(d_mu1[4]) / max(abs(d_mu1[8]), 1e-15)
    print("\n  Summary across L = 4 -> 6 -> 8:")
    print(f"    dMBF(mu=1) : L=4 {d_mu1[4]:+.5f}, L=6 {d_mu1[6]:+.5f}, L=8 {d_mu1[8]:+.5f} (|L4|/|L8| = {atten_mu1:.2f}x)")
    print(f"    dMBF(0.10) : L=4 {d10[4]:+.5f} -> L=6 {d10[6]:+.5f} -> L=8 {d10[8]:+.5f}")
    print(f"    Peak dMBF  : L=4 {peak[4]:+.5f} -> L=6 {peak[6]:+.5f} -> L=8 {peak[8]:+.5f}")
    print(f"    S(Q|R;0.10): L=4 {S10[4]:.5f} -> L=6 {S10[6]:.5f} -> L=8 {S10[8]:.5f}")
    print(f"    S(Q|R;0.50): L=4 {S50[4]:.5f} -> L=6 {S50[6]:.5f} -> L=8 {S50[8]:.5f}")

    hold_a = (
        (d_mu1[4] < -0.015)
        and (abs(d_mu1[8]) < 0.008)
        and (atten_mu1 > 5.0)
        and (d10[4] < 0.0 < d10[6] < d10[8])
        and (worst_neg[8] < 0.008)
    )
    hold_b = (peak[4] < peak[6] < peak[8]) and (peak[8] > 0.80)
    hold_c = (S10[4] < S10[6] < S10[8]) and (S50[4] > S50[6] > S50[8])
    hold = hold_a and hold_b and hold_c
    snap = (
        (not hold)
        and (peak[8] > peak[4] + 0.30)
        and (d10[8] > 0.0)
        and (S10[8] > S10[4])
        and (S50[8] < S50[4])
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC3-5: {verdict}")
    return verdict


def main():
    t0 = time.perf_counter()
    here = os.path.dirname(os.path.abspath(__file__))
    print("Batch QC3 Pre-Registered Scoring Run")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"predictions_qc3.md SHA-256: {sha256_file(os.path.join(here, 'predictions_qc3.md'))}")
    print(f"qc3core.py         SHA-256: {sha256_file(os.path.join(here, 'qc3core.py'))}")
    print(f"qc3score.py        SHA-256: {sha256_file(os.path.abspath(__file__))}")
    print()

    c0 = run_checks()
    v1 = score_qc3_1()
    v2 = score_qc3_2()
    v3 = score_qc3_3()
    v4 = score_qc3_4()
    v5 = score_qc3_5()

    verdicts = [v1, v2, v3, v4, v5]
    n_hold = sum(v == "HOLD" for v in verdicts)
    n_snap = sum(v == "SNAP" for v in verdicts)
    n_kill = sum(v == "KILL" for v in verdicts)
    elapsed = time.perf_counter() - t0

    print("\n" + "=" * 78)
    print("FINAL BATCH QC3 SCORECARD")
    print("=" * 78)
    print(
        f"Checks: QC3-0a={'PASS' if c0[0] else 'FAIL'} | "
        f"QC3-0b={'PASS' if c0[1] else 'FAIL'} | "
        f"QC3-0c={'PASS' if c0[2] else 'FAIL'} | "
        f"QC3-0d={'PASS' if c0[3] else 'FAIL'}"
    )
    for idx, v in enumerate(verdicts, 1):
        print(f"  QC3-{idx}: {v}")
    print(f"Totals: {n_hold} held, {n_snap} snapped, {n_kill} killed (runtime {elapsed:.2f} s)")


if __name__ == "__main__":
    main()
