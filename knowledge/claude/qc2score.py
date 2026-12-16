"""
qc2score.py — Pre-registered scoring script for Batch QC2.

Scores checks QC2-0a..QC2-0d and forecasts QC2-1..QC2-5 strictly against
knowledge/claude/predictions_qc2.md (SHA-256: 9d0e59d50e0ff1fc...).
Every forecast has a 100% MECE HOLD / SNAP / KILL partition.

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import qc2core as qc


def run_checks(hybrid_out):
    print("=" * 72)
    print("BATCH QC2 — DERIVABLE CHECKS (QC2-0a .. QC2-0d; NOT COUNTED)")
    print("=" * 72)

    # QC2-0a: LNCY Kraus completeness & exact pure-T1 baselines
    _, _, ks16 = qc.build_lncy_code_and_recovery()
    acc = np.zeros((16, 16), dtype=np.complex128)
    for K in ks16:
        acc += K.conj().T @ K
    k_err = float(np.linalg.norm(acc - np.eye(16), ord=2))

    I_1q_num = qc.evolve_bare1_100(100.0, 200.0)
    I_dfs_num = qc.evolve_dfs3_100(100.0, 200.0, 0.99)
    p_tot = 1.0 - np.exp(-0.4)
    I_1q_ex = float(1.0 + qc.binary_entropy_bits(0.5 * (1.0 - p_tot)) - qc.binary_entropy_bits(0.5 * p_tot))
    I_dfs_ex = float(2.0 * np.exp(-0.4))
    err_1q = abs(I_1q_num - I_1q_ex)
    err_dfs = abs(I_dfs_num - I_dfs_ex)
    pass_0a = (k_err < 1e-13) and (err_1q < 1e-11) and (err_dfs < 1e-11)
    print(
        f"QC2-0a: {'PASS' if pass_0a else 'FAIL'} | LNCY Kraus err={k_err:.3e} | "
        f"I_1q={I_1q_num:.8f} (err={err_1q:.2e}) | I_DFS={I_dfs_num:.8f} (err={err_dfs:.2e})"
    )

    # QC2-0b: Hybrid circuit unitarity, purity, I=2S, boundary identities
    res = hybrid_out["results"]
    u_err = hybrid_out["max_unitary_err"]
    pur_err = hybrid_out["max_purity_err_noiseless"]
    i2s_err = hybrid_out["max_i2s_err_noiseless"]
    dmbf_0 = abs(res[(0.0, 0.0)]["dMBF"])
    sq_1 = res[(0.0, 1.0)]["S_Q_R"]
    pass_0b = (u_err < 1e-13) and (pur_err < 1e-11) and (i2s_err < 1e-11) and (dmbf_0 < 1e-12) and (sq_1 < 1e-12)
    print(
        f"QC2-0b: {'PASS' if pass_0b else 'FAIL'} | U_err={u_err:.2e} | pur_err={pur_err:.2e} | "
        f"I-2S={i2s_err:.2e} | dMBF(0)={dmbf_0:.2e} | S(Q|R;1)={sq_1:.2e}"
    )

    # QC2-0c: OU stationary HMM limit at a=0 vs exact QC1-4 closed form (sigma=1.0, rho=0.95)
    phi_S, m_Y, _ = qc.simulate_ou_ensemble(1.0, 0.0, 0.95, 0.02, n_ens=400, t_tot=250, seed=20400)
    c_hmm0 = qc.eval_hmm_1d(phi_S, m_Y, 1.0, 0.0, 0.95, 0.02, alternating=False, burn=50, n_grid=101)
    a_cf = np.exp(-0.5)
    b_cf = 0.96 * np.exp(-1.0) * np.sinh(0.95)
    c_cf = float(np.hypot(a_cf, b_cf))
    err_0c = abs(c_hmm0 - c_cf)
    pass_0c = err_0c < 0.005
    print(
        f"QC2-0c: {'PASS' if pass_0c else 'FAIL'} | HMM(a=0)={c_hmm0:.6f} vs exact QC1-4={c_cf:.6f} "
        f"(err={err_0c:.5f} < 0.005)"
    )

    # QC2-0d: QC2-5 tree maxima & harmonic weight identities
    C_tree = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    max_0 = float(np.max(C_tree[:128]))
    max_1 = float(np.max(C_tree[128:]))
    argmax_all = int(np.argmax(C_tree))
    hw = lambda n0, n1: 0.0 if (n0 == 0 or n1 == 0) else (2.0 * n0 * n1) / (n0 + n1)
    pass_0d = (
        (argmax_all >= 128)
        and (0.700 <= max_1 <= 0.706)
        and (0.635 <= max_0 <= 0.641)
        and (hw(5, 0) == 0.0)
        and (hw(0, 7) == 0.0)
        and (abs(hw(9, 9) - 9.0) < 1e-15)
    )
    print(
        f"QC2-0d: {'PASS' if pass_0d else 'FAIL'} | max[0*]={max_0:.6f} | max[1*]={max_1:.6f} "
        f"(argmax={argmax_all}) | hw identities OK"
    )
    return I_1q_num, I_dfs_num, C_tree


def score_qc2_1(I_1q_t1: float, I_dfs_t1: float):
    print("\n" + "=" * 72)
    print("QC2-1: 4-QUBIT LNCY ACTIVE QEC BREAK-EVEN vs PASSIVE DFS & SHERBROOKE")
    print("=" * 72)
    p_errs = (0.0, 1e-4, 3e-4, 6e-4, 1e-3, 2e-3, 5e-3)
    vals = []
    print(f"Pure T1=100us (T2=200us, 40us): I_DFS = {I_dfs_t1:.6f} | I_1q = {I_1q_t1:.6f}")
    print("  p_err    | I_LNCY(40us) | I_LNCY - I_DFS")
    for pe in p_errs:
        val = qc.evolve_lncy_100(100.0, 200.0, 0.0, pe)
        vals.append(val)
        print(f"  {pe:8.5f} | {val:12.6f} | {val - I_dfs_t1:+14.6f}")

    strict_dec = all(vals[i] > vals[i + 1] for i in range(len(vals) - 1))

    # Bisect exact break-even p_err* where I_LNCY(p_err*) == I_dfs_t1
    p_star = None
    for i in range(len(p_errs) - 1):
        if vals[i] >= I_dfs_t1 >= vals[i + 1]:
            lo, hi = p_errs[i], p_errs[i + 1]
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if qc.evolve_lncy_100(100.0, 200.0, 0.0, mid) >= I_dfs_t1:
                    lo = mid
                else:
                    hi = mid
            p_star = 0.5 * (lo + hi)
            break

    # Sherbrooke correlated dephasing (T1=100, T2=75, rho_corr=0.99, p_err=0)
    I_dfs_sherb = qc.evolve_dfs3_100(100.0, 75.0, 0.99)
    I_lncy_sherb = qc.evolve_lncy_100(100.0, 75.0, 0.99, 0.0)
    print(f"Bisected pure-T1 break-even p_err* = {p_star:.6e}")
    print(
        f"Sherbrooke (T2=75us, rho=0.99, p_err=0): I_LNCY = {I_lncy_sherb:.6f} "
        f"vs I_DFS = {I_dfs_sherb:.6f} (diff = {I_lncy_sherb - I_dfs_sherb:+.6f})"
    )

    hold = (
        (1.92 <= vals[0] <= 2.00)
        and strict_dec
        and (p_star is not None)
        and (2e-4 <= p_star <= 2.5e-3)
        and (0.85 <= I_lncy_sherb <= 1.15)
        and (I_lncy_sherb < I_dfs_sherb)
    )
    snap = (
        (not hold)
        and (vals[0] > I_dfs_t1)
        and (p_star is not None)
        and (0.0 < p_star < 0.01)
        and (I_lncy_sherb < I_dfs_sherb)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC2-1: {verdict}")
    return verdict


def score_qc2_2(hybrid_out, p_meas_list, p_noise_list):
    print("\n" + "=" * 72)
    print("QC2-2: MONITORED HYBRID BRICKWORK CIRCUIT MBF PEAK & NOISE SUPPRESSION")
    print("=" * 72)
    res = hybrid_out["results"]
    peaks = {}
    for pn in p_noise_list:
        print(f"\n  p_noise = {pn:.2f}:")
        print("    p_meas | S(Q|R)   | I(Q:S|R) | I_forget | dMBF +/- SE")
        best_pm, best_d = None, -1e9
        for pm in p_meas_list:
            r = res[(pn, pm)]
            print(
                f"    {pm:6.2f} | {r['S_Q_R']:8.5f} | {r['I_mon']:8.5f} | "
                f"{r['I_fgt']:8.5f} | {r['dMBF']:+8.5f} +/- {r['se_dMBF']:.5f}"
            )
            if r["dMBF"] > best_d:
                best_d = r["dMBF"]
                best_pm = pm
        peaks[pn] = (best_pm, best_d)
        print(f"    --> Peak dMBF = {best_d:+.5f} at p_meas* = {best_pm:.2f}")

    sq_mono = (
        res[(0.0, 0.0)]["S_Q_R"]
        > res[(0.0, 0.20)]["S_Q_R"]
        > res[(0.0, 0.50)]["S_Q_R"]
        > res[(0.0, 1.0)]["S_Q_R"]
    )
    pm0, pk0 = peaks[0.0]
    _, pk02 = peaks[0.02]
    _, pk05 = peaks[0.05]
    _, pk10 = peaks[0.10]

    hold = (
        sq_mono
        and (pk0 > 0.60)
        and (pm0 in (0.05, 0.10, 0.20, 0.35, 0.50))
        and (abs(res[(0.0, 0.0)]["dMBF"]) < 1e-12)
        and (res[(0.0, 1.0)]["dMBF"] < 0.02)
        and (pk0 > pk02 > pk05 > pk10)
        and (pk05 > 0.10)
    )
    snap = (
        (not hold)
        and (pk0 > 0.20)
        and (0.0 < pm0 < 1.0)
        and (pk05 > 0.0)
        and (pk10 < pk0)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"\nPeaks across p_noise: 0.00->{pk0:+.4f}, 0.02->{pk02:+.4f}, 0.05->{pk05:+.4f}, 0.10->{pk10:+.4f}")
    print(f"--> VERDICT QC2-2: {verdict}")
    return verdict


def score_qc2_3():
    print("\n" + "=" * 72)
    print("QC2-3: COTTON-DAMPED ORTHOGONAL 2X+2Y vs CLUMPED 4Y CALIBRATION (sigma=1.5)")
    print("=" * 72)
    gammas_c = np.round(np.arange(0.0, 1.5001, 0.05), 4)
    I0 = float(qc.bell_mi_from_coherence(np.exp(-0.5 * 1.5 ** 2)))
    _, Z_4y_ora = qc.spectator_phasors_1d(1.5, 0.95, ("Y", "Y", "Y", "Y"), p_ro=0.02, n_gh=64)
    _, Z_2x2y_ora = qc.spectator_phasors_1d(1.5, 0.95, ("X", "X", "Y", "Y"), p_ro=0.02, n_gh=64)
    dI_4y_ora95 = float(qc.bell_mi_from_coherence(np.sum(np.abs(Z_4y_ora))) - I0)
    dI_2x2y_ora95 = float(qc.bell_mi_from_coherence(np.sum(np.abs(Z_2x2y_ora))) - I0)
    print(
        f"Oracle gains at (sigma=1.5, rho=0.95): 4Y = {dI_4y_ora95:+.5f} bits | "
        f"2X+2Y = {dI_2x2y_ora95:+.5f} bits (I0={I0:.5f})"
    )

    def opt_both(rho, M, s4y, s2x):
        m4, e4 = qc.eval_qc23_4Y(rho, M, gammas_c, sigma=1.5, p_ro=0.02, S_mc=2500, seed=s4y)
        i4 = int(np.argmax(m4))
        g4_f = np.linspace(max(0.0, gammas_c[i4] - 0.08), min(1.5, gammas_c[i4] + 0.08), 33)
        m4f, e4f = qc.eval_qc23_4Y(rho, M, g4_f, sigma=1.5, p_ro=0.02, S_mc=2500, seed=s4y)
        j4 = int(np.argmax(m4f))

        m2, e2, im2 = qc.eval_qc23_2X2Y(rho, M, gammas_c, sigma=1.5, p_ro=0.02, S_mc=2500, seed=s2x)
        i2 = int(np.argmax(m2))
        g2_f = np.linspace(max(0.0, gammas_c[i2] - 0.08), min(1.5, gammas_c[i2] + 0.08), 33)
        m2f, e2f, _ = qc.eval_qc23_2X2Y(rho, M, g2_f, sigma=1.5, p_ro=0.02, S_mc=2500, seed=s2x)
        j2 = int(np.argmax(m2f))

        idx1 = int(np.argmin(np.abs(gammas_c - 1.0)))
        return {
            "4Y_g1": m4[idx1], "4Y_gstar": float(g4_f[j4]), "4Y_best": float(m4f[j4]), "4Y_se": float(e4f[j4]),
            "2X_g1": m2[idx1], "2X_g1_se": float(e2[idx1]), "2X_gstar": float(g2_f[j2]), "2X_best": float(m2f[j2]),
            "2X_se": float(e2f[j2]), "max_im": im2,
        }

    cases = [
        (0.95, 24, 2301, 2311),
        (0.95, 48, 2302, 2312),
        (0.95, 128, 2303, 2313),
        (0.45, 32, 2304, 2314),
    ]
    out = {}
    print("  rho  |  M  | 4Y(g*) [g*]          | 2X+2Y(g=1) | 2X+2Y(g*) [g*]       | 2X2Y - 4Y")
    for rho, M, s4, s2 in cases:
        r = opt_both(rho, M, s4, s2)
        out[(rho, M)] = r
        print(
            f"  {rho:4.2f} | {M:3d} | {r['4Y_best']:+.5f} [{r['4Y_gstar']:5.3f}] | "
            f"{r['2X_g1']:+10.5f} | {r['2X_best']:+.5f} [{r['2X_gstar']:5.3f}] | "
            f"{r['2X_best'] - r['4Y_best']:+.5f}"
        )

    r95 = out[(0.95, 128)]
    r45 = out[(0.45, 32)]
    print(f"  Max |Im Z| check across 2X+2Y = {max(v['max_im'] for v in out.values()):.2e}")

    hold = (
        (r95["2X_best"] - r95["4Y_best"] >= 0.05)
        and (r95["2X_best"] > dI_4y_ora95)
        and (r45["2X_g1"] < -0.02)
        and (0.0 < r45["2X_gstar"] < 0.70)
        and (r45["2X_best"] > 0.002)
        and (r45["4Y_best"] > r45["2X_best"])
    )
    snap = (
        (not hold)
        and (r95["2X_best"] > r95["4Y_best"])
        and (r45["2X_best"] > r45["2X_g1"])
        and (r45["2X_best"] > 0.0)
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC2-3: {verdict}")
    return verdict


def score_qc2_4():
    print("\n" + "=" * 72)
    print("QC2-4: SINGLE-SPECTATOR TEMPORAL X/Y INTERLEAVING UNDER OU DRIFT (a=0.95)")
    print("=" * 72)
    betas = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.92, 0.95])
    gains = np.array([0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.2, 2.6, 3.0])
    c0s = np.array([0.0, 0.05, 0.15, 0.30, 0.50, 0.80, 1.20])

    res_sig = {}
    for idx_s, sig in enumerate((0.5, 1.5)):
        # Tune on train ensemble, evaluate on fresh held-out test ensemble (zero tuning bias!)
        p_tr, my_tr, malt_tr = qc.simulate_ou_ensemble(sig, 0.95, 0.95, 0.02, 250, 350, seed=24100 + idx_s)
        p_te, my_te, malt_te = qc.simulate_ou_ensemble(sig, 0.95, 0.95, 0.02, 400, 450, seed=24200 + idx_s)

        # Memoryless 1Y exact formula
        a_cf = np.exp(-0.5 * sig ** 2)
        b_cf = 0.96 * np.exp(-sig ** 2) * np.sinh(0.95 * sig ** 2)
        c_mem = float(np.hypot(a_cf, b_cf))

        best_y = (-1.0, 0.0, 0.0)
        for b in betas:
            for g in gains:
                val = qc.eval_ewma_Y(p_tr, my_tr, b, g, burn=50)
                if val > best_y[0]:
                    best_y = (val, b, g)
        c_ewma_y = qc.eval_ewma_Y(p_te, my_te, best_y[1], best_y[2], burn=50)

        best_xy = (-1.0, 0.0, 0.0)
        for b in betas:
            for c0 in c0s:
                val = qc.eval_ewma_XY(p_tr, malt_tr, b, c0, burn=50)
                if val > best_xy[0]:
                    best_xy = (val, b, c0)
        c_ewma_xy = qc.eval_ewma_XY(p_te, malt_te, best_xy[1], best_xy[2], burn=50)

        c_hmm_y = qc.eval_hmm_1d(p_te, my_te, sig, 0.95, 0.95, 0.02, alternating=False, burn=50, n_grid=101)
        c_hmm_xy = qc.eval_hmm_1d(p_te, malt_te, sig, 0.95, 0.95, 0.02, alternating=True, burn=50, n_grid=101)

        res_sig[sig] = {
            "C0": float(a_cf), "mem": c_mem,
            "ewma_y": c_ewma_y, "ewma_y_par": (best_y[1], best_y[2]),
            "ewma_xy": c_ewma_xy, "ewma_xy_par": (best_xy[1], best_xy[2]),
            "hmm_y": c_hmm_y, "hmm_xy": c_hmm_xy,
        }
        print(
            f"  sigma={sig:3.1f}: C0={a_cf:.4f} | mem1Y={c_mem:.4f} | "
            f"EWMA_Y={c_ewma_y:.4f} (b={best_y[1]:.2f},g={best_y[2]:.1f}) | "
            f"EWMA_XY={c_ewma_xy:.4f} (b={best_xy[1]:.2f},c0={best_xy[2]:.2f}) | "
            f"HMM_Y={c_hmm_y:.4f} | HMM_XY={c_hmm_xy:.4f}"
        )

    r05 = res_sig[0.5]
    r15 = res_sig[1.5]
    hold = (
        (r15["ewma_xy"] - r15["mem"] > 0.20)
        and (r15["ewma_xy"] - r15["ewma_y"] > 0.05)
        and (r15["hmm_xy"] - r15["hmm_y"] > 0.04)
        and (r05["ewma_y"] > r05["mem"])
        and (r05["ewma_y"] > r05["ewma_xy"])
    )
    snap = (
        (not hold)
        and (r15["ewma_xy"] > r15["ewma_y"])
        and (r15["hmm_xy"] > r15["hmm_y"])
        and (r15["ewma_xy"] > r15["mem"])
    )
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC2-4: {verdict}")
    return verdict


def score_qc2_5(C_tree: np.ndarray):
    print("\n" + "=" * 72)
    print("QC2-5: PRIOR-FREE CG-HSTS v2.0 vs STANDARD UCT & RANDOM (QUANTUM SHOTS)")
    print("=" * 72)
    C_star = float(np.max(C_tree))
    n_seeds = 100
    T = 128
    n_shots = 16

    reg_cg = np.empty(n_seeds)
    reg_uct = np.empty(n_seeds)
    reg_rnd = np.empty(n_seeds)
    b1_cg = np.empty(n_seeds)
    b1_uct = np.empty(n_seeds)
    b1_rnd = np.empty(n_seeds)

    for s in range(n_seeds):
        lc = qc.run_cg_hsts_v2(C_tree, T, n_shots, np.random.default_rng(25000 + s))
        lu = qc.run_standard_uct(C_tree, T, n_shots, np.random.default_rng(25500 + s))
        lr = qc.run_uniform_random(C_tree, T, n_shots, np.random.default_rng(26000 + s))
        reg_cg[s] = C_star - C_tree[lc]
        reg_uct[s] = C_star - C_tree[lu]
        reg_rnd[s] = C_star - C_tree[lr]
        b1_cg[s] = 1.0 if lc >= 128 else 0.0
        b1_uct[s] = 1.0 if lu >= 128 else 0.0
        b1_rnd[s] = 1.0 if lr >= 128 else 0.0

    m_cg, se_cg = float(np.mean(reg_cg)), float(np.std(reg_cg, ddof=1) / np.sqrt(n_seeds))
    m_uct, se_uct = float(np.mean(reg_uct)), float(np.std(reg_uct, ddof=1) / np.sqrt(n_seeds))
    m_rnd, se_rnd = float(np.mean(reg_rnd)), float(np.std(reg_rnd, ddof=1) / np.sqrt(n_seeds))
    diff_u = reg_uct - reg_cg
    t_stat = float(np.mean(diff_u) / (np.std(diff_u, ddof=1) / np.sqrt(n_seeds)))
    rate_cg = float(np.mean(b1_cg))
    rate_uct = float(np.mean(b1_uct))
    rate_rnd = float(np.mean(b1_rnd))

    print(f"  Global C* = {C_star:.6f} (max[0*] = {np.max(C_tree[:128]):.6f}, gap = {C_star - np.max(C_tree[:128]):.6f})")
    print(f"  Prior-Free CG-HSTS v2.0 : regret = {m_cg:.5f} +/- {se_cg:.5f} | [1*] rate = {100*rate_cg:5.1f}%")
    print(f"  Standard UCT (robust)   : regret = {m_uct:.5f} +/- {se_uct:.5f} | [1*] rate = {100*rate_uct:5.1f}%")
    print(f"  Uniform Random Search   : regret = {m_rnd:.5f} +/- {se_rnd:.5f} | [1*] rate = {100*rate_rnd:5.1f}%")
    print(f"  Paired diff (UCT - CG)  = {np.mean(diff_u):+.5f} | paired t = {t_stat:+.3f} (df={n_seeds-1})")

    hold = (
        (m_cg < 0.045)
        and (m_uct - m_cg > 0.0)
        and (t_stat > 2.0)
        and (m_rnd - m_cg > 0.03)
        and (rate_cg > 0.75)
    )
    snap = (not hold) and (m_cg < m_uct) and (m_cg < m_rnd)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT QC2-5: {verdict}")
    return verdict


def main():
    t0 = time.perf_counter()
    p_meas_list = (0.0, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.0)
    p_noise_list = (0.0, 0.02, 0.05, 0.10)
    hybrid_out = qc.run_hybrid_circuit_grid(p_meas_list, p_noise_list, n_circuits=40, depth=6, seed=202602)

    I_1q_t1, I_dfs_t1, C_tree = run_checks(hybrid_out)
    v1 = score_qc2_1(I_1q_t1, I_dfs_t1)
    v2 = score_qc2_2(hybrid_out, p_meas_list, p_noise_list)
    v3 = score_qc2_3()
    v4 = score_qc2_4()
    v5 = score_qc2_5(C_tree)
    dt = time.perf_counter() - t0

    verdicts = [v1, v2, v3, v4, v5]
    print("\n" + "=" * 72)
    print(
        f"BATCH QC2 SUMMARY: {verdicts.count('HOLD')} HELD, "
        f"{verdicts.count('SNAP')} SNAPPED, {verdicts.count('KILL')} KILLED | elapsed = {dt:.2f} s"
    )
    for i, v in enumerate(verdicts, 1):
        print(f"  QC2-{i}: {v}")
    print("=" * 72)


if __name__ == "__main__":
    main()
