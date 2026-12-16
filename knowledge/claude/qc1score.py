"""
qc1score.py — Pre-registered scoring script for Batch QC1.

Scores checks QC1-0a..QC1-0d and forecasts QC1-1..QC1-5 strictly against
knowledge/claude/predictions_qc1.md (SHA-256: a9cb09d0e185c5be...).

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import qc1core as qc


def random_density_matrix(dim: int, rng: np.random.Generator) -> np.ndarray:
    """Hilbert-Schmidt random density matrix via Ginibre ensemble."""
    G = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    rho = G @ G.conj().T
    return rho / np.trace(rho)


def run_checks():
    print("=" * 72)
    print("BATCH QC1 — DERIVABLE CHECKS (QC1-0a .. QC1-0d; NOT COUNTED)")
    print("=" * 72)

    # QC1-0a: Kraus completeness & bare T1/T2 invariance
    p_ad, g_coll_tau, p_z_ind = qc.idle_noise_params(100.0, 75.0, 0.4, 0.99)
    err_coll = qc.kraus_completeness_err(qc.kraus_coll_deph_3q(g_coll_tau))
    err_z = qc.kraus_completeness_err(qc.kraus_deph_1q(p_z_ind))
    err_ad = qc.kraus_completeness_err(qc.kraus_ad_1q(p_ad))
    err_dep = qc.kraus_completeness_err(qc.kraus_2q_depol(0.01))
    max_kerr = max(err_coll, err_z, err_ad, err_dep)

    # Bare 1-qubit coherence embedded in 3 qubits: |+00><+00| evolved for t = 400 us
    ket_plus00 = np.zeros(8, dtype=np.complex128)
    ket_plus00[0] = 1.0 / np.sqrt(2.0)  # |000>
    ket_plus00[4] = 1.0 / np.sqrt(2.0)  # |100>
    rho_plus00 = np.outer(ket_plus00, ket_plus00.conj())
    target_coh = 0.5 * np.exp(-400.0 / 75.0)
    max_t2_err = 0.0
    for rc in (0.0, 0.5, 0.99):
        rho_f = qc.apply_idle_3q(rho_plus00, 100.0, 75.0, 400.0, rc)
        rho_q0 = qc.partial_trace(rho_f, (2, 2, 2), keep=[0])
        coh = abs(rho_q0[0, 1])
        max_t2_err = max(max_t2_err, abs(coh - target_coh))

    pass_0a = (max_kerr < 1e-13) and (max_t2_err < 1e-12)
    print(
        f"QC1-0a: {'PASS' if pass_0a else 'FAIL'} | "
        f"Kraus max err={max_kerr:.3e} (<1e-13) | "
        f"bare T2(400us) max err={max_t2_err:.3e} (<1e-12)"
    )

    # QC1-0b: Exact collective-dephasing DFS vs GHZ rates at rho_corr=1, T1=inf, Tphi=75, t=75
    rho_dfs = np.outer(qc.KET_PLUS_L, qc.KET_PLUS_L.conj())
    rho_ghz = np.outer(qc.KET_GHZ, qc.KET_GHZ.conj())
    rho_dfs_f = qc.apply_idle_3q(rho_dfs, np.inf, 75.0, 75.0, 1.0)
    rho_ghz_f = qc.apply_idle_3q(rho_ghz, np.inf, 75.0, 75.0, 1.0)
    coh_dfs = 2.0 * abs(rho_dfs_f[4, 2])
    coh_ghz = 2.0 * abs(rho_ghz_f[0, 7])
    err_dfs = abs(coh_dfs - 1.0)
    err_ghz = abs(coh_ghz - np.exp(-9.0))
    pass_0b = (err_dfs < 1e-13) and (err_ghz < 1e-12)
    print(
        f"QC1-0b: {'PASS' if pass_0b else 'FAIL'} | "
        f"DFS coh={coh_dfs:.15f} (err={err_dfs:.3e}) | "
        f"GHZ coh={coh_ghz:.15e} (vs e^-9={np.exp(-9.0):.15e}, err={err_ghz:.3e})"
    )

    # QC1-0c: Exact 1-spectator ALIGN closed form vs 2D Gauss-Hermite
    pts_0c = [(0.5, 0.8, 0.3), (1.0, 0.95, 0.57), (1.5, 1.0, 0.9)]
    max_0c_err = 0.0
    for s, r, th in pts_0c:
        cf = qc.spectator_1a_closed_form(s, r, th, p_ro=0.02)
        q2 = qc.spectator_1a_quad2d(s, r, th, p_ro=0.02, n_gh=40)
        max_0c_err = max(max_0c_err, abs(cf - q2))
    pass_0c = max_0c_err < 1e-11
    print(
        f"QC1-0c: {'PASS' if pass_0c else 'FAIL'} | "
        f"1-spectator closed form vs 2D GH max err={max_0c_err:.3e} (<1e-11)"
    )

    # QC1-0d: v1.2 Theorem 12.2 Lyapunov inequality on 200 random 3-qubit states
    lyap = qc.sacr_adjoint_Q(**qc.SHERBROOKE, mode="D0")
    rng = np.random.default_rng(1202)
    violations = 0
    max_slack = -1e9
    for _ in range(200):
        rho = random_density_matrix(8, rng)
        v_in = qc.misalignment_V(rho)
        rho_out = qc.apply_sacr_cycle(rho, **qc.SHERBROOKE, mode="D0")
        v_out = qc.misalignment_V(rho_out)
        slack = v_out - (lyap["q_star"] * v_in + lyap["eta_star"])
        max_slack = max(max_slack, slack)
        if slack > 1e-12:
            violations += 1
    pass_0d = violations == 0
    print(
        f"QC1-0d: {'PASS' if pass_0d else 'FAIL'} | "
        f"Lyapunov violations={violations}/200 | max slack={max_slack:.3e} "
        f"(q*={lyap['q_star']:.6f}, eta*={lyap['eta_star']:.6f})"
    )


def score_qc1_1():
    print("\n" + "=" * 72)
    print("QC1-1: GHZ COLLAPSE vs K_+1 DFS SURVIVAL & NOISE CORRELATION THRESHOLD")
    print("=" * 72)

    rho_ghz = np.outer(qc.KET_GHZ, qc.KET_GHZ.conj())
    rho_dfs = np.outer(qc.KET_PLUS_L, qc.KET_PLUS_L.conj())

    rho_ghz_s = qc.apply_noiseless_v10_sense(rho_ghz)
    rho_dfs_s = qc.apply_noiseless_v10_sense(rho_dfs)
    coh_ghz_s = 2.0 * abs(rho_ghz_s[0, 7])
    coh_dfs_s = 2.0 * abs(rho_dfs_s[4, 2])
    print(f"Noiseless v1.0 SENSE: GHZ coh = {coh_ghz_s:.3e} | DFS coh = {coh_dfs_s:.15f}")

    # Pure dephasing T1=inf, Tphi=75us, t=75us (Gamma_1q * t = 1.0)
    rhos = (0.0, 0.25, 0.50, 0.75, 0.90, 0.99)
    max_err_dfs = 0.0
    max_err_ghz = 0.0
    boost_99 = None
    dfs_beats_at_0 = None
    print("  rho_corr | Gamma_DFS/G_1q (exact 2(1-r)) | Gamma_GHZ/G_1q (exact 3+6r) | T2_DFS/T2_1q")
    for rc in rhos:
        r_d = qc.apply_idle_3q(rho_dfs, np.inf, 75.0, 75.0, rc)
        r_g = qc.apply_idle_3q(rho_ghz, np.inf, 75.0, 75.0, rc)
        g_dfs = -np.log(2.0 * abs(r_d[4, 2]))  # since t/T2 = 1
        g_ghz = -np.log(2.0 * abs(r_g[0, 7]))
        ex_dfs = 2.0 * (1.0 - rc)
        ex_ghz = 3.0 + 6.0 * rc
        max_err_dfs = max(max_err_dfs, abs(g_dfs - ex_dfs))
        max_err_ghz = max(max_err_ghz, abs(g_ghz - ex_ghz))
        if rc == 0.0:
            dfs_beats_at_0 = g_dfs < 1.0
        if rc == 0.99:
            boost_99 = 1.0 / g_dfs
        print(
            f"  {rc:8.2f} | {g_dfs:13.8f} ({ex_dfs:10.6f}) | "
            f"{g_ghz:13.8f} ({ex_ghz:10.6f}) | {1.0/g_dfs:10.4f}x"
        )

    hold = (
        coh_ghz_s < 1e-12
        and coh_dfs_s > 1.0 - 1e-12
        and max_err_dfs < 1e-6
        and max_err_ghz < 1e-6
        and (not dfs_beats_at_0)
        and abs(boost_99 - 50.0) < 1e-4
    )
    snap = (
        coh_ghz_s < 1e-3
        and coh_dfs_s > 1.0 - 1e-3
        and max_err_dfs < 1e-3
        and max_err_ghz < 1e-3
        and (not dfs_beats_at_0)
    )
    kill = (coh_ghz_s > 0.01) or dfs_beats_at_0
    verdict = "HOLD" if hold else ("KILL" if kill else ("SNAP" if snap else "KILL"))
    print(f"QC1-1 max formula errs: DFS={max_err_dfs:.3e}, GHZ={max_err_ghz:.3e}, boost(0.99)={boost_99:.6f}x")
    print(f"--> VERDICT QC1-1: {verdict}")
    return verdict


def score_qc1_2():
    print("\n" + "=" * 72)
    print("QC1-2: EXACT CPTP LYAPUNOV (v1.2 THM 12.2) & v1.0 3% THRESHOLD TEST")
    print("=" * 72)

    # (a) 1-ancilla parity at Sherbrooke p2q = 0.01
    ly_1anc = qc.sacr_adjoint_Q(**qc.SHERBROOKE, mode="1anc")
    print(
        f"1-ancilla parity (p2q=0.01): q*_1anc={ly_1anc['q_star']:.6f}, "
        f"eta*_1anc={ly_1anc['eta_star']:.6f}, V_inf={ly_1anc['V_inf']:.6f}"
    )
    print(
        f"  diag(A_1anc) = {[round(float(x), 6) for x in ly_1anc['diag']]} "
        f"(diag_err={ly_1anc['diag_err']:.2e})"
    )

    # (b, c) Exact D0 pinching across p2q sweep
    p2qs = (0.0003, 0.001, 0.003, 0.01, 0.02, 0.03, 0.05)
    d0_res = {}
    print("  p2q     | eta*_D0    | q*_D0      | V_inf_D0   | 1 - V_inf  | cross_norm")
    for p2q in p2qs:
        params = dict(qc.SHERBROOKE)
        params["p2q"] = p2q
        r = qc.sacr_adjoint_Q(**params, mode="D0")
        d0_res[p2q] = r
        print(
            f"  {p2q:7.4f} | {r['eta_star']:10.6f} | {r['q_star']:10.6f} | "
            f"{r['V_inf']:10.6f} | {1.0 - r['V_inf']:10.6f} | {r['cross_norm']:.2e}"
        )

    r01 = d0_res[0.01]
    print(
        f"  diag(A_D0, p2q=0.01) = {[round(float(x), 6) for x in r01['diag']]} "
        f"(diag_err={r01['diag_err']:.2e})"
    )

    slope_ratio = (d0_res[0.05]["V_inf"] - d0_res[0.03]["V_inf"]) / (
        d0_res[0.03]["V_inf"] - d0_res[0.01]["V_inf"]
    )
    print(f"Slope ratio [V_inf(0.05)-V_inf(0.03)] / [V_inf(0.03)-V_inf(0.01)] = {slope_ratio:.6f}")

    c_a = 0.90 <= ly_1anc["q_star"] <= 0.99
    c_b = (
        0.0065 <= r01["eta_star"] <= 0.0105
        and 0.018 <= r01["q_star"] <= 0.055
        and 0.0068 <= r01["V_inf"] <= 0.0110
    )
    c_c = 0.80 <= slope_ratio <= 1.35

    hold = c_a and c_b and c_c
    kill = (ly_1anc["q_star"] < 0.5) or (slope_ratio > 3.0) or (r01["V_inf"] > 0.05)
    snap = (
        (ly_1anc["q_star"] > 0.85)
        and (0.5 <= slope_ratio <= 2.0)
        and (0.004 <= r01["V_inf"] <= 0.020)
    )
    verdict = "HOLD" if hold else ("KILL" if kill else ("SNAP" if snap else "KILL"))
    print(f"Clauses: (a)={c_a}, (b)={c_b}, (c)={c_c}")
    print(f"--> VERDICT QC1-2: {verdict}")
    return verdict


def score_qc1_3():
    print("\n" + "=" * 72)
    print("QC1-3: THE ALIGNMENT ILLUSION — 1-V(rho) vs TRUE LOGICAL I(Q:S) (100 CYCLES)")
    print("=" * 72)

    # Initial Bell states:
    # Bare 1-qubit: (|00> + |11>)/sqrt(2)
    ket_1q = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
    rho_1q = np.outer(ket_1q, ket_1q.conj())

    # 3-qubit DFS logical Bell state: (|0>_Q |100>_S + |1>_Q |010>_S)/sqrt(2)
    ket_qs = np.zeros(16, dtype=np.complex128)
    ket_qs[0 * 8 + 4] = 1.0 / np.sqrt(2.0)  # |0>_Q |100>_S
    ket_qs[1 * 8 + 2] = 1.0 / np.sqrt(2.0)  # |1>_Q |010>_S
    rho_dfs = np.outer(ket_qs, ket_qs.conj())
    rho_sacr = rho_dfs.copy()

    checkpoints = {0, 1, 5, 10, 25, 50, 75, 100}
    print("  cyc | t(us) | 1-V_SACR | 1-V_DFS  | I_SACR(bits) | I_DFS(bits) | I_1q(bits)")
    for c in range(101):
        if c in checkpoints:
            rho_S_sacr = qc.partial_trace(rho_sacr, (2, 8), keep=[1])
            rho_S_dfs = qc.partial_trace(rho_dfs, (2, 8), keep=[1])
            align_sacr = 1.0 - qc.misalignment_V(rho_S_sacr)
            align_dfs = 1.0 - qc.misalignment_V(rho_S_dfs)
            I_sacr = qc.mutual_info_QS(rho_sacr, 2, 8)
            I_dfs = qc.mutual_info_QS(rho_dfs, 2, 8)
            I_1q = qc.mutual_info_QS(rho_1q, 2, 2)
            print(
                f"  {c:3d} | {c*0.4:5.1f} | {align_sacr:8.6f} | {align_dfs:8.6f} | "
                f"{I_sacr:12.6f} | {I_dfs:11.6f} | {I_1q:10.6f}"
            )
        if c < 100:
            rho_1q = qc.apply_idle_1q(rho_1q, 100.0, 75.0, 0.4, has_ref_Q=True)
            rho_dfs = qc.apply_idle_3q(rho_dfs, 100.0, 75.0, 0.4, 0.99, has_ref_Q=True)
            rho_sacr = qc.apply_sacr_cycle(rho_sacr, **qc.SHERBROOKE, mode="D0", has_ref_Q=True)

    ratio = I_dfs / I_sacr if I_sacr > 0 else np.inf
    print(f"At 100 cycles (40 us): I_DFS/I_SACR = {ratio:.2f}x | 1-V_SACR = {align_sacr:.6f}")

    hold = (
        0.985 <= align_sacr <= 0.995
        and I_sacr < 0.08
        and 1.15 <= I_dfs <= 1.45
        and 0.65 <= I_1q <= 1.00
        and (I_dfs > I_1q > I_sacr)
        and (ratio > 15.0)
    )
    kill = (I_sacr > I_dfs) or (align_sacr < 0.90)
    snap = (align_sacr > 0.95) and (I_dfs > I_1q > I_sacr) and (ratio > 5.0)
    verdict = "HOLD" if hold else ("KILL" if kill else ("SNAP" if snap else "KILL"))
    print(f"--> VERDICT QC1-3: {verdict}")
    return verdict


def score_qc1_4():
    print("\n" + "=" * 72)
    print("QC1-4: SPECTATOR SENSE+ALIGN & ORTHOGONAL QUADRATURE SPLITTING CROSSOVER")
    print("=" * 72)

    # (a) Ka = 1 Y-spectator at sigma = 1.0
    print("(a) K_a = 1 Y-spectator (sigma = 1.0, p_ro = 0.02):")
    print("  rho  | theta*    | C0       | C_max    | I0       | I_max    | dI(bits) | infid_cut")
    res_a = {}
    for r in (0.0, 0.5, 0.8, 0.95, 1.0):
        opt = qc.spectator_1a_optimal(1.0, r, p_ro=0.02)
        dI = opt["I_max"] - opt["I0"]
        infid_cut = (opt["C_max"] - opt["C0"]) / (1.0 - opt["C0"])
        res_a[r] = (opt, dI, infid_cut)
        print(
            f"  {r:4.2f} | {opt['theta_star']:9.6f} | {opt['C0']:8.6f} | {opt['C_max']:8.6f} | "
            f"{opt['I0']:8.6f} | {opt['I_max']:8.6f} | {dI:+8.6f} | {100*infid_cut:6.2f}%"
        )

    # Misaligned feedback check: apply theta*(rho=0.95) when true rho=0
    th_95 = res_a[0.95][0]["theta_star"]
    C_mis = qc.spectator_1a_closed_form(1.0, 0.0, th_95, p_ro=0.02)
    I_mis = float(qc.bell_mi_from_coherence(C_mis))
    I0_1 = res_a[0.0][0]["I0"]
    hurt_0 = I0_1 - I_mis
    print(
        f"  Misaligned theta*(0.95)={th_95:.6f} applied at rho=0: "
        f"C={C_mis:.6f}, I={I_mis:.6f} (hurt = -{hurt_0:.6f} bits)"
    )

    # (b) Ka = 2, rho = 1.0: 1X+1Y vs 2Y across sigma
    print("\n(b) K_a = 2 (rho = 1.0, p_ro = 0.02): Bayes-optimal 1X+1Y vs 2Y:")
    print("  sigma | C0       | C_YY     | C_XY     | C_XY - C_YY | dI_XY - dI_YY")
    sigmas = (0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.8)
    c_yy_map = {}
    c_xy_map = {}
    for s in sigmas:
        c0 = np.exp(-0.5 * s ** 2)
        c_yy = qc.spectator_bayes_coherence(s, 1.0, ("Y", "Y"), p_ro=0.02)
        c_xy = qc.spectator_bayes_coherence(s, 1.0, ("X", "Y"), p_ro=0.02)
        c_yy_map[s] = c_yy
        c_xy_map[s] = c_xy
        dI_diff = float(qc.bell_mi_from_coherence(c_xy) - qc.bell_mi_from_coherence(c_yy))
        print(
            f"  {s:5.2f} | {c0:8.6f} | {c_yy:8.6f} | {c_xy:8.6f} | "
            f"{c_xy - c_yy:+11.6f} | {dI_diff:+13.6f}"
        )

    sigma_x = qc.bisect_sigma_crossover(rho=1.0, p_ro=0.02, lo=0.5, hi=1.5)
    print(f"  Bisected crossover sigma_x = {sigma_x:.8f}")

    dI_95 = res_a[0.95][1]
    infid_10 = res_a[1.0][2]
    clause_a = (0.125 <= dI_95 <= 0.138) and (infid_10 < 0.40) and (hurt_0 > 0.10)
    clause_b = (
        (c_yy_map[0.5] > c_xy_map[0.5])
        and (abs(c_xy_map[1.5] - 0.7049) <= 0.002)
        and (abs(c_yy_map[1.5] - 0.6399) <= 0.002)
        and (c_xy_map[1.5] > c_yy_map[1.5])
        and (0.85 <= sigma_x <= 1.35)
    )
    hold = clause_a and clause_b
    kill = (
        (c_yy_map[1.5] > c_xy_map[1.5])
        or (c_xy_map[0.5] > c_yy_map[0.5])
        or not (0.12 <= dI_95 <= 0.145)
    )
    snap = clause_a and (c_yy_map[0.5] > c_xy_map[0.5]) and (c_xy_map[1.5] > c_yy_map[1.5]) and (0.5 <= sigma_x <= 1.8)
    verdict = "HOLD" if hold else ("KILL" if kill else ("SNAP" if snap else "KILL"))
    print(f"Clauses: (a)={clause_a}, (b)={clause_b}")
    print(f"--> VERDICT QC1-4: {verdict}")
    return verdict


def score_qc1_5():
    print("\n" + "=" * 72)
    print("QC1-5: FINITE-SAMPLE COTTON SCHUR DAMPING ON BINARY-CALIBRATED ALIGN")
    print("=" * 72)

    gammas_coarse = np.round(np.arange(0.0, 1.5001, 0.05), 4)
    cases = [
        (0.35, 16, 15001),
        (0.35, 32, 15002),
        (0.35, 100, 15003),
        (0.70, 16, 15004),
        (0.95, 16, 15005),
    ]
    results = {}
    print("  rho  |  M  | dI(g=1.0) +/- SE    | g* (fine) | dI(g*) +/- SE       | max|ImZ| | negFrac")
    for rho, M, seed in cases:
        res_c = qc.calibrate_and_eval_qc15(rho, M, gammas_coarse, sigma=1.0, p_ro=0.02, Ka=4, S_mc=2500, seed=seed)
        idx_1 = int(np.argmin(np.abs(gammas_coarse - 1.0)))
        dI_1 = res_c["mean_dI"][idx_1]
        se_1 = res_c["se_dI"][idx_1]

        # Fine grid around coarse argmax using the EXACT same training draws (same seed)
        i_best_c = int(np.argmax(res_c["mean_dI"]))
        g_c = gammas_coarse[i_best_c]
        lo = max(0.0, g_c - 0.08)
        hi = min(1.5, g_c + 0.08)
        gammas_fine = np.linspace(lo, hi, 33)
        res_f = qc.calibrate_and_eval_qc15(rho, M, gammas_fine, sigma=1.0, p_ro=0.02, Ka=4, S_mc=2500, seed=seed)
        i_best_f = int(np.argmax(res_f["mean_dI"]))
        g_star = float(gammas_fine[i_best_f])
        dI_star = float(res_f["mean_dI"][i_best_f])
        se_star = float(res_f["se_dI"][i_best_f])

        results[(rho, M)] = {
            "dI_1": dI_1,
            "se_1": se_1,
            "g_star": g_star,
            "dI_star": dI_star,
            "se_star": se_star,
            "g_coarse": float(g_c),
            "dI_coarse": float(res_c["mean_dI"][i_best_c]),
        }
        print(
            f"  {rho:4.2f} | {M:3d} | {dI_1:+9.5f} +/- {se_1:.5f} | "
            f"{g_star:9.4f} | {dI_star:+9.5f} +/- {se_star:.5f} | "
            f"{res_c['max_imag']:.1e} | {res_c['neg_frac_max']:.4f}"
        )

    r35_16 = results[(0.35, 16)]
    g_M16 = r35_16["g_star"]
    g_M32 = results[(0.35, 32)]["g_star"]
    g_M100 = results[(0.35, 100)]["g_star"]
    g_r70 = results[(0.70, 16)]["g_star"]
    g_r95 = results[(0.95, 16)]["g_star"]

    mono_M = (g_M16 < g_M32) and (g_M32 < g_M100)
    mono_rho = (g_M16 < g_r70) and (g_r70 < g_r95)

    hold = (
        (r35_16["dI_1"] < -0.04)
        and (r35_16["dI_star"] > 0.002)
        and (0.10 <= g_M16 <= 0.50)
        and mono_M
        and mono_rho
    )
    kill = (r35_16["dI_1"] >= 0.0) or (r35_16["dI_star"] <= 0.0)
    snap = (
        (r35_16["dI_1"] < 0.0)
        and (r35_16["dI_star"] > 0.0)
        and (0.0 < g_M16 < 0.80)
        and (mono_M or mono_rho)
    )
    verdict = "HOLD" if hold else ("KILL" if kill else ("SNAP" if snap else "KILL"))
    print(
        f"Monotonicity: g*(M): {g_M16:.4f} -> {g_M32:.4f} -> {g_M100:.4f} ({mono_M}) | "
        f"g*(rho): {g_M16:.4f} -> {g_r70:.4f} -> {g_r95:.4f} ({mono_rho})"
    )
    print(f"--> VERDICT QC1-5: {verdict}")
    return verdict


def main():
    t0 = time.perf_counter()
    run_checks()
    v1 = score_qc1_1()
    v2 = score_qc1_2()
    v3 = score_qc1_3()
    v4 = score_qc1_4()
    v5 = score_qc1_5()
    dt = time.perf_counter() - t0

    verdicts = [v1, v2, v3, v4, v5]
    n_hold = verdicts.count("HOLD")
    n_snap = verdicts.count("SNAP")
    n_kill = verdicts.count("KILL")
    print("\n" + "=" * 72)
    print(f"BATCH QC1 SUMMARY: {n_hold} HELD, {n_snap} SNAPPED, {n_kill} KILLED | elapsed = {dt:.2f} s")
    for i, v in enumerate(verdicts, 1):
        print(f"  QC1-{i}: {v}")
    print("=" * 72)


if __name__ == "__main__":
    main()
