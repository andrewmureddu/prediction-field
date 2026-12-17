"""
alscore.py — Pre-registered scoring script for Batch AL (MP2).

Scores checks AL0a..AL0d and forecasts AL1..AL5 strictly against
knowledge/claude/predictions_gauss_al.md (SHA-256: 122c4f6c63bae375...).
Every forecast uses a 100% MECE HOLD / SNAP / KILL partition.

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import alcore as al


def run_checks():
    print("=" * 72)
    print("BATCH AL (MP2) — DERIVABLE CHECKS (AL0a .. AL0d; NOT COUNTED)")
    print("=" * 72)

    # AL0a: Mixed-monitoring closed-form fixed point & purity
    max_ss_err = 0.0
    max_pur_err = 0.0
    for lam in (0.0, 0.25, 0.50, 0.75, 1.0):
        V = al.evolve_cov([40.0], lam=lam, omega=1.0, nbar=0.0, kind="hom", alpha=0.0, eta_d=1.0)[0]
        _, _, _, Vss_cf = al.mixed_ss_cf(lam, 1.0)
        max_ss_err = max(max_ss_err, float(np.max(np.abs(V[2:, 2:] - Vss_cf))))
        max_pur_err = max(max_pur_err, al.purity_err(V))
    pass_0a = (max_ss_err < 1e-10) and (max_pur_err < 1e-11)
    print(
        f"AL0a: {'PASS' if pass_0a else 'FAIL'} | V_SS(40) vs CF max err={max_ss_err:.3e} (<1e-10) | "
        f"purity err={max_pur_err:.3e} (<1e-11)"
    )

    # AL0b: Separation identity at g_fb=0 & physicality at g_fb > 0
    ts = np.linspace(0.5, 10.0, 20)
    _, _, V_sum0 = al.evolve_kalman_feedback(ts, g_fb=0.0, lam=0.0, omega=1.0)
    V_un_ref = al.evolve_cov(ts, lam=0.0, omega=1.0, kind="un")
    sep_err = float(np.max(np.abs(V_sum0 - V_un_ref)))

    min_nu = 1e9
    max_qq_err = 0.0
    c0 = float(np.cosh(2.0 * al.R0))
    Vqq_ref = c0 * np.eye(2)
    for g in (0.5, 2.0, 10.0):
        _, _, Vfb = al.evolve_kalman_feedback([5.0], g_fb=g, lam=0.0, omega=1.0)
        nu1, _ = al.symp_eigs_2mode(Vfb[0])
        min_nu = min(min_nu, nu1)
        max_qq_err = max(max_qq_err, float(np.max(np.abs(Vfb[0, :2, :2] - Vqq_ref))))
    pass_0b = (sep_err < 1e-11) and (min_nu >= 1.0 - 1e-11) and (max_qq_err < 1e-12)
    print(
        f"AL0b: {'PASS' if pass_0b else 'FAIL'} | g=0 sum err={sep_err:.3e} (<1e-11) | "
        f"min_nu={min_nu:.12f} | V_QQ err={max_qq_err:.3e}"
    )

    # AL0c: Wiseman-Milburn exact Riccati identity at g_WM* = v / v_eff
    max_wm_err = 0.0
    for eta_d, nbar in [(1.0, 0.0), (0.5, 0.0), (0.25, 0.0), (0.5, 1.0)]:
        v = 2.0 * nbar + 1.0
        veff = 2.0 * nbar + 1.0 / eta_d
        g_star = v / veff
        V_wm = al.evolve_wm_peraser(5.0, g_star, eta_d, nbar=nbar, omega=1.0)
        V_c = al.evolve_cov([5.0], lam=0.0, omega=1.0, nbar=nbar, kind="hom", alpha=0.5 * np.pi, eta_d=eta_d)[0]
        max_wm_err = max(max_wm_err, float(np.max(np.abs(V_wm - V_c))))
    pass_0c = max_wm_err < 1e-11
    print(f"AL0c: {'PASS' if pass_0c else 'FAIL'} | ||V_WM(g*) - V_c||_inf max err={max_wm_err:.3e} (<1e-11)")

    # AL0d: Drifting-frequency exact oracle z-stream whitening
    y_str, omegas = al.simulate_drifting_stream(N=1000, dt=0.1, lam=0.1, n_traj=50, seed=4304)
    _, _, z_ora, nll_ora = al.run_kalman_filter_stream(y_str, omegas, dt=0.1, lam=0.1)
    z_post = z_ora[:, 50:]
    z_mean = float(np.mean(z_post))
    z_var = float(np.var(z_post))
    z_lag1 = float(np.mean(z_post[:, :-1] * z_post[:, 1:]) / z_var)
    pass_0d = (abs(z_mean) < 0.02) and (abs(z_var - 1.0) < 0.03) and (abs(z_lag1) < 0.02)
    print(
        f"AL0d: {'PASS' if pass_0d else 'FAIL'} | oracle z-stream mean={z_mean:+.5f}, "
        f"var={z_var:.5f}, lag1={z_lag1:+.5f}"
    )
    return y_str, omegas, nll_ora


def score_al1():
    print("\n" + "=" * 72)
    print("AL1: CONTINUOUS MIXED MONITORING (lambda in [0, 1], omega=1, nbar=0, eta_d=1)")
    print("=" * 72)
    lams = (0.0, 0.25, 0.50, 0.75, 0.90, 1.0)
    t_scr = {}
    t_crs = {}
    print("  lambda | a*(lam,1) | t_screen(a=0) | t_cross(a=0)  | min_Delta(<=40)")
    for lam in lams:
        a_cf, _, _, _ = al.mixed_ss_cf(lam, 1.0)
        ts = al.find_t_screen_al(lam, omega=1.0, alpha=0.0)
        tc, md = al.find_t_cross_al(lam, omega=1.0, alpha=0.0, t_max=40.0)
        t_scr[lam] = ts
        t_crs[lam] = (tc, md)
        tc_s = f"{tc:13.6f}" if tc is not None else "    no cross "
        print(f"  {lam:6.2f} | {a_cf:9.6f} | {ts:13.6f} | {tc_s} | {md:+15.6f}")

    # Check alpha = pi/2 (broken p-eraser) at t = 10
    print("\n  p-eraser check at t = 10.0 (alpha=pi/2 vs alpha=0):")
    ic_p = {}
    ic_x = {}
    for lam in (0.0, 0.25, 0.50, 1.0):
        vp = al.evolve_cov([10.0], lam=lam, omega=1.0, kind="hom", alpha=0.5 * np.pi)[0]
        vx = al.evolve_cov([10.0], lam=lam, omega=1.0, kind="hom", alpha=0.0)[0]
        ic_p[lam] = al.I_QS(vp)
        ic_x[lam] = al.I_QS(vx)
        print(f"    lambda={lam:4.2f}: I_c(a=pi/2) = {ic_p[lam]:.6f} | I_c(a=0) = {ic_x[lam]:.6f}")

    scr_vals = [t_scr[l] for l in lams]
    scr_dec = all(scr_vals[i] > scr_vals[i + 1] for i in range(len(scr_vals) - 1))

    lams_lt1 = (0.0, 0.25, 0.50, 0.75, 0.90)
    crs_lt1 = [t_crs[l][0] for l in lams_lt1]
    all_fin = all(v is not None for v in crs_lt1)
    crs_inc_all = all_fin and all(crs_lt1[i] < crs_lt1[i + 1] for i in range(len(crs_lt1) - 1))
    crs_inc_75 = all(v is not None for v in crs_lt1[:4]) and all(crs_lt1[i] < crs_lt1[i + 1] for i in range(3))
    no_cross_1 = (t_crs[1.0][0] is None) and (t_crs[1.0][1] > 0.0)

    c_a = scr_dec and (3.9 <= t_scr[1.0] <= 4.6)
    c_b = crs_inc_all and (crs_lt1[-1] > 2.5) and no_cross_1
    c_c = (ic_p[0.25] < 1.50) and (ic_p[0.50] < 1.50) and (ic_p[0.25] > ic_x[0.25]) and (ic_p[0.50] > ic_x[0.50])

    hold = c_a and c_b and c_c
    snap = (not hold) and scr_dec and crs_inc_75 and no_cross_1 and (ic_p[0.50] < 1.85)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT AL1: {verdict}")
    return verdict


def score_al2():
    print("\n" + "=" * 72)
    print("AL2: KALMAN-BUCY COLD-DAMPING SEPARATION & COOLING-VS-ENTANGLEMENT PARADOX")
    print("=" * 72)
    gs = (0.0, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0)
    Vc0 = None
    energies = []
    I_fbs = []
    max_vc_diff = 0.0
    print("  g_fb  | E_S=Tr(V_SS)/2 | I_un^fb(5) | I_c(5)   | ||Vc - Vc(0)||_inf")
    for g in gs:
        Vcs, _, Vfbs = al.evolve_kalman_feedback([5.0], g_fb=g, lam=0.0, omega=1.0, alpha=0.0)
        Vc, Vfb = Vcs[0], Vfbs[0]
        if Vc0 is None:
            Vc0 = Vc.copy()
        diff = float(np.max(np.abs(Vc - Vc0)))
        max_vc_diff = max(max_vc_diff, diff)
        en = 0.5 * (Vfb[2, 2] + Vfb[3, 3])
        ifb = al.I_QS(Vfb)
        ic = al.I_QS(Vc)
        energies.append(en)
        I_fbs.append(ifb)
        print(f"  {g:5.1f} | {en:14.6f} | {ifb:10.6f} | {ic:8.6f} | {diff:.3e}")

    sep_ok = max_vc_diff < 1e-12
    cool_mono = all(energies[i] > energies[i + 1] for i in range(len(energies) - 1))
    cool_20 = (energies[-1] < 1.25) and (energies[0] > 3.5)
    all_below_open = all(I_fbs[i] < I_fbs[0] for i in range(1, len(I_fbs)))
    ic5 = al.I_QS(Vc0)
    drop_ratio = I_fbs[0] / I_fbs[-1]
    print(f"  Open-loop I_un(5) = {I_fbs[0]:.6f} vs cooled I_un(5; g=20) = {I_fbs[-1]:.6f} (ratio = {drop_ratio:.2f}x)")

    hold = sep_ok and cool_mono and cool_20 and all_below_open and (I_fbs[-1] < 0.06) and (drop_ratio > 6.0) and (I_fbs[-1] <= ic5 + 1e-6)
    snap = (not hold) and sep_ok and cool_20 and (I_fbs[-1] < 0.5 * I_fbs[0])
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT AL2: {verdict}")
    return verdict


def score_al3():
    print("\n" + "=" * 72)
    print("AL3: OPTIMAL COTTON-DAMPED WISEMAN-MILBURN DIRECT p-ERASER FEEDBACK (t=5)")
    print("=" * 72)
    cases = [(1.0, 0.0), (0.5, 0.0), (0.25, 0.0), (0.5, 1.0)]
    max_g_err = 0.0
    max_gap = 0.0
    res = {}
    print("  (eta_d, nbar) | g_WM*  | g*_num   | I(g=0)   | I(g=1)   | I(g*)    | I_c(5)   | gap")
    for eta_d, nbar in cases:
        v = 2.0 * nbar + 1.0
        veff = 2.0 * nbar + 1.0 / eta_d
        g_cf = v / veff
        I0 = al.I_QS(al.evolve_wm_peraser(5.0, 0.0, eta_d, nbar=nbar, omega=1.0))
        I1 = al.I_QS(al.evolve_wm_peraser(5.0, 1.0, eta_d, nbar=nbar, omega=1.0))
        Vc = al.evolve_cov([5.0], lam=0.0, omega=1.0, nbar=nbar, kind="hom", alpha=0.5 * np.pi, eta_d=eta_d)[0]
        Ic = al.I_QS(Vc)

        g_num, I_best = al.golden_max(lambda g: al.I_QS(al.evolve_wm_peraser(5.0, g, eta_d, nbar=nbar, omega=1.0)), 0.0, 1.4, tol=1e-9)
        gap = abs(I_best - Ic)
        max_g_err = max(max_g_err, abs(g_num - g_cf))
        max_gap = max(max_gap, gap)
        res[(eta_d, nbar)] = (g_cf, g_num, I0, I1, I_best, Ic)
        print(
            f"  ({eta_d:4.2f}, {nbar:4.1f})  | {g_cf:6.3f} | {g_num:8.6f} | "
            f"{I0:8.5f} | {I1:8.5f} | {I_best:8.5f} | {Ic:8.5f} | {gap:.2e}"
        )

    _, _, I0_50, I1_50, Ib_50, _ = res[(0.5, 0.0)]
    _, _, I0_25, I1_25, Ib_25, _ = res[(0.25, 0.0)]

    c_a = (max_g_err < 1e-4) and (max_gap < 1e-11)
    c_b = (abs(I1_50 - I0_50) < 1e-12) and (Ib_50 - I0_50 > 0.20)
    c_c = (I0_25 - I1_25 > 0.25) and (Ib_25 - I0_25 > 0.08)

    hold = c_a and c_b and c_c
    snap = (not hold) and (max_g_err < 1e-2) and (max_gap < 1e-8) and (I1_50 <= I0_50 + 1e-11) and (I1_25 < I0_25)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT AL3: {verdict}")
    return verdict


def score_al4(y_str: np.ndarray, omegas: np.ndarray, nll_ora: np.ndarray):
    print("\n" + "=" * 72)
    print("AL4: LIVE MICROPREDICTION CROWD vs MISSPECIFIED RICCATI & COTTON RLS-AR(8)")
    print("=" * 72)
    burn = 50
    ora_per_t = np.mean(nll_ora[:, burn:], axis=1)  # (n_traj,)

    # Static misspecified Riccati (omega_hat = 1.0)
    _, _, _, nll_stat = al.run_kalman_filter_stream(y_str, np.ones(y_str.shape[1]), dt=0.1, lam=0.1)
    stat_ex = np.mean(nll_stat[:, burn:], axis=1) - ora_per_t

    # Live 7-crawler Microprediction Crowd
    pool = (0.2, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0)
    nll_crowd = al.run_microprediction_crowd(y_str, pool, dt=0.1, lam=0.1, beta=0.96)
    crowd_ex = np.mean(nll_crowd[:, burn:], axis=1) - ora_per_t

    # Model-free RLS-AR(8) across Cotton gammas
    gammas = np.round(np.arange(0.1, 1.001, 0.05), 3)
    nll_rls, nll_mem = al.run_rls_ar_stream(y_str, gammas, p_lag=8, lam_rls=0.985, beta_v=0.96, burn=burn)
    rls_ex = nll_rls - ora_per_t[None, :]
    mem_ex = nll_mem - ora_per_t

    i_g1 = int(np.argmin(np.abs(gammas - 1.0)))
    rls_means = np.mean(rls_ex, axis=1)
    i_best = int(np.argmax(-rls_means))
    g_best = float(gammas[i_best])

    m_stat, se_stat = float(np.mean(stat_ex)), float(np.std(stat_ex, ddof=1) / np.sqrt(len(stat_ex)))
    m_crwd, se_crwd = float(np.mean(crowd_ex)), float(np.std(crowd_ex, ddof=1) / np.sqrt(len(crowd_ex)))
    m_rls1, se_rls1 = float(np.mean(rls_ex[i_g1])), float(np.std(rls_ex[i_g1], ddof=1) / np.sqrt(len(stat_ex)))
    m_rlsb, se_rlsb = float(np.mean(rls_ex[i_best])), float(np.std(rls_ex[i_best], ddof=1) / np.sqrt(len(stat_ex)))
    m_mem, se_mem = float(np.mean(mem_ex)), float(np.std(mem_ex, ddof=1) / np.sqrt(len(stat_ex)))

    diff_sc = stat_ex - crowd_ex
    t_sc = float(np.mean(diff_sc) / (np.std(diff_sc, ddof=1) / np.sqrt(len(diff_sc))))
    cut_crowd = 1.0 - m_crwd / m_stat
    cut_rls_vs_mem = 1.0 - m_rlsb / m_mem

    print(f"  Oracle time-varying NLL   = {np.mean(ora_per_t):.5f} nats/step (excess = 0.00000)")
    print(f"  Static Riccati (w=1.0)    : excess = {m_stat:.5f} +/- {se_stat:.5f} nats/step")
    print(f"  Live 7-Crawler Crowd      : excess = {m_crwd:.5f} +/- {se_crwd:.5f} nats/step (cut vs static = {100*cut_crowd:.1f}%, t={t_sc:+.2f})")
    print(f"  RLS-AR(8) undamped (g=1)  : excess = {m_rls1:.5f} +/- {se_rls1:.5f} nats/step")
    print(f"  RLS-AR(8) Cotton (g={g_best:.2f}): excess = {m_rlsb:.5f} +/- {se_rlsb:.5f} nats/step (cut vs mem = {100*cut_rls_vs_mem:.1f}%)")
    print(f"  Memoryless baseline       : excess = {m_mem:.5f} +/- {se_mem:.5f} nats/step")

    c_a = m_stat > 0.015
    c_b = (cut_crowd > 0.40) and (t_sc > 5.0) and (m_crwd < m_rls1) and (m_crwd < m_rlsb)
    c_c = (g_best < 1.0) and (m_rlsb < m_rls1) and (cut_rls_vs_mem > 0.50)

    hold = c_a and c_b and c_c
    snap = (not hold) and (m_crwd < m_stat) and (t_sc > 2.0) and (m_rlsb < m_rls1) and (m_rlsb < m_mem)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT AL4: {verdict}")
    return verdict


def score_al5():
    print("\n" + "=" * 72)
    print("AL5: ONLINE JAMES-STEIN / COTTON EWMA ADAPTIVE FEEDBACK ON THERMAL BURST")
    print("=" * 72)
    out = al.run_al5_thermal_burst(n_traj=200, beta=0.96, eta_d=0.4, omega=1.0, dt=0.005, seed=4305)
    b = out["baselines"]
    print(f"  Omniscient best constant gain g_const* = {out['g_const_star']:.6f}")
    print("  Controller               | I(Q:S(T)) [bits]")
    for k, v in b.items():
        print(f"  {k:24s} | {v:.6f}")
    print(
        f"  ONLINE JS/Cotton (b=0.96)| {out['I_online_mean']:.6f} +/- {out['I_online_se']:.6f} "
        f"(D_tot={out['D_online_mean']:.4f}, g_cold={out['g_mean_cold']:.3f} -> g_hot={out['g_mean_hot_end']:.3f})"
    )

    I_fgt = b["forget (g=0.00)"]
    I_nv = b["naive  (g=1.00)"]
    I_hot = b["hot    (g=0.88)"]
    I_cld = b["cold   (g=0.40)"]
    I_cst = b["best_const (0.618)"]
    I_ora = b["oracle (0.40->0.88)"]
    I_on = out["I_online_mean"]

    diff_arr = out["I_online_arr"] - I_cst
    t_stat = float(np.mean(diff_arr) / (np.std(diff_arr, ddof=1) / np.sqrt(len(diff_arr))))
    rec_frac = (I_on - I_cst) / (I_ora - I_cst)
    print(
        f"  Margin vs omniscient best_const: {I_on - I_cst:+.6f} bits (t={t_stat:+.2f}) | "
        f"Oracle-excess recovery = {100*rec_frac:.1f}%"
    )

    strict_order = I_ora > I_on > I_cst > I_cld > I_hot > I_nv > I_fgt
    beats_all = I_on > max(I_fgt, I_nv, I_hot, I_cld, I_cst)

    hold = strict_order and (I_on - I_cst >= 0.03) and (t_stat > 5.0) and (rec_frac > 0.65)
    snap = (not hold) and beats_all and (t_stat > 2.0)
    verdict = "HOLD" if hold else ("SNAP" if snap else "KILL")
    print(f"--> VERDICT AL5: {verdict}")
    return verdict


def main():
    t0 = time.perf_counter()
    y_str, omegas, nll_ora = run_checks()
    v1 = score_al1()
    v2 = score_al2()
    v3 = score_al3()
    v4 = score_al4(y_str, omegas, nll_ora)
    v5 = score_al5()
    dt = time.perf_counter() - t0

    verdicts = [v1, v2, v3, v4, v5]
    print("\n" + "=" * 72)
    print(
        f"BATCH AL (MP2) SUMMARY: {verdicts.count('HOLD')} HELD, "
        f"{verdicts.count('SNAP')} SNAPPED, {verdicts.count('KILL')} KILLED | elapsed = {dt:.2f} s"
    )
    for i, v in enumerate(verdicts, 1):
        print(f"  AL{i}: {v}")
    print("=" * 72)


if __name__ == "__main__":
    main()
