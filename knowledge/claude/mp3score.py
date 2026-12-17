"""
Pre-registered scoring script for Batch MP3.
Scores checks MP3-0a..MP3-0d and forecasts MP3-1..MP3-5 strictly against
knowledge/claude/predictions_mp3.md (SHA-256 fe6ec03f1bd84289..., commit 1c2488d).
Pure NumPy + stdlib only.
Author: Gemini 4 Neon (Antigravity), 2026-12-17.
"""
import hashlib
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mp3core as mp3


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_checks():
    print("=" * 78)
    print("DERIVABLE CHECKS (MP3-0a .. MP3-0d, not counted in scorecard)")
    print("=" * 78)

    # MP3-0a: Double-integrator SQL scaling & exchange ratio kappa_max = 3 at R=1000, n=2
    h0 = mp3.harvest_bits(0.0, 0.0)
    R_test = 1000.0
    r_test = R_test / 2.0
    dh_dri, dh_dR = mp3.harvest_partials(r_test, R_test)
    kappa_num = (-R_test * dh_dR) / (r_test * dh_dri)
    c0a = (h0 == 0.0) and (2.7 <= kappa_num <= 3.3)
    print(f"MP3-0a: h(0,0)={h0:.1e}, R=1000 n=2: r_i*dh/dr_i={r_test*dh_dri:+.6e}, "
          f"R*dh/dR={R_test*dh_dR:+.6e}, kappa={kappa_num:.6f} (target [2.7, 3.3]) -> "
          f"{'PASS' if c0a else 'FAIL'}")

    # MP3-0b: Exact z-stream sawtooth identity on N=200 static-QND covariance (sigma2_theta=5, m=8)
    N_ep, m_chk, s2 = 200, 8, 5.0
    D = s2 * np.ones((N_ep, N_ep), dtype=float) + np.eye(N_ep, dtype=float)
    A = np.eye(N_ep, dtype=float)
    for k in range(1, N_ep):
        L = min(k, m_chk)
        a_L = (L * s2) / (1.0 + L * s2)
        A[k, k - L:k] = -a_L / float(L)
    C_e = A @ D @ A.T
    rhos_th, var_th = mp3.sawtooth_theory_rho(m_chk, sigma2_theta=s2, max_lag=20)
    k_ref = 150
    max_err_0b = abs(float(C_e[k_ref, k_ref]) - var_th)
    for ell in range(1, 21):
        rho_num = float(C_e[k_ref, k_ref - ell]) / math.sqrt(float(C_e[k_ref, k_ref] * C_e[k_ref - ell, k_ref - ell]))
        max_err_0b = max(max_err_0b, abs(rho_num - float(rhos_th[ell])))
    c0b = max_err_0b < 1e-13
    print(f"MP3-0b: exact 200x200 sawtooth max |rho_num - rho_th| (m=8, l=1..20) = "
          f"{max_err_0b:.3e} (< 1e-13) -> {'PASS' if c0b else 'FAIL'}")

    # MP3-0c: Student-t4 population covariance (200k draws) & 2D (t1, Q_perp) quadrature moments
    Sig = mp3.build_crawler_cov()
    L_s = np.linalg.cholesky(Sig)
    rng_c = np.random.default_rng(202630)
    U_big = mp3.sample_multivariate_t(L_s, 200000, 1, df=4.0, rng=rng_c)[0]
    S_emp = (U_big.T @ U_big) / 200000.0
    rel_frob = float(np.linalg.norm(S_emp - Sig, "fro") / np.linalg.norm(Sig, "fro"))

    max_m_err = 0.0
    max_v_err = 0.0
    for M_q in (35, 50, 80, 160):
        res_q = mp3.exact_jensen_shift_2d(M_q, N=20, T=2.0, r0=0.8)
        max_m_err = max(max_m_err, res_q["mean_err"])
        max_v_err = max(max_v_err, res_q["var_err"])
    c0c = (rel_frob < 0.03) and (max_m_err < 1e-11) and (max_v_err < 1e-11)
    print(f"MP3-0c: t4 200k cov rel_Frob={rel_frob:.5f} (< 0.03), "
          f"2D quad max mean_err={max_m_err:.3e}, max var_err={max_v_err:.3e} (< 1e-11) -> "
          f"{'PASS' if c0c else 'FAIL'}")

    # MP3-0d: Exact Pigouvian Nash verification at n=2
    R_soc2, _ = mp3.find_social_optimum(2)
    ctax2 = mp3.pigouvian_tax(2, R_soc2)
    R_nash2_tax, _, _, _ = mp3.find_nash_equilibrium(2, c_tax=ctax2, R_min=0.05, R_max=100.0, n_scan=60)
    err_0d = abs(R_nash2_tax - R_soc2) if R_nash2_tax is not None else float("inf")
    c0d = err_0d < 1e-4
    print(f"MP3-0d: n=2 R_soc={R_soc2:.8f}, c_tax*={ctax2:.8f}, R_Nash(tax)={R_nash2_tax:.8f}, "
          f"|diff|={err_0d:.3e} (< 1e-4) -> {'PASS' if c0d else 'FAIL'}")
    return {"MP3-0a": c0a, "MP3-0b": c0b, "MP3-0c": c0c, "MP3-0d": c0d}


def run_mp3_1_and_2():
    print("\n" + "=" * 78)
    print("MP3-1 & MP3-2: Continuous Quantum Observation Commons, Pigouvian Tax & Broadcast")
    print("=" * 78)

    # First check h(1e4, 1e4) for n=1
    h_1e4 = mp3.harvest_bits(1e4, 1e4)
    print(f"n=1 asymptotic harvest check: h(1e4, 1e4) = {h_1e4:.6f} bits (< 0.05 required)")

    results = {}
    print(f"\n{'n':>2} {'R_soc':>10} {'h_soc':>10} {'R_Nash':>12} {'h_Nash':>10} {'Theta_Q':>9} "
          f"{'c_tax*':>10} {'R_Nash_tax':>10} {'h_tax/hsoc':>10} {'h_bc/hsoc':>10}")

    R_soc1, h_bc = mp3.find_social_optimum(1)

    for n in (1, 2, 3, 4):
        R_soc, h_soc = (R_soc1, h_bc) if n == 1 else mp3.find_social_optimum(n)
        R_nash, h_nash, min_g, R_min_g = mp3.find_nash_equilibrium(n, c_tax=0.0, R_min=0.1, R_max=1e4, n_scan=80)
        theta_q = (R_nash / R_soc) if R_nash is not None else float("inf")

        c_tax = mp3.pigouvian_tax(n, R_soc)
        if n == 1:
            R_ntax, h_ntax = R_soc, h_soc
        else:
            R_ntax, h_ntax, _, _ = mp3.find_nash_equilibrium(n, c_tax=c_tax, R_min=0.05, R_max=500.0, n_scan=80)

        recov = (h_ntax / h_soc) if h_ntax is not None else 0.0
        bc_ratio = h_bc / h_soc

        results[n] = {
            "R_soc": R_soc, "h_soc": h_soc,
            "R_nash": R_nash, "h_nash": h_nash, "theta_q": theta_q,
            "min_g": min_g, "R_min_g": R_min_g,
            "c_tax": c_tax, "R_ntax": R_ntax, "h_ntax": h_ntax,
            "recov": recov, "bc_ratio": bc_ratio,
        }
        rn_s = f"{R_nash:12.6f}" if R_nash is not None else "     RUNAWAY"
        hn_s = f"{h_nash:10.6f}" if h_nash is not None else "    -> 0.0"
        th_s = f"{theta_q:9.4f}" if math.isfinite(theta_q) else "      inf"
        rnt_s = f"{R_ntax:10.6f}" if R_ntax is not None else "      NONE"
        print(f"{n:2d} {R_soc:10.6f} {h_soc:10.6f} {rn_s} {hn_s} {th_s} "
              f"{c_tax:10.6f} {rnt_s} {recov:10.6f} {bc_ratio:10.6f}")

    # Dense positivity audit of n=4 marginal utility on [0.1, 1e4]
    R_grid4 = np.geomspace(0.1, 1e4, 60)
    grads4 = np.array([mp3.sym_nash_marginal(float(R), 4) for R in R_grid4])
    min_grad4 = float(np.min(grads4))
    R_at_min4 = float(R_grid4[int(np.argmin(grads4))])
    print(f"\nn=4 dense marginal utility audit on [0.1, 1e4] (60 log pts): "
          f"min d(h_i)/dr_i = {min_grad4:+.6e} at R={R_at_min4:.4f} (all > 0: {bool(min_grad4 > 0.0)})")
    print(f"n=3 knife-edge report: R_Nash(3)={results[3]['R_nash']}, "
          f"min d(h_i)/dr_i={results[3]['min_g']:+.6e} at R={results[3]['R_min_g']:.4f}")

    # Score MP3-1 (100% MECE)
    r1 = results[1]["R_soc"]
    h1 = results[1]["h_soc"]
    th2 = results[2]["theta_q"]
    h_nash2 = results[2]["h_nash"]
    h_soc2 = results[2]["h_soc"]
    th4 = results[4]["theta_q"]

    hold1 = (
        (0.5 <= r1 <= 10.0)
        and (h1 > 0.30)
        and (h_1e4 < 0.05)
        and (results[2]["R_nash"] is not None)
        and (th2 > 1.5)
        and (h_nash2 < h_soc2)
        and (results[4]["R_nash"] is None)
        and (min_grad4 > 0.0)
    )
    snap1 = (
        (not hold1)
        and (r1 > 0.0)
        and (results[2]["R_nash"] is not None)
        and (th2 > 1.0)
        and ((results[4]["R_nash"] is None) or (th4 > 5.0))
    )
    v1 = "HOLD" if hold1 else ("SNAP" if snap1 else "KILL")
    print(f"Summary MP3-1: r1*={r1:.4f} (h1={h1:.4f}, h1e4={h_1e4:.5f}), Theta_Q(2)={th2:.4f}, "
          f"n=4 runaway={results[4]['R_nash'] is None} (min_grad={min_grad4:+.3e}) -> {v1}")

    # Score MP3-2 (100% MECE)
    r4_soc = results[4]["R_soc"]
    r4_tax = results[4]["R_ntax"]
    rel_err4 = abs(r4_tax - r4_soc) / r4_soc if r4_tax is not None else float("inf")
    recov4 = results[4]["recov"]
    bc_beats_all = all(results[n]["bc_ratio"] > 1.0 for n in (2, 3, 4))
    bc_ratio4 = results[4]["bc_ratio"]

    hold2 = (
        (r4_tax is not None)
        and (rel_err4 < 0.01)
        and (recov4 > 0.999)
        and bc_beats_all
        and (bc_ratio4 > 1.30)
    )
    snap2 = (
        (not hold2)
        and (r4_tax is not None)
        and (rel_err4 < 0.05)
        and bc_beats_all
    )
    v2 = "HOLD" if hold2 else ("SNAP" if snap2 else "KILL")
    print(f"Summary MP3-2: n=4 tax rel_err={rel_err4:.3e}, recov={recov4:.6f}, "
          f"h_bc/h_soc(2,3,4)=({results[2]['bc_ratio']:.4f}, {results[3]['bc_ratio']:.4f}, {bc_ratio4:.4f}) -> {v2}")
    return v1, v2


def run_mp3_3():
    print("\n" + "=" * 78)
    print("MP3-3: Blind Z-Stream Sawtooth Hidden-Memory Detector (Gaussian & Student-t4)")
    print("=" * 78)
    ms = (4, 8, 12)
    rng = np.random.default_rng(202633)
    res_g = {}
    res_t4 = {}

    print(f"{'m':>3} {'th_cliff':>9} | {'G_raw':>7} {'G_pit':>7} | {'t4_raw':>7} {'t4_pit':>7} {'pit-raw':>8} | {'c_t4_raw':>9} {'c_t4_pit':>9}")
    for m in ms:
        rhos_th, _ = mp3.sawtooth_theory_rho(m, sigma2_theta=5.0, max_lag=m + 1)
        th_c = float(rhos_th[m + 1] - rhos_th[m])
        g_raw, g_pit, _, _ = mp3.run_sawtooth_trials(m, dist="gaussian", n_trials=200, rng=rng)
        t_raw, t_pit, ct_raw, ct_pit = mp3.run_sawtooth_trials(m, dist="t4", n_trials=200, rng=rng)
        res_g[m] = (g_raw, g_pit)
        res_t4[m] = (t_raw, t_pit)
        print(f"{m:3d} {th_c:+9.5f} | {100*g_raw:6.2f}% {100*g_pit:6.2f}% | "
              f"{100*t_raw:6.2f}% {100*t_pit:6.2f}% {100*(t_pit - t_raw):+7.2f}% | {ct_raw:+9.5f} {ct_pit:+9.5f}")

    g_all_90 = all(res_g[m][0] >= 0.90 for m in ms)
    t4_pit_all_85 = all(res_t4[m][1] >= 0.85 for m in ms)
    t4_gap_12 = res_t4[12][1] - res_t4[12][0]

    g_mean = float(np.mean([res_g[m][0] for m in ms]))
    t4_raw_mean = float(np.mean([res_t4[m][0] for m in ms]))
    t4_pit_mean = float(np.mean([res_t4[m][1] for m in ms]))

    hold3 = g_all_90 and t4_pit_all_85 and (t4_gap_12 >= 0.05)
    snap3 = (not hold3) and (g_mean >= 0.80) and (t4_pit_mean >= 0.75) and (t4_pit_mean > t4_raw_mean)
    v3 = "HOLD" if hold3 else ("SNAP" if snap3 else "KILL")
    print(f"Summary MP3-3: G_mean={100*g_mean:.2f}%, t4_raw_mean={100*t4_raw_mean:.2f}%, "
          f"t4_pit_mean={100*t4_pit_mean:.2f}%, m=12 gap={100*t4_gap_12:+.2f}pp -> {v3}")
    return v3


def run_mp3_4():
    print("\n" + "=" * 78)
    print("MP3-4: Heavy-Tailed Student-t4 Block-Schur Double-Well & t4-MLE Robust Cov")
    print("=" * 78)
    Sig = mp3.build_crawler_cov()
    L_s = np.linalg.cholesky(Sig)
    w_hrp_pop = mp3.block_schur_weights(Sig, 0.0, kA=6)
    w_mvo_pop = mp3.block_schur_weights(Sig, 1.0, kA=6)
    print(f"Population (M=inf): HRP var={float(w_hrp_pop @ Sig @ w_hrp_pop):.5f}, "
          f"MVO var={float(w_mvo_pop @ Sig @ w_mvo_pop):.5f}")

    Ms = (14, 17, 20, 25, 35, 60)
    gammas = np.linspace(0.0, 1.0, 41)  # step 0.025
    S_MC = 3000
    rng = np.random.default_rng(202634)

    out = {"gauss": {}, "t4_raw": {}, "t4_mle": {}}
    print(f"\n{'M':>3} | {'G_g*':>6} {'G_HRP':>8} {'G_MVO':>8} {'G_best':>8} | "
          f"{'t4_g*':>6} {'t4_HRP':>8} {'t4_MVO':>8} {'t4_best':>8} | "
          f"{'MLE_g*':>6} {'MLE_HRP':>8} {'MLE_MVO':>8} {'MLE_best':>8}")

    for M in Ms:
        # Gaussian sample cov
        Ug = mp3.sample_multivariate_t(L_s, M, S_MC, df=None, rng=rng)
        Sg = np.einsum("bmi,bmj->bij", Ug, Ug) / float(M)
        vg_grid, g_g, v_g = mp3.eval_block_schur_grid(Sg, Sig, gammas, kA=6)
        out["gauss"][M] = {"g": g_g, "hrp": float(vg_grid[0]), "mvo": float(vg_grid[-1]), "best": v_g}

        # Student-t4 raw sample cov & 5-step t4-MLE robust cov on the SAME draws
        Ut = mp3.sample_multivariate_t(L_s, M, S_MC, df=4.0, rng=rng)
        St_raw = np.einsum("bmi,bmj->bij", Ut, Ut) / float(M)
        vt_grid, g_t, v_t = mp3.eval_block_schur_grid(St_raw, Sig, gammas, kA=6)
        out["t4_raw"][M] = {"g": g_t, "hrp": float(vt_grid[0]), "mvo": float(vt_grid[-1]), "best": v_t}

        St_mle = mp3.t_mle_cov_batch(Ut, nu=4.0, n_iter=5, ridge=1e-4)
        vm_grid, g_m, v_m = mp3.eval_block_schur_grid(St_mle, Sig, gammas, kA=6)
        out["t4_mle"][M] = {"g": g_m, "hrp": float(vm_grid[0]), "mvo": float(vm_grid[-1]), "best": v_m}

        print(f"{M:3d} | {g_g:6.3f} {vg_grid[0]:8.5f} {vg_grid[-1]:8.5f} {v_g:8.5f} | "
              f"{g_t:6.3f} {vt_grid[0]:8.5f} {vt_grid[-1]:8.5f} {v_t:8.5f} | "
              f"{g_m:6.3f} {vm_grid[0]:8.5f} {vm_grid[-1]:8.5f} {v_m:8.5f}")

    # Identify first-order jump M_jump (first M in grid where g* >= 0.50)
    def find_jump(d):
        for M in Ms:
            if d[M]["g"] >= 0.50:
                return M
        return 999

    Mj_g = find_jump(out["gauss"])
    Mj_t = find_jump(out["t4_raw"])
    Mj_m = find_jump(out["t4_mle"])

    gain_g20 = out["gauss"][20]["hrp"] - out["gauss"][20]["best"]
    gain_t20 = out["t4_raw"][20]["hrp"] - out["t4_raw"][20]["best"]
    cut_mle20 = out["t4_raw"][20]["best"] - out["t4_mle"][20]["best"]

    cond_a = (
        (out["t4_raw"][20]["g"] == 0.0 or gain_t20 < gain_g20)
        and (Mj_t > Mj_g)
    )
    cond_b = all(
        (0.70 <= out["t4_raw"][M]["g"] <= 0.975)
        and (out["t4_raw"][M]["best"] < out["t4_raw"][M]["hrp"])
        and (out["t4_raw"][M]["best"] < out["t4_raw"][M]["mvo"])
        for M in (35, 60)
    )
    mle_beats_all3 = all(out["t4_mle"][M]["best"] < out["t4_raw"][M]["best"] for M in (20, 35, 60))
    cond_c = mle_beats_all3 and (cut_mle20 >= 0.04) and (Mj_m < Mj_t)

    hold4 = cond_a and cond_b and cond_c
    snap4 = (
        (not hold4)
        and (Mj_t >= Mj_g)
        and (out["t4_raw"][60]["best"] < out["t4_raw"][60]["hrp"])
        and (out["t4_raw"][60]["best"] < out["t4_raw"][60]["mvo"])
        and mle_beats_all3
    )
    v4 = "HOLD" if hold4 else ("SNAP" if snap4 else "KILL")
    print(f"Summary MP3-4: M_jump (Gauss, t4_raw, t4_MLE) = ({Mj_g}, {Mj_t}, {Mj_m}), "
          f"gain20 (G={gain_g20:+.5f}, t4={gain_t20:+.5f}), "
          f"MLE cut@20={cut_mle20:+.5f}, MLE beats all3={mle_beats_all3} -> {v4}")
    return v4


def run_mp3_5():
    print("\n" + "=" * 78)
    print("MP3-5: Exact Closed-Form O(1/M^3) Quantum Jensen Convexity Shift (r0=0.8, T=2, N=20)")
    print("=" * 78)
    Ms = (35, 50, 80, 160)
    rows = {}
    print(f"{'M':>4} {'g_MSE*':>10} {'g_QM*':>10} {'dg_exact':>12} {'dg_CF':>12} {'CF/exact':>10} {'rel_err':>9}")
    for M in Ms:
        r = mp3.exact_jensen_shift_2d(M, N=20, T=2.0, r0=0.8, n_t=100, n_q=100)
        rows[M] = r
        ratio = r["dg_cf"] / r["dg_exact"]
        print(f"{M:4d} {r['g_mse']:10.7f} {r['g_qm']:10.7f} {r['dg_exact']:+12.8f} "
              f"{r['dg_cf']:+12.8f} {ratio:10.6f} {100*r['rel_err']:8.3f}%")

    all_pos = all(rows[M]["dg_exact"] > 0.0 for M in Ms)
    errs = [rows[M]["rel_err"] for M in Ms]
    mono_dec = all(errs[i] > errs[i + 1] for i in range(len(errs) - 1))

    hold5 = (
        all_pos
        and (rows[50]["rel_err"] < 0.25)
        and (rows[80]["rel_err"] < 0.10)
        and (rows[160]["rel_err"] < 0.04)
        and mono_dec
    )
    snap5 = (
        (not hold5)
        and all_pos
        and mono_dec
        and (rows[160]["rel_err"] < 0.10)
    )
    v5 = "HOLD" if hold5 else ("SNAP" if snap5 else "KILL")
    print(f"Summary MP3-5: all_pos={all_pos}, mono_dec={mono_dec}, "
          f"rel_errs=({100*errs[0]:.2f}%, {100*errs[1]:.2f}%, {100*errs[2]:.2f}%, {100*errs[3]:.2f}%) -> {v5}")
    return v5


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.abspath(__file__))
    pred_path = os.path.join(base, "predictions_mp3.md")
    print("Batch MP3 Pre-Registered Scoring Run")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"predictions_mp3.md SHA-256: {sha256_file(pred_path)}")
    print(f"mp3core.py         SHA-256: {sha256_file(os.path.join(base, 'mp3core.py'))}")
    print(f"mp3score.py        SHA-256: {sha256_file(os.path.abspath(__file__))}\n")

    checks = run_checks()
    v1, v2 = run_mp3_1_and_2()
    v3 = run_mp3_3()
    v4 = run_mp3_4()
    v5 = run_mp3_5()

    verdicts = {"MP3-1": v1, "MP3-2": v2, "MP3-3": v3, "MP3-4": v4, "MP3-5": v5}
    counts = {k: sum(1 for v in verdicts.values() if v == k) for k in ("HOLD", "SNAP", "KILL")}
    print("\n" + "=" * 78)
    print("FINAL BATCH MP3 SCORECARD")
    print("=" * 78)
    print("Checks:", " | ".join(f"{k}={'PASS' if ok else 'FAIL'}" for k, ok in checks.items()))
    for k, v in verdicts.items():
        print(f"  {k}: {v}")
    print(f"Totals: {counts['HOLD']} held, {counts['SNAP']} snapped, {counts['KILL']} killed "
          f"(runtime {time.time() - t0:.2f} s)")


if __name__ == "__main__":
    main()
