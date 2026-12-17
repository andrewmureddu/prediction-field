"""
aldiag.py — Unregistered post-scoring diagnostics (D1..D3) for Batch AL (MP2).

Run strictly AFTER scoring alscore.py and indep_al.py. Clearly labeled as
unregistered exploration.

D1: Dissecting AL1's kill — fine lambda scan of t_cross(lambda) at omega=0, 1, 5
    to locate the exact non-monotonic minimum lambda_min, plus verifying Delta > 0
    strictly on [1e-3, 15] at lambda=1.0 (confirming t=34.1 was 1e-15 noise).
D2: Dissecting AL2's non-monotonic dip at g_fb ~ 5 vs the exact g_fb -> inf
    analytical limit matrix V_inf = [[c I2, V_QSc], [V_SQc, V_SSc]].
D3: AL4 sudden frequency step-jump (0.4 -> 1.6) & AL5 EWMA memory beta tradeoff
    (variance vs tracking lag in online James-Stein / Cotton shrinkage).

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import alcore as al


def diag_d1():
    print("=" * 72)
    print("UNREGISTERED D1: AL1 FINE lambda-SCAN OF t_cross(lambda) & lambda=1 CHECK")
    print("=" * 72)
    lams = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.65, 0.75, 0.85, 0.90)
    print("  lambda | t_cross(w=0) | t_cross(w=1) | t_cross(w=5)")
    for lam in lams:
        tc0, _ = al.find_t_cross_al(lam, omega=0.0, alpha=0.0, t_max=30.0)
        tc1, _ = al.find_t_cross_al(lam, omega=1.0, alpha=0.0, t_max=30.0)
        tc5, _ = al.find_t_cross_al(lam, omega=5.0, alpha=0.0, t_max=30.0)
        s0 = f"{tc0:12.6f}" if tc0 is not None else "    no cross"
        s1 = f"{tc1:12.6f}" if tc1 is not None else "    no cross"
        s5 = f"{tc5:12.6f}" if tc5 is not None else "    no cross"
        print(f"  {lam:6.2f} | {s0} | {s1} | {s5}")

    # Check exact Delta(t) on [1e-3, 15] at lambda = 1.0, omega = 1.0
    ts = np.array([1e-3, 0.1, 0.5, 1.0, 3.0, 5.0, 10.0, 15.0])
    Vc = al.evolve_cov(ts, lam=1.0, omega=1.0, kind="hom", alpha=0.0)
    Vu = al.evolve_cov(ts, lam=1.0, omega=1.0, kind="un")
    print("\n  Exact Delta(t) at lambda=1.0, omega=1.0 on [1e-3, 15]:")
    for t, vc, vu in zip(ts, Vc, Vu):
        ic, iu = al.I_QS(vc), al.I_QS(vu)
        print(f"    t={t:6.3f}: I_c={ic:.10e}, I_un={iu:.10e}, Delta={ic - iu:+.10e}")


def diag_d2():
    print("\n" + "=" * 72)
    print("UNREGISTERED D2: AL2 NON-MONOTONIC ENTANGLEMENT MINIMUM vs g_fb -> inf LIMIT")
    print("=" * 72)
    Vc5 = al.evolve_cov([5.0], lam=0.0, omega=1.0, kind="hom", alpha=0.0)[0]
    c0 = float(np.cosh(2.0 * al.R0))
    V_inf = Vc5.copy()
    V_inf[:2, :2] = c0 * np.eye(2)
    I_inf = al.I_QS(V_inf)
    E_inf = 0.5 * (V_inf[2, 2] + V_inf[3, 3])
    print(f"Exact g_fb -> inf limit at t=5: E_S = {E_inf:.6f}, I_un^fb(inf) = {I_inf:.6f} bits (I_c(5) = {al.I_QS(Vc5):.6f})\n")
    print("  g_fb   | E_S(5)   | ||Sig_QS||_F | ||Sig_SS||_F | I_un^fb(5) | I - I_inf")
    for g in (0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 20.0, 50.0, 100.0):
        _, Sms, Vfbs = al.evolve_kalman_feedback([5.0], g_fb=g, lam=0.0, omega=1.0, alpha=0.0)
        Sm, Vfb = Sms[0], Vfbs[0]
        en = 0.5 * (Vfb[2, 2] + Vfb[3, 3])
        n_qs = float(np.linalg.norm(Sm[:2, 2:]))
        n_ss = float(np.linalg.norm(Sm[2:, 2:]))
        ifb = al.I_QS(Vfb)
        print(f"  {g:6.1f} | {en:8.5f} | {n_qs:12.4e} | {n_ss:12.4e} | {ifb:10.6f} | {ifb - I_inf:+.6f}")


def diag_d3():
    print("\n" + "=" * 72)
    print("UNREGISTERED D3: AL4 SUDDEN FREQUENCY JUMP & AL5 EWMA beta TRADEOFF")
    print("=" * 72)
    # Part A: Sudden frequency jump omega: 0.4 -> 1.6 at step 500
    rng = np.random.default_rng(94301)
    N, dt, lam, n_tr = 1000, 0.1, 0.1, 50
    om_jump = np.concatenate([np.full(500, 0.4), np.full(500, 1.6)])
    th = np.sqrt(lam * dt)
    ct, st, sl = np.cos(th), np.sin(th), np.sqrt(lam)
    y_j = np.empty((n_tr, N))
    rS = rng.normal(size=(n_tr, 2))
    for k in range(N):
        ca, sa = np.cos(om_jump[k] * dt), np.sin(om_jump[k] * dt)
        rx, rp = ca * rS[:, 0] + sa * rS[:, 1], -sa * rS[:, 0] + ca * rS[:, 1]
        ex, ep = rng.normal(size=n_tr), rng.normal(size=n_tr)
        y_j[:, k] = (st / sl) * rx + ct * ex
        rS[:, 0] = ct * rx - sl * st * ex
        rS[:, 1] = ct * rp - (st / sl) * ep

    _, _, _, nl_o = al.run_kalman_filter_stream(y_j, om_jump, dt=dt, lam=lam)
    _, _, _, nl_s = al.run_kalman_filter_stream(y_j, np.ones(N), dt=dt, lam=lam)
    pool = (0.2, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0)
    nl_c = al.run_microprediction_crowd(y_j, pool, dt=dt, lam=lam, beta=0.96)
    nl_r, nl_m = al.run_rls_ar_stream(y_j, [0.75, 1.0], p_lag=8, lam_rls=0.985, beta_v=0.96, burn=50)
    ora = float(np.mean(nl_o[:, 50:]))
    print(f"(a) Sudden jump omega 0.4 -> 1.6 (50 traj, excess NLL above oracle {ora:.5f}):")
    print(f"    Static Riccati (w=1.0) : {np.mean(nl_s[:, 50:]) - ora:.5f}")
    print(f"    Live 7-Crawler Crowd   : {np.mean(nl_c[:, 50:]) - ora:.5f} (cut = {100*(1 - (np.mean(nl_c[:,50:])-ora)/(np.mean(nl_s[:,50:])-ora)):.1f}%)")
    print(f"    RLS-AR(8) Cotton(0.75) : {np.mean(nl_r[0]) - ora:.5f} | undamped(1.0): {np.mean(nl_r[1]) - ora:.5f}")
    print(f"    Memoryless baseline    : {np.mean(nl_m) - ora:.5f}")

    # Part B: AL5 EWMA memory beta scan (bias-variance tradeoff)
    print("\n(b) AL5 EWMA forgetting factor beta scan (200 traj; best_const=0.59824, oracle=0.69326):")
    print("    beta | eff_win | I_online(T) +/- SE    | D_tot  | excess_recovery")
    for b in (0.80, 0.88, 0.92, 0.94, 0.96, 0.98, 0.99):
        out = al.run_al5_thermal_burst(n_traj=200, beta=b, eta_d=0.4, omega=1.0, dt=0.005, seed=4305)
        I_c = out["baselines"]["best_const (0.618)"]
        I_o = out["baselines"]["oracle (0.40->0.88)"]
        rec = 100.0 * (out["I_online_mean"] - I_c) / (I_o - I_c)
        print(
            f"    {b:4.2f} | {1.0/(1.0-b):7.1f} | {out['I_online_mean']:.6f} +/- {out['I_online_se']:.6f} | "
            f"{out['D_online_mean']:.4f} | {rec:6.1f}%"
        )


def main():
    t0 = time.perf_counter()
    diag_d1()
    diag_d2()
    diag_d3()
    print(f"\nUNREGISTERED AL DIAGNOSTICS COMPLETE | elapsed = {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
