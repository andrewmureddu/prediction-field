"""
Unregistered post-scoring diagnostics for Batch MP3 (strictly after scoring & independent audit).
  - D1: Full saddle-node bifurcation anatomy of the continuous quantum observation commons (kappa(R),
        stable vs unstable Nash branches across n=1..8, exact continuous critical n_c^SN, global best response)
  - D2: Fine integer-M block-Schur jump M_jump(nu) across nu in {3, 4, 6, inf} & heavy-tail/short-N
        sawtooth detector stress map (nu in {2.5, 3, 4, 6, inf}, N in {1000, 2000, 4000})
  - D3: 14-digit asymptotic dissection of MP3-5's quantum Jensen shift up to M=5000 (exact 2nd vs 3rd
        moment decomposition + curvature correction + MP1-2 original parameter check)

Pure NumPy + stdlib math only.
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


def run_d1():
    print("=" * 78)
    print("D1 (UNREGISTERED): Quantum Observation Commons — kappa(R) & Saddle-Node Bifurcation")
    print("=" * 78)

    # 1. Exact exchange ratio kappa(R) = (-R dh/dR) / (r_i dh/dr_i) along symmetric rays n=2 and n=4
    print("\n1. Symmetric exchange ratio kappa(R; n) = (-R dh/dR) / (r_i dh/dr_i):")
    print(f"{'R':>10} | {'kappa(n=2)':>11} {'kappa(n=4)':>11} {'kappa(n=6)':>11} | {'h(R/4, R)':>10} {'grad_Nash(4)':>13}")
    Rs_k = [0.5, 1.0, 2.0, 3.5, 6.0, 10.0, 16.0, 30.0, 60.0, 100.0, 250.0, 500.0, 1000.0, 3000.0, 10000.0]
    for R in Rs_k:
        kappas = []
        for n in (2, 4, 6):
            r = R / float(n)
            di, dR = mp3.harvest_partials(r, R)
            kappas.append((-R * dR) / (r * di))
        h4 = mp3.harvest_bits(R / 4.0, R)
        g4 = mp3.sym_nash_marginal(R, 4)
        print(f"{R:10.1f} | {kappas[0]:11.5f} {kappas[1]:11.5f} {kappas[2]:11.5f} | {h4:10.6f} {g4:+13.5e}")

    # 2. Scan ALL roots of sym_nash_marginal(R, n) = 0 on [0.1, 1e4] for n = 1..8
    print("\n2. Complete Nash branch table (stable R_Nash^- and unstable runaway barrier R_Nash^+) for n=1..8:")
    R_soc1, h_bc = mp3.find_social_optimum(1)
    logRs = np.linspace(math.log(0.1), math.log(1e4), 90)
    print(f"{'n':>2} {'R_soc':>9} {'h_soc':>9} {'R_Nash^-':>10} {'Theta^-':>8} {'h_Nash^-':>9} "
          f"{'R_Nash^+ (barrier)':>18} {'c_tax*':>9} {'h_bc/h_soc':>10}")
    for n in range(1, 9):
        R_soc, h_soc = (R_soc1, h_bc) if n == 1 else mp3.find_social_optimum(n)
        c_tax = mp3.pigouvian_tax(n, R_soc)
        grads = np.array([mp3.sym_nash_marginal(math.exp(u), n) for u in logRs])
        r_stable = None
        r_unstable = None
        for k in range(len(logRs) - 1):
            if grads[k] >= 0.0 and grads[k + 1] < 0.0 and r_stable is None:
                r_stable = mp3.bisect_logR(lambda R: mp3.sym_nash_marginal(R, n), logRs[k], logRs[k + 1], tol=1e-9)
            elif grads[k] < 0.0 and grads[k + 1] >= 0.0 and r_unstable is None:
                r_unstable = mp3.bisect_logR(lambda R: mp3.sym_nash_marginal(R, n), logRs[k], logRs[k + 1], tol=1e-9)
        if r_stable is not None:
            h_ns = mp3.harvest_bits(r_stable / float(n), r_stable)
            th_s = f"{r_stable / R_soc:8.4f}"
            rs_s = f"{r_stable:10.5f}"
            hn_s = f"{h_ns:9.6f}"
        else:
            th_s, rs_s, hn_s = "     inf", "   RUNAWAY", "   -> 0.0"
        ru_s = f"{r_unstable:18.4f}" if r_unstable is not None else "              none"
        print(f"{n:2d} {R_soc:9.5f} {h_soc:9.6f} {rs_s} {th_s} {hn_s} {ru_s} {c_tax:9.6f} {h_bc / h_soc:10.5f}")

    # 3. Locate exact continuous saddle-node critical crowd size n_c^SN where min_R sym_nash_marginal(R, n) = 0
    def min_nash_grad(n_cont):
        us = np.linspace(math.log(2.0), math.log(200.0), 40)
        vals = [mp3.sym_nash_marginal(math.exp(u), n_cont) for u in us]
        k = int(np.argmin(vals))
        lo = us[max(0, k - 1)]
        hi = us[min(len(us) - 1, k + 1)]
        # Golden section minimize
        gr = 0.5 * (math.sqrt(5.0) - 1.0)
        a, b = lo, hi
        c = b - gr * (b - a)
        d = a + gr * (b - a)
        fc, fd = mp3.sym_nash_marginal(math.exp(c), n_cont), mp3.sym_nash_marginal(math.exp(d), n_cont)
        for _ in range(35):
            if fc > fd:
                a, c, fc = c, d, fd
                d = a + gr * (b - a)
                fd = mp3.sym_nash_marginal(math.exp(d), n_cont)
            else:
                b, d, fd = d, c, fc
                c = b - gr * (b - a)
                fc = mp3.sym_nash_marginal(math.exp(c), n_cont)
        u_opt = 0.5 * (a + b)
        return mp3.sym_nash_marginal(math.exp(u_opt), n_cont), math.exp(u_opt)

    lo_n, hi_n = 4.0, 7.0
    for _ in range(30):
        mid_n = 0.5 * (lo_n + hi_n)
        mg, _ = min_nash_grad(mid_n)
        if mg < 0.0:
            lo_n = mid_n
        else:
            hi_n = mid_n
    nc_sn = 0.5 * (lo_n + hi_n)
    mg_sn, R_sn = min_nash_grad(nc_sn)
    print(f"\n3. Exact continuous saddle-node critical crowd size: n_c^SN = {nc_sn:.5f} at R_SN = {R_sn:.4f} (min_grad = {mg_sn:+.2e})")

    # 4. Global unilateral best-response check at n=4 (R_Nash^- = 9.8400, R_others = 7.3800)
    R4 = 9.840008
    r_eq = R4 / 4.0
    R_oth = 3.0 * r_eq
    h_eq = mp3.harvest_bits(r_eq, R4)
    print(f"\n4. Global unilateral deviation check at n=4 (r_eq={r_eq:.5f}, R_others={R_oth:.5f}, h_eq={h_eq:.6f}):")
    for r4_dev in (0.5, 1.5, r_eq, 4.0, 10.0, 50.0, 200.0, 1000.0):
        h_dev = mp3.harvest_bits(r4_dev, R_oth + r4_dev)
        print(f"   r_4={r4_dev:8.3f} -> h_4={h_dev:.6f} bits (diff vs eq: {h_dev - h_eq:+.6f})")


def run_d2():
    print("\n" + "=" * 78)
    print("D2 (UNREGISTERED): Fine Integer-M Block-Schur Jumps & Heavy-Tail Sawtooth Map")
    print("=" * 78)

    # Part A: Integer-by-integer M_jump across nu in {3, 4, 6, inf}
    Sig = mp3.build_crawler_cov()
    L_s = np.linalg.cholesky(Sig)
    gammas = np.linspace(0.0, 1.0, 41)
    rng = np.random.default_rng(202692)
    S_MC = 4000
    Ms_fine = (16, 17, 18, 19, 20, 21, 22, 23, 24)

    print("\n1. Fine integer-M variance-optimal g*(M) and best OOS variance (S_MC=4000):")
    print(f"{'M':>3} | {'Gauss g*':>8} {'G_best':>8} | {'t6_raw':>8} {'t4_raw':>8} {'t4_MLE':>8} | {'t3_raw':>8} {'t3_MLE':>8}")
    jumps = {"Gauss": None, "t6_raw": None, "t4_raw": None, "t4_MLE": None, "t3_raw": None, "t3_MLE": None}
    for M in Ms_fine:
        row_g = {}
        row_v = {}
        for name, df, use_mle, nu_m in [
            ("Gauss", None, False, 4.0),
            ("t6_raw", 6.0, False, 6.0),
            ("t4_raw", 4.0, False, 4.0),
            ("t4_MLE", 4.0, True, 4.0),
            ("t3_raw", 3.0, False, 3.0),
            ("t3_MLE", 3.0, True, 3.0),
        ]:
            U = mp3.sample_multivariate_t(L_s, M, S_MC, df=df, rng=rng)
            if use_mle:
                S_hat = mp3.t_mle_cov_batch(U, nu=nu_m, n_iter=5, ridge=1e-4)
            else:
                S_hat = np.einsum("bmi,bmj->bij", U, U) / float(M)
            _, g_s, v_s = mp3.eval_block_schur_grid(S_hat, Sig, gammas, kA=6)
            row_g[name] = g_s
            row_v[name] = v_s
            if jumps[name] is None and g_s >= 0.50:
                jumps[name] = M
        print(f"{M:3d} | {row_g['Gauss']:8.3f} {row_v['Gauss']:8.5f} | "
              f"{row_g['t6_raw']:8.3f} {row_g['t4_raw']:8.3f} {row_g['t4_MLE']:8.3f} | "
              f"{row_g['t3_raw']:8.3f} {row_g['t3_MLE']:8.3f}")
    print("Exact integer variance jumps M_jump:", jumps)

    # Part B: Heavy-tail & short-N sawtooth detector stress map at m=12 (200 trials)
    print("\n2. Sawtooth detector at m=12 across tail heaviness nu and stream length N (200 trials):")
    print(f"{'nu':>5} {'N':>5} | {'raw_acc':>8} {'PIT_acc':>8} {'PIT-raw':>9} | {'cliff_raw':>10} {'cliff_PIT':>10}")
    rng_s = np.random.default_rng(202693)
    for nu in (2.5, 3.0, 4.0, 6.0, float("inf")):
        for n_ep in (5, 10, 20):
            N_tot = n_ep * 200
            hits_r, hits_p = 0, 0
            cr, cp = [], []
            for _ in range(200):
                theta = math.sqrt(5.0) * rng_s.standard_normal((n_ep, 1))
                if math.isinf(nu):
                    eps = rng_s.standard_normal((n_ep, 200))
                else:
                    g = rng_s.standard_normal((n_ep, 200))
                    chi2 = rng_s.chisquare(nu, size=(n_ep, 200))
                    eps = g * np.sqrt((nu - 2.0) / chi2)
                e_st = mp3.vecchia_episode_residuals(theta + eps, 12, sigma2_theta=5.0).ravel()
                mr, rr = mp3.blind_cliff_detect(e_st)
                mp_hat, rp = mp3.blind_cliff_detect(mp3.rank_pit_gaussian(e_st))
                hits_r += int(mr == 12)
                hits_p += int(mp_hat == 12)
                cr.append(float(rr[13] - rr[12]))
                cp.append(float(rp[13] - rp[12]))
            ar, ap = hits_r / 200.0, hits_p / 200.0
            nu_s = "  inf" if math.isinf(nu) else f"{nu:5.1f}"
            print(f"{nu_s} {N_tot:5d} | {100*ar:7.2f}% {100*ap:7.2f}% {100*(ap - ar):+8.2f}pp | {np.mean(cr):+10.5f} {np.mean(cp):+10.5f}")


def run_d3():
    print("\n" + "=" * 78)
    print("D3 (UNREGISTERED): 14-Digit Asymptotic Dissection of MP3-5 Quantum Jensen Shift")
    print("=" * 78)

    r0, T, N = 0.8, 2.0, 20
    c = math.cosh(2.0 * r0)
    print("\n1. Asymptotic convergence of dg_CF / dg_exact up to M=5000 (r0=0.8, T=2, N=20):")
    print(f"{'M':>5} {'g_MSE*':>10} {'dg_exact':>13} {'dg_CF':>13} {'CF/exact':>10} {'(CF/ex-1)*M':>12} {'I3_term/I2_term':>16}")
    for M in (35, 50, 80, 160, 320, 640, 1280, 2560, 5000):
        r = mp3.exact_jensen_shift_2d(M, N=N, T=T, r0=r0, n_t=100, n_q=100)
        # Decompose exact Taylor moments at g_mse using the 2D quadrature
        t1_g, qp_g, W = mp3.build_2d_ols_quadrature(M, N, n_t=100, n_q=100)
        g = r["g_mse"]
        sqrt_T, sqrt_c = math.sqrt(T), math.sqrt(c)
        a_term = (1.0 - g) * sqrt_T - g * sqrt_c * t1_g
        da_dg = -sqrt_T - sqrt_c * t1_g
        dp = c + a_term * a_term + (g * g) * c * (1.0 + t1_g * t1_g) * qp_g
        ddp = 2.0 * a_term * da_dg + 2.0 * g * c * (1.0 + t1_g * t1_g) * qp_g
        xi = dp - r["mu_star"]

        # Exact I'''(mu*) by central FD on analytical I''(mu*)
        h_fd = 1e-5
        _, _, I2p = mp3.I_p_eraser_derivs(r["mu_star"] + h_fd, r0=r0)
        _, _, I2m = mp3.I_p_eraser_derivs(r["mu_star"] - h_fd, r0=r0)
        I3_mu = float((I2p - I2m) / (2.0 * h_fd))

        # Exact numerator terms in E[I'(dp) * ddp] = 0:
        #   T2 = I''(mu*) * E[xi * ddp]
        #   T3 = 0.5 * I'''(mu*) * E[xi^2 * ddp]
        T2 = r["I2_mu"] * float(np.sum(W * xi * ddp))
        T3 = 0.5 * I3_mu * float(np.sum(W * (xi ** 2) * ddp))
        ratio = r["dg_cf"] / r["dg_exact"]
        print(f"{M:5d} {g:10.7f} {r['dg_exact']:+13.9f} {r['dg_cf']:+13.9f} "
              f"{ratio:10.6f} {(ratio - 1.0) * M:+12.4f} {T3 / T2:+16.6f}")

    print("\n2. Check exact Taylor breakdown (T2, T3, T4, curvature-corrected) at M=80, 160, 640, 2560:")
    for M in (80, 160, 640, 2560):
        r = mp3.exact_jensen_shift_2d(M, N=N, T=T, r0=r0, n_t=100, n_q=100)
        t1_g, qp_g, W = mp3.build_2d_ols_quadrature(M, N, n_t=100, n_q=100)
        g = r["g_mse"]
        sqrt_T, sqrt_c = math.sqrt(T), math.sqrt(c)
        a_term = (1.0 - g) * sqrt_T - g * sqrt_c * t1_g
        da_dg = -sqrt_T - sqrt_c * t1_g
        dp = c + a_term * a_term + (g * g) * c * (1.0 + t1_g * t1_g) * qp_g
        ddp = 2.0 * a_term * da_dg + 2.0 * g * c * (1.0 + t1_g * t1_g) * qp_g
        d2dp = 2.0 * da_dg * da_dg + 2.0 * c * (1.0 + t1_g * t1_g) * qp_g
        xi = dp - r["mu_star"]

        _, I1_arr, I2_arr = mp3.I_p_eraser_derivs(dp, r0=r0)
        # Exact 1-step Newton shift from g_mse: -E[I'(dp) ddp] / E[I''(dp) ddp^2 + I'(dp) d2dp]
        num_ex = float(np.sum(W * I1_arr * ddp))
        den_ex = float(np.sum(W * (I2_arr * ddp * ddp + I1_arr * d2dp)))
        dg_newton = -num_ex / den_ex

        h_fd = 1e-5
        _, _, I2p = mp3.I_p_eraser_derivs(r["mu_star"] + h_fd, r0=r0)
        _, _, I2m = mp3.I_p_eraser_derivs(r["mu_star"] - h_fd, r0=r0)
        I3_mu = float((I2p - I2m) / (2.0 * h_fd))

        T2 = r["I2_mu"] * float(np.sum(W * xi * ddp))
        T3 = 0.5 * I3_mu * float(np.sum(W * (xi ** 2) * ddp))
        den_0 = r["I1_mu"] * (2.0 * T / g)
        print(f"  M={M:4d}: dg_exact={r['dg_exact']:+.9f}, dg_newton={dg_newton:+.9f} | "
              f"num_ex/T2={num_ex / T2:.6f}, (T2+T3)/T2={(T2 + T3) / T2:.6f}, den_ex/den_0={den_ex / den_0:.6f} | "
              f"pred(T2+T3)/ex={(-(T2 + T3) / den_ex) / r['dg_exact']:.6f}")

    print("\n3. Cross-check on MP1-2 original parameters (r0=0.5, T=1.0, N=32):")
    for M in (45, 60, 80, 100, 200, 1000):
        r = mp3.exact_jensen_shift_2d(M, N=32, T=1.0, r0=0.5, n_t=100, n_q=100)
        print(f"  M={M:4d}: g_MSE*={r['g_mse']:.6f}, g_QM*={r['g_qm']:.6f}, "
              f"dg_exact={r['dg_exact']:+.7f}, dg_CF={r['dg_cf']:+.7f}, CF/exact={r['dg_cf'] / r['dg_exact']:.5f}")


def main():
    t0 = time.time()
    print("Batch MP3 Unregistered Post-Scoring Diagnostics (D1-D3)")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"mp3diag.py SHA-256: {sha256_file(os.path.abspath(__file__))}\n")
    run_d1()
    run_d2()
    run_d3()
    print(f"\nDiagnostics D1-D3 completed in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
