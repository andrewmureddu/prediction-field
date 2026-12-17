"""
Clean-room independent audit for Batch MP3.
Imports NOTHING from mp3core.py, mp3score.py, or mp1core.py.
Uses completely independent algorithms for every single test:
  - MP3-1 & MP3-2: Discrete Strang-split symplectic rotation + back-action kick + Schur-complement stepper (NO DOPRI5)
  - MP3-3: Fresh RNG + Beasley-Springer-Moro norm_ppf + FFT autocorr on 100 fresh trials per m
  - MP3-4: Gamma-generated Student-t4 + identity-initialized 12-step M-estimator + explicit inv on 1,500 draws
  - MP3-5: Direct 50,000-sample Monte Carlo of actual (M x N) Gaussian matrices Y_tr and OLS solves (ZERO 2D reduction!)

Pure NumPy + stdlib math only.
Author: Gemini 4 Neon (Antigravity), 2026-12-17.
"""
import hashlib
import math
import os
import sys
import time
import numpy as np

LN2 = math.log(2.0)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ============================================================================
# 1. Independent Discrete Symplectic-Schur Stepper for MP3-1 & MP3-2
# ============================================================================

def discrete_schur_harvest(r_i, R, omega=1.0, s0=4.0, T=0.5 * math.pi, dt_base=0.002):
    """
    Discrete time-stepped measurement map:
      Half-rotation -> momentum back-action kick (+R dt) -> discrete Gaussian Schur update (var = 1/(r_i dt)) -> Half-rotation.
    """
    if r_i <= 0.0:
        return 0.0
    dt_target = min(dt_base, 0.04 / max(1.0, r_i, math.sqrt(max(R, 1.0))))
    n_steps = max(400, int(math.ceil(T / dt_target)))
    dt = T / float(n_steps)

    ch = math.cos(0.5 * omega * dt)
    sh = math.sin(0.5 * omega * dt)
    Rhalf = np.array([[1.0, 0.0, 0.0], [0.0, ch, sh], [0.0, -sh, ch]], dtype=float)
    V = np.array([
        [1.0, 0.0, math.sqrt(s0)],
        [0.0, 1.0, 0.0],
        [math.sqrt(s0), 0.0, 1.0 + s0],
    ], dtype=float)

    noise_var = 1.0 / (r_i * dt)
    kick = R * dt
    for _ in range(n_steps):
        V = Rhalf @ V @ Rhalf.T
        V[2, 2] += kick
        col = V[:, 1].copy()
        V -= np.outer(col, col) / (V[1, 1] + noise_var)
        V = Rhalf @ V @ Rhalf.T
    return 0.5 * math.log2(1.0 / float(V[0, 0]))


def indep_mp3_1_and_2():
    print("=" * 78)
    print("INDEP MP3-1 & MP3-2: Discrete Symplectic-Schur Stepper (no DOPRI5)")
    print("=" * 78)

    def d_nash(R, n, c_tax=0.0):
        r = R / float(n)
        eps = max(1e-5, 5e-4 * r)
        hp = discrete_schur_harvest(r + eps, R + eps)
        hm = discrete_schur_harvest(r - eps, R - eps)
        return (hp - hm) / (2.0 * eps) - c_tax

    def max_logR(fn, lo, hi, n_iter=35):
        gr = 0.5 * (math.sqrt(5.0) - 1.0)
        a, b = lo, hi
        c = b - gr * (b - a)
        d = a + gr * (b - a)
        fc, fd = fn(math.exp(c)), fn(math.exp(d))
        for _ in range(n_iter):
            if fc < fd:
                a, c, fc = c, d, fd
                d = a + gr * (b - a)
                fd = fn(math.exp(d))
            else:
                b, d, fd = d, c, fc
                c = b - gr * (b - a)
                fc = fn(math.exp(c))
        R_opt = math.exp(0.5 * (a + b))
        return R_opt, fn(R_opt)

    def bisect_u(fn, lo, hi, n_iter=35):
        a, b = lo, hi
        fa = fn(math.exp(a))
        for _ in range(n_iter):
            m = 0.5 * (a + b)
            fm = fn(math.exp(m))
            if fa * fm <= 0.0:
                b = m
            else:
                a, fa = m, fm
        return math.exp(0.5 * (a + b))

    # n=1 monopoly
    r1_star, h1_star = max_logR(lambda R: discrete_schur_harvest(R, R), math.log(0.2), math.log(20.0))
    # n=2 social and Nash
    R_soc2, h_soc2 = max_logR(lambda R: discrete_schur_harvest(R / 2.0, R), math.log(0.2), math.log(30.0))
    # Find bracket for n=2 Nash
    grid2 = np.geomspace(R_soc2, 50.0, 20)
    g2 = [d_nash(float(R), 2) for R in grid2]
    R_nash2 = None
    for k in range(len(grid2) - 1):
        if g2[k] >= 0.0 >= g2[k + 1]:
            R_nash2 = bisect_u(lambda R: d_nash(R, 2), math.log(grid2[k]), math.log(grid2[k + 1]))
            break
    h_nash2 = discrete_schur_harvest(R_nash2 / 2.0, R_nash2) if R_nash2 else float("nan")
    theta2 = R_nash2 / R_soc2 if R_nash2 else float("inf")

    # n=4 social, runaway check up to R=1000, and Pigouvian tax
    R_soc4, h_soc4 = max_logR(lambda R: discrete_schur_harvest(R / 4.0, R), math.log(0.2), math.log(50.0))
    R_chk4 = [0.2, 1.0, 5.0, 20.0, 100.0, 500.0, 1000.0]
    g4_vals = [d_nash(R, 4) for R in R_chk4]
    all_pos4 = all(g > 0.0 for g in g4_vals)

    # Pigouvian tax at R_soc4
    epsR = 5e-4 * R_soc4
    dh_dR4 = (
        discrete_schur_harvest(R_soc4 / 4.0, R_soc4 + epsR)
        - discrete_schur_harvest(R_soc4 / 4.0, R_soc4 - epsR)
    ) / (2.0 * epsR)
    c_tax4 = -3.0 * dh_dR4
    R_tax4 = bisect_u(lambda R: d_nash(R, 4, c_tax=c_tax4), math.log(0.5 * R_soc4), math.log(2.0 * R_soc4))
    h_tax4 = discrete_schur_harvest(R_tax4 / 4.0, R_tax4)

    # Check kappa at R=500, n=2
    R_k = 500.0
    r_k = 250.0
    ei, eR = 5e-4 * r_k, 5e-4 * R_k
    d_ri = (discrete_schur_harvest(r_k + ei, R_k) - discrete_schur_harvest(r_k - ei, R_k)) / (2.0 * ei)
    d_R = (discrete_schur_harvest(r_k, R_k + eR) - discrete_schur_harvest(r_k, R_k - eR)) / (2.0 * eR)
    kappa_500 = (-R_k * d_R) / (r_k * d_ri)

    print(f"n=1: r1*={r1_star:.5f}, h1*={h1_star:.6f} bits")
    print(f"n=2: R_soc={R_soc2:.5f} (h={h_soc2:.6f}), R_Nash={R_nash2:.5f} (h={h_nash2:.6f}), Theta_Q(2)={theta2:.4f}")
    print(f"n=4: R_soc={R_soc4:.5f} (h={h_soc4:.6f}), min d(h_i)/dr_i on [0.2..1000] = {min(g4_vals):+.3e} (all>0: {all_pos4})")
    print(f"n=4 Pigouvian: c_tax*={c_tax4:.6f}, R_Nash_tax={R_tax4:.5f} (rel_err={abs(R_tax4-R_soc4)/R_soc4:.3e}), "
          f"h_tax/h_soc={h_tax4/h_soc4:.6f}")
    print(f"Broadcast gain: h_bc/h_soc(2)={h1_star/h_soc2:.4f}, h_bc/h_soc(4)={h1_star/h_soc4:.4f} | kappa(R=500)={kappa_500:.4f}")


# ============================================================================
# 2. Independent Beasley-Springer-Moro PIT & FFT Autocorr for MP3-3
# ============================================================================

def bsm_norm_ppf(u):
    """Beasley-Springer-Moro rational approximation for Phi^{-1}(u), independent of Acklam."""
    u = np.asarray(u, dtype=float)
    a = [2.50662823884, -18.61500062529, 41.39119773534, -25.44106049637]
    b = [-8.47351093090, 23.08336743743, -21.06224101826, 3.13082909833]
    c = [
        0.3374754822726147, 0.9761690190917186, 0.1607979714918209,
        0.0276438810333863, 0.0038405729373609, 0.0003951896511919,
        0.0000321767881768, 0.0000002888167364, 0.0000003960315187,
    ]
    y = u - 0.5
    out = np.empty_like(u)
    central = np.abs(y) < 0.42
    if np.any(central):
        yc = y[central]
        r = yc * yc
        num = yc * (((a[3] * r + a[2]) * r + a[1]) * r + a[0])
        den = (((b[3] * r + b[2]) * r + b[1]) * r + b[0]) * r + 1.0
        out[central] = num / den
    tail = ~central
    if np.any(tail):
        ut = u[tail]
        r = np.where(ut > 0.5, 1.0 - ut, ut)
        r = np.log(-np.log(r))
        val = c[0] + r * (c[1] + r * (c[2] + r * (c[3] + r * (c[4] + r * (c[5] + r * (c[6] + r * (c[7] + r * c[8])))))))
        out[tail] = np.where(ut < 0.5, -val, val)
    return out


def fft_autocorr(x, max_lag=19):
    xc = x - np.mean(x)
    n = len(xc)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, n=nfft)
    ac = np.fft.irfft(f * np.conj(f), n=nfft)[:max_lag + 1]
    return ac / ac[0]


def indep_mp3_3():
    print("\n" + "=" * 78)
    print("INDEP MP3-3: Beasley-Springer-Moro PIT & FFT Autocorr (100 fresh trials/m)")
    print("=" * 78)
    rng = np.random.default_rng(993301)
    n_trials = 100
    s2 = 5.0
    for m in (4, 8, 12):
        hit_g, hit_tr, hit_tp = 0, 0, 0
        for _ in range(n_trials):
            for kind in ("g", "t4"):
                e_all = []
                for _ep in range(20):
                    th = math.sqrt(s2) * float(rng.standard_normal())
                    if kind == "g":
                        eps = rng.standard_normal(200)
                    else:
                        eps = rng.standard_normal(200) / np.sqrt(rng.gamma(2.0, 2.0, size=200) / 2.0)
                    y = th + eps
                    e = np.empty(200, dtype=float)
                    e[0] = y[0]
                    for k in range(1, 200):
                        L = min(k, m)
                        aL = (L * s2) / (1.0 + L * s2)
                        e[k] = y[k] - (aL / L) * float(np.sum(y[k - L:k]))
                    e_all.append(e)
                stream = np.concatenate(e_all)
                ac = fft_autocorr(stream, 19)
                m_raw = 2 + int(np.argmax(ac[3:20] - ac[2:19]))
                if kind == "g":
                    hit_g += int(m_raw == m)
                else:
                    hit_tr += int(m_raw == m)
                    ranks = np.empty(len(stream), dtype=float)
                    ranks[np.argsort(stream)] = np.arange(1.0, len(stream) + 1.0)
                    z = bsm_norm_ppf(ranks / float(len(stream) + 1))
                    acz = fft_autocorr(z, 19)
                    m_pit = 2 + int(np.argmax(acz[3:20] - acz[2:19]))
                    hit_tp += int(m_pit == m)
        print(f"  m={m:2d}: Gauss_raw={hit_g:3d}%, t4_raw={hit_tr:3d}%, t4_PIT={hit_tp:3d}% (gap={hit_tp - hit_tr:+d}pp)")


# ============================================================================
# 3. Independent Student-t4 Generator & Identity-Init M-Estimator for MP3-4
# ============================================================================

def indep_mp3_4():
    print("\n" + "=" * 78)
    print("INDEP MP3-4: Independent Gamma-t4 & Identity-Init 12-Step MLE (1,500 draws)")
    print("=" * 78)
    K, kA = 8, 6
    Sig = np.zeros((K, K), dtype=float)
    Sig[:kA, :kA] = 2.0 + 0.4 * np.eye(kA)
    Sig[kA:, kA:] = 0.6 + 0.4 * np.eye(K - kA)
    Sig[:kA, kA:] = 1.0
    Sig[kA:, :kA] = 1.0
    eigvals, eigvecs = np.linalg.eigh(Sig)
    Sig_sqrt = eigvecs @ np.diag(np.sqrt(eigvals)) @ eigvecs.T

    rng = np.random.default_rng(993401)
    S_MC = 1500
    gammas = np.linspace(0.0, 1.0, 41)
    ones = np.ones(K, dtype=float)

    def best_oos(S_list):
        means = []
        for g in gammas:
            vs = []
            for S in S_list:
                Sd = S.copy()
                Sd[:kA, kA:] *= g
                Sd[kA:, :kA] *= g
                w = np.linalg.inv(Sd) @ ones
                w /= np.sum(w)
                vs.append(float(w @ Sig @ w))
            means.append(float(np.mean(vs)))
        ib = int(np.argmin(means))
        return gammas[ib], means[0], means[-1], means[ib]

    for M in (17, 20, 35, 60):
        S_g, S_t, S_m = [], [], []
        for _ in range(S_MC):
            # Gaussian
            Ug = rng.standard_normal((M, K)) @ Sig_sqrt
            S_g.append((Ug.T @ Ug) / float(M))
            # t_4 via gamma(2, 2) == chi2_4
            w_chi = rng.gamma(2.0, 2.0, size=(M, 1))
            Ut = (rng.standard_normal((M, K)) @ Sig_sqrt) * np.sqrt(2.0 / w_chi)
            S_t.append((Ut.T @ Ut) / float(M))
            # Identity-initialized 12-step t4-MLE
            Sm = np.eye(K, dtype=float)
            for _it in range(12):
                Sinv = np.linalg.inv(Sm)
                q = np.sum((Ut @ Sinv) * Ut, axis=1)
                wt = (K + 4.0) / (4.0 + q)
                Sm = (Ut.T * wt) @ Ut / float(M) + 1e-8 * np.eye(K)
            S_m.append(Sm)
        gg, hrg, mvg, bg = best_oos(S_g)
        gt, hrt, mvt, bt = best_oos(S_t)
        gm, hrm, mvm, bm = best_oos(S_m)
        print(f"  M={M:2d}: Gauss(g*={gg:.3f}, best={bg:.5f}) | "
              f"t4_raw(g*={gt:.3f}, HRP={hrt:.5f}, MVO={mvt:.5f}, best={bt:.5f}) | "
              f"t4_MLE(g*={gm:.3f}, best={bm:.5f}, cut={bt - bm:+.5f})")


# ============================================================================
# 4. Independent Direct 50,000-Sample (M x N) OLS Matrix MC for MP3-5
# ============================================================================

def indep_ent_deriv(nu):
    return math.log((nu + 1.0) / (nu - 1.0)) / (2.0 * LN2)


def indep_I_and_d1(dp_arr, c):
    dp_add = np.maximum(dp_arr - c, 1e-14)
    nu_s = np.sqrt(c * (c + dp_add))
    nu_qs = np.sqrt(1.0 + c * dp_add)
    fp_s = np.log((nu_s + 1.0) / (nu_s - 1.0)) / (2.0 * LN2)
    fp_qs = np.log((nu_qs + 1.0) / (nu_qs - 1.0)) / (2.0 * LN2)
    d1 = fp_s * (0.5 * c / nu_s) - fp_qs * (0.5 * c / nu_qs)
    return d1


def indep_mp3_5():
    print("\n" + "=" * 78)
    print("INDEP MP3-5: Direct 50,000-Sample (M x N) Gaussian OLS Matrix MC (NO 2D formula!)")
    print("=" * 78)
    r0, T, N = 0.8, 2.0, 20
    c = math.cosh(2.0 * r0)
    w_star = np.full(N, -math.sqrt(T / float(N)), dtype=float)  # exact p-eraser filter, ||w*||^2 = T
    sd_res = math.sqrt(c)
    rng = np.random.default_rng(993501)
    S_MC = 50000
    chunk = 2500

    for M in (35, 50, 80, 160):
        # Directly simulate S_MC independent (M x N) OLS regressions and store only scalar summaries
        # a_s = w*^T w_hat_s, b_s = ||w_hat_s||^2 so Delta_p(g) = c + T - 2 g a_s + g^2 b_s!
        a_all = np.empty(S_MC, dtype=float)
        b_all = np.empty(S_MC, dtype=float)
        for i0 in range(0, S_MC, chunk):
            i1 = min(S_MC, i0 + chunk)
            bs = i1 - i0
            Y = rng.standard_normal((bs, M, N))
            p_tr = Y @ w_star + sd_res * rng.standard_normal((bs, M))
            # Direct OLS: (Y^T Y) w_hat = Y^T p_tr
            G = np.einsum("bmi,bmj->bij", Y, Y)
            rhs = np.einsum("bmi,bm->bi", Y, p_tr)
            w_hat = np.linalg.solve(G, rhs[..., None])[..., 0]
            a_all[i0:i1] = w_hat @ w_star
            b_all[i0:i1] = np.einsum("bi,bi->b", w_hat, w_hat)

        # Sample-matched empirical MSE optimum (cancels MC variance on the baseline!)
        g_mse_emp = float(np.mean(a_all) / np.mean(b_all))
        g_mse_th = T / (T + c * float(N) / float(M - N - 1))

        def mc_grad(g):
            dp = c + T - 2.0 * g * a_all + (g * g) * b_all
            ddp = -2.0 * a_all + 2.0 * g * b_all
            return float(np.mean(indep_I_and_d1(dp, c) * ddp))

        # Bisection on exact sample-average first-order condition
        lo, hi = max(1e-4, g_mse_emp - 0.02), min(0.9999, g_mse_emp + 0.08)
        flo = mc_grad(lo)
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            fm = mc_grad(mid)
            if flo * fm <= 0.0:
                hi = mid
            else:
                lo, flo = mid, fm
        g_qm_mc = 0.5 * (lo + hi)
        dg_mc_ctrl = g_qm_mc - g_mse_emp
        dg_mc_raw = g_qm_mc - g_mse_th

        # Compute closed-form formula independently by FD on I(Delta_p)
        mu_s = c + T * (1.0 - g_mse_th)
        h_fd = 1e-5
        d1_m = float(indep_I_and_d1(np.array([mu_s]), c)[0])
        d2_m = float((indep_I_and_d1(np.array([mu_s + h_fd]), c)[0] - indep_I_and_d1(np.array([mu_s - h_fd]), c)[0]) / (2.0 * h_fd))
        dg_cf = (
            (d2_m / abs(d1_m))
            * (2.0 * c * c * float(N) * (g_mse_th ** 3) / (T * float(M - N - 1) ** 2))
            * ((1.0 - g_mse_th) + g_mse_th * float(N + 2) / float(M - N - 3))
        )
        print(f"  M={M:3d}: g_MSE(th/emp)={g_mse_th:.6f}/{g_mse_emp:.6f}, g_QM_MC={g_qm_mc:.6f} | "
              f"dg_MC(ctrl)={dg_mc_ctrl:+.7f}, dg_MC(raw)={dg_mc_raw:+.7f}, dg_CF={dg_cf:+.7f}, "
              f"CF/MC_ctrl={dg_cf / dg_mc_ctrl:.4f}")


def main():
    t0 = time.time()
    print("Batch MP3 Clean-Room Independent Audit")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"indep_mp3.py SHA-256: {sha256_file(os.path.abspath(__file__))}\n")
    indep_mp3_1_and_2()
    indep_mp3_3()
    indep_mp3_4()
    indep_mp3_5()
    print(f"\nClean-room independent audit completed cleanly in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
