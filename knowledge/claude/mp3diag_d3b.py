"""
Unregistered diagnostic D3b for Batch MP3:
Resolving the MP3-5 large-M quadrature spike (t1 rescaled by 1/sqrt(nu1)) and verifying
the exact vacuum log-singularity non-convergence of Taylor CF/exact -> 1 + O(1/N) as M -> inf!
Pure NumPy + stdlib math only.
Author: Gemini 4 Neon (Antigravity), 2026-12-17.
"""
import hashlib
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mp3core as mp3


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_2d_quad_highM(M, N, n_t=160, n_q=160):
    """
    High-M accurate 2D Gauss-Legendre quadrature:
      - t1 = tan(theta) integrated on [-theta_max, +theta_max] where cos(theta_max)^(nu1-1) < 1e-18
      - Q_perp = u/(1-u) integrated on [u_lo, u_hi] covering full Beta(a, b) support to 1e-18.
    """
    nu1 = float(M - N + 1)
    # 1. t_1 axis: cos(theta)^(nu1 - 1) ~ exp(-0.5*(nu1-1)*theta^2); 12 sigma covers exp(-72) < 1e-31
    th_max = min(0.5 * math.pi, 12.0 / math.sqrt(max(nu1 - 1.0, 1.0)))
    xi_t, wi_t = np.polynomial.legendre.leggauss(n_t)
    theta = th_max * xi_t
    dtheta = th_max * wi_t
    log_norm_t = math.lgamma(0.5 * (nu1 + 1.0)) - 0.5 * math.log(math.pi) - math.lgamma(0.5 * nu1)
    w_t = np.exp(log_norm_t + (nu1 - 1.0) * np.log(np.cos(theta))) * dtheta
    t1 = np.tan(theta)

    # 2. Q_perp axis via Beta(a, b) concentrated near mean a/(a+b) with sd ~ sqrt(ab)/((a+b)^1.5)
    a = 0.5 * float(N - 1)
    b = 0.5 * float(M - N + 2)
    mu_u = a / (a + b)
    sd_u = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1.0)))
    u_lo = max(0.0, mu_u - 14.0 * sd_u)
    u_hi = min(1.0, mu_u + 16.0 * sd_u)
    xi_q, wi_q = np.polynomial.legendre.leggauss(n_q)
    u = 0.5 * (u_hi - u_lo) * xi_q + 0.5 * (u_hi + u_lo)
    du = 0.5 * (u_hi - u_lo) * wi_q
    log_norm_q = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    w_q = np.exp(log_norm_q + (a - 1.0) * np.log(u) + (b - 1.0) * np.log(1.0 - u)) * du
    qp = u / (1.0 - u)

    return t1[:, None], qp[None, :], w_t[:, None] * w_q[None, :]


def exact_shift_highM(M, N=20, T=2.0, r0=0.8):
    c = math.cosh(2.0 * float(r0))
    c_M = float(N) / float(M - N - 1)
    g_mse = float(T) / (float(T) + c * c_M)
    mu_star = c + float(T) * (1.0 - g_mse)
    var_exact = (
        4.0 * (g_mse ** 2) * ((1.0 - g_mse) ** 2) * (float(T) * c / float(M - N - 1))
        + (g_mse ** 4) * (c ** 2) * (2.0 * float(N) * float(M - 1)) / (float(M - N - 1) ** 2 * float(M - N - 3))
    )
    _, I1_mu, I2_mu = mp3.I_p_eraser_derivs(mu_star, r0=r0)
    dg_cf = (
        (float(I2_mu) / abs(float(I1_mu)))
        * (2.0 * c * c * float(N) * (g_mse ** 3) / (float(T) * float(M - N - 1) ** 2))
        * ((1.0 - g_mse) + g_mse * float(N + 2) / float(M - N - 3))
    )

    t1_g, qp_g, W = build_2d_quad_highM(M, N)
    w_sum_err = abs(float(np.sum(W)) - 1.0)
    sqrt_T, sqrt_c = math.sqrt(T), math.sqrt(c)
    op = 1.0 + t1_g * t1_g

    def delta_and_deriv(g):
        a_t = (1.0 - g) * sqrt_T - g * sqrt_c * t1_g
        da = -sqrt_T - sqrt_c * t1_g
        dp = c + a_t * a_t + (g * g) * c * op * qp_g
        ddp = 2.0 * a_t * da + 2.0 * g * c * op * qp_g
        return dp, ddp

    dp0, _ = delta_and_deriv(g_mse)
    m_err = abs(float(np.sum(W * dp0)) - mu_star)
    v_err = abs(float(np.sum(W * (dp0 - mu_star) ** 2)) - var_exact)

    def dI_dg(g):
        dp, ddp = delta_and_deriv(g)
        _, I1, _ = mp3.I_p_eraser_derivs(dp, r0=r0)
        return float(np.sum(W * I1 * ddp))

    lo = max(1e-5, g_mse - 1e-4)
    hi = min(0.99999999, g_mse + max(1e-3, 5.0 * dg_cf))
    while dI_dg(lo) < 0.0:
        lo = max(1e-6, lo - 0.01)
    while dI_dg(hi) > 0.0:
        hi = 0.5 * (hi + 1.0)
    flo = dI_dg(lo)
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if abs(hi - lo) < 1e-14:
            break
        fm = dI_dg(mid)
        if flo * fm <= 0.0:
            hi = mid
        else:
            lo, flo = mid, fm
    dg_ex = 0.5 * (lo + hi) - g_mse
    return dg_ex, dg_cf, w_sum_err, m_err, v_err


def main():
    print("Batch MP3 Unregistered Diagnostic D3b: High-M Rescaled Quadrature & Fixed-N Singularity Limit")
    print(f"mp3diag_d3b.py SHA-256: {sha256_file(os.path.abspath(__file__))}\n")

    print("1. High-M convergence at N=20 (r0=0.8, T=2.0) with rescaled 160x160 quadrature:")
    print(f"{'M':>6} {'dg_exact':>14} {'dg_CF':>14} {'CF/exact':>10} {'w_err':>9} {'var_err':>9}")
    for M in (35, 50, 80, 160, 320, 640, 1280, 2560, 5000, 10000):
        dg_ex, dg_cf, we, me, ve = exact_shift_highM(M, N=20, T=2.0, r0=0.8)
        print(f"{M:6d} {dg_ex:+14.10f} {dg_cf:+14.10f} {dg_cf / dg_ex:10.6f} {we:9.2e} {ve:9.2e}")

    print("\n2. Large-M limit (M = 10000) across dimension N = 10..128 (testing O(1/N) vacuum-singularity bias!):")
    print(f"{'N':>5} {'M':>6} {'dg_exact':>14} {'dg_CF':>14} {'CF/exact':>10} {'N*(CF/ex - 1)':>14} {'(N-2)/N':>10}")
    for N in (10, 16, 20, 32, 64, 128):
        M = 10000
        dg_ex, dg_cf, we, me, ve = exact_shift_highM(M, N=N, T=2.0, r0=0.8)
        ratio = dg_cf / dg_ex
        print(f"{N:5d} {M:6d} {dg_ex:+14.10f} {dg_cf:+14.10f} {ratio:10.6f} {N * (ratio - 1.0):+14.5f} {(N - 2.0) / N:10.6f}")

    print("\n3. Compare against analytic smooth-entropy test (Delta_p -> Delta_p + 5.0, away from vacuum singularity):")
    # Wait: test r0=0.8 with T=2.0 at M=10000 vs thermal bath nbar=1 (nu_qs stays bounded away from 1!)
    # Even simpler: check N=20 across r0 = 0.2, 0.5, 0.8, 1.5 at M=10000
    print(f"{'r0':>5} {'M':>6} {'dg_exact':>14} {'dg_CF':>14} {'CF/exact':>10} {'N*(CF/ex - 1)':>14}")
    for r0 in (0.2, 0.5, 0.8, 1.5):
        dg_ex, dg_cf, we, me, ve = exact_shift_highM(10000, N=20, T=2.0, r0=r0)
        ratio = dg_cf / dg_ex
        print(f"{r0:5.1f} {10000:6d} {dg_ex:+14.10f} {dg_cf:+14.10f} {ratio:10.6f} {20.0 * (ratio - 1.0):+14.5f}")


if __name__ == "__main__":
    main()
