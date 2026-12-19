"""Registered scoring script for Batch AM (§44: Many-mode interleavings).

Evaluates derivable checks AM0a-AM0d and registered forecasts AM1-AM5 against
frozen criteria in `predictions_gauss_am.md` (SHA-256 95075fe841d37248...).
"""

from __future__ import annotations

import math
import time
import numpy as np

import amcore as am


def run_checks() -> dict[str, bool]:
    print("=" * 78)
    print("BATCH AM — DERIVABLE CHECKS (AM0a - AM0d)")
    print("=" * 78)
    results: dict[str, bool] = {}

    # ------------------------------------------------------------------
    # AM0a: Exact 4-mode reduction vs explicit (2N + 3)-mode BS chain
    # ------------------------------------------------------------------
    max_d_err = 0.0
    max_x_err = 0.0
    min_nu_all = 1e9
    n_cases_0a = 0
    for N in (3, 5, 8):
        taus = np.array([0.84 - 0.045 * j + 0.025 * ((-1) ** j) for j in range(N)], dtype=np.float64)
        eta = float(np.prod(taus))
        for nbar in (0.5, 1.5):
            for k_pos in range(1, N + 1):
                alpha_k = float(np.prod(taus[: k_pos - 1])) if k_pos > 1 else 1.0
                w_k = alpha_k * (1.0 - float(taus[k_pos - 1]))
                for y in (0.0, 0.4, 1.0):
                    X_ch, P_ch, d_ch = am.chain_Nmode_xp(taus, k_pos, nbar, r=0.5, y=y)
                    X_4m, P_4m, _, _ = am.state_4mode(eta, w_k, alpha_k, nbar, r=0.5, y=y)
                    d_4m = am.delta_4mode(eta, w_k, alpha_k, nbar, r=0.5, y=y)
                    max_d_err = max(max_d_err, abs(d_ch - d_4m))
                    max_x_err = max(max_x_err, float(np.max(np.abs(X_ch - X_4m))))
                    nus = am.symp_eigs_xp(X_4m, P_4m, raw=True)
                    min_nu_all = min(min_nu_all, float(np.min(nus)))
                    n_cases_0a += 1

    pass_0a = (max_d_err < 1e-12) and (max_x_err < 1e-12) and (min_nu_all >= 1.0 - 1e-12)
    results["AM0a"] = pass_0a
    print(
        f"AM0a ({n_cases_0a} chain states): max |d_chain - d_4mode| = {max_d_err:.3e} bits, "
        f"max ||X_diff||_inf = {max_x_err:.3e}, min_nu = {min_nu_all:.15f} -> {'PASS' if pass_0a else 'FAIL'}"
    )

    # ------------------------------------------------------------------
    # AM0b: y = 0 universal position independence across nbar (incl. sliver)
    # ------------------------------------------------------------------
    eta_b = 0.15
    w0_b = 0.22
    alphas_b = np.linspace(eta_b + w0_b, 1.0, 5)
    max_spread_0b = 0.0
    for nbar in (0.0, 0.002, 0.5, 2.0):
        vals = [am.delta_4mode(eta_b, w0_b, float(alp), nbar, r=0.5, y=0.0) for alp in alphas_b]
        spread = max(vals) - min(vals)
        max_spread_0b = max(max_spread_0b, spread)
    pass_0b = max_spread_0b < 1e-13
    results["AM0b"] = pass_0b
    print(f"AM0b (y = 0 position spread across nbar in {{0, 0.002, 0.5, 2}}): max_spread = {max_spread_0b:.3e} bits -> {'PASS' if pass_0b else 'FAIL'}")

    # ------------------------------------------------------------------
    # AM0c: y = 1 endpoint tie & I0a benchmark + c = a reversal duality
    # ------------------------------------------------------------------
    max_end_diff = 0.0
    d4_vals: dict[float, float] = {}
    for nbar, r_val in ((0.5, 0.5), (1.0, 0.5), (2.0, 0.5), (1.0, 1.0)):
        e0, _ = am.eta_star_free_x(nbar, 1.0, 0.0, r=r_val)
        e1, _ = am.eta_star_free_x(nbar, 1.0, 1.0, r=r_val)
        max_end_diff = max(max_end_diff, abs(e0 - e1))
        if r_val == 0.5:
            d4_vals[nbar] = e1

    i0a_ref = {0.5: 0.1732, 1.0: 0.3012, 2.0: 0.4795}
    max_i0a_err = max(abs(d4_vals[nb] - i0a_ref[nb]) for nb in (0.5, 1.0, 2.0))

    # c = a reversal duality: nbar = 0.5 -> a = 2.0, r = 0.5 * arccosh(2.0)
    r_ca = 0.5 * math.acosh(2.0)
    rng_c = np.random.default_rng(44003)
    max_rev_err = 0.0
    for _ in range(12):
        t_pre, t_k, t_post = rng_c.uniform(0.35, 0.92, size=3)
        _, _, d_fwd = am.chain_Nmode_xp([t_pre, t_k, t_post], 2, nbar=0.5, r=r_ca, y=1.0)
        _, _, d_rev = am.chain_Nmode_xp([t_post, t_k, t_pre], 2, nbar=0.5, r=r_ca, y=1.0)
        max_rev_err = max(max_rev_err, abs(d_fwd - d_rev))

    pass_0c = (max_end_diff < 1e-6) and (max_i0a_err < 5e-4) and (max_rev_err < 1e-13)
    results["AM0c"] = pass_0c
    print(
        f"AM0c (y = 1 dualities): max |eta*(u=0) - eta*(u=1)| = {max_end_diff:.3e}, "
        f"D4 = ({d4_vals[0.5]:.4f}, {d4_vals[1.0]:.4f}, {d4_vals[2.0]:.4f}) [max_ref_err = {max_i0a_err:.3e}], "
        f"c=a rev_err = {max_rev_err:.3e} bits -> {'PASS' if pass_0c else 'FAIL'}"
    )

    # ------------------------------------------------------------------
    # AM0d: Family-J 2x2 Schur vs 8x8 symplectic Schur & Addendum V D1
    # ------------------------------------------------------------------
    rng_d = np.random.default_rng(20261218)
    X_t, P_t, _, _ = am.state_4mode(0.22, 0.25, 0.72, nbar=1.0, r=0.5, y=0.8)
    max_j_err = 0.0
    for _ in range(20):
        a_j = float(rng_d.uniform(-0.4, 2.2))
        b_j = float(rng_d.uniform(-0.4, 2.2))
        s_j = float(rng_d.uniform(-2.5, 2.5))
        nu_j = float(rng_d.uniform(1.0, 3.5))
        ds_j = (nu_j - 1.0) * abs(1.0 - a_j * b_j)
        d_fast = am.delta_J_params(X_t, P_t, a_j, b_j, s_j, ds_j)
        d_8x8 = am.delta_J_full_8x8(X_t, P_t, a_j, b_j, s_j, ds_j)
        max_j_err = max(max_j_err, abs(d_fast - d_8x8))

    eta0_1 = am.eta_star_empty(1.0, r=0.5)
    eta_bell_1 = am.eta_star_Bell_free_x(1.0, y=1.0, u=1.0, r=0.5)
    eta_J_1 = am.eta_star_J_free_x(1.0, y=1.0, u=1.0, r=0.5)
    G_bell_1 = eta_bell_1 / eta0_1 - 1.0
    G_J_1 = eta_J_1 / eta0_1 - 1.0
    v_err = max(abs(G_bell_1 - 5.024897), abs(G_J_1 - 5.063117))

    pass_0d = (max_j_err < 1e-12) and (v_err < 5e-4)
    results["AM0d"] = pass_0d
    print(
        f"AM0d (Family-J check): max |d_2x2 - d_8x8| = {max_j_err:.3e} bits, "
        f"G_Bell(1,1) = {G_bell_1:.6f} [ref 5.024897], G_J(1,1) = {G_J_1:.6f} [ref 5.063117], "
        f"max_V_err = {v_err:.3e} -> {'PASS' if pass_0d else 'FAIL'}"
    )
    print()
    return results


def score_AM1() -> str:
    print("-" * 78)
    print("FORECAST AM1: Interior Arch at y = 1 for N >= 3 (free x in [0, 1], r = 0.5)")
    print("-" * 78)
    us = [0.0, 0.25, 0.50, 0.75, 1.0]
    nbars = [0.5, 1.0, 2.0]
    table: dict[float, dict[float, tuple[float, float]]] = {}

    header = "  nbar | " + " | ".join(f"u={u:4.2f} (eta*, x*)" for u in us) + " | max_int_gain"
    print(header)
    print("  " + "-" * (len(header) - 2))

    end_ties_hold = True
    end_ties_snap = True
    all_int_gt_1pct = True
    peak_in_band = True
    any_int_beats_d4 = True

    for nb in nbars:
        table[nb] = {}
        for u in us:
            es, xs = am.eta_star_free_x(nb, 1.0, u, r=0.5)
            table[nb][u] = (es, xs)
        e0 = table[nb][0.0][0]
        e1 = table[nb][1.0][0]
        end_diff = abs(e0 - e1)
        int_gains = [table[nb][u][0] / e1 - 1.0 for u in (0.25, 0.50, 0.75)]
        max_gain = max(int_gains)
        min_gain = min(int_gains)

        end_ties_hold = end_ties_hold and (end_diff < 1e-5)
        end_ties_snap = end_ties_snap and (end_diff < 1e-4)
        all_int_gt_1pct = all_int_gt_1pct and (min_gain > 0.01)
        peak_in_band = peak_in_band and (0.05 <= max_gain <= 0.35)
        any_int_beats_d4 = any_int_beats_d4 and (max(table[nb][u][0] for u in (0.25, 0.50, 0.75)) > e1 + 1e-4)

        cells = " | ".join(f"{table[nb][u][0]:.5f} ({table[nb][u][1]:.3f})" for u in us)
        print(f"  {nb:4.1f} | {cells} | +{100.0 * max_gain:5.2f}%")

    if end_ties_hold and all_int_gt_1pct and peak_in_band:
        verdict = "HOLD"
    elif end_ties_snap and any_int_beats_d4:
        verdict = "SNAP"
    else:
        verdict = "KILL"
    print(f"AM1 VERDICT: {verdict}\n")
    return verdict


def score_AM2() -> str:
    print("-" * 78)
    print("FORECAST AM2: Partial-Purifier Monotonicity & Critical Share y_c(u) (nbar=1, r=0.5)")
    print("-" * 78)
    us = [0.0, 0.25, 0.50, 0.75, 1.0]
    eta0 = am.eta_star_empty(1.0, r=0.5)
    eta_30 = [am.eta_star_free_x(1.0, 0.30, u, r=0.5)[0] for u in us]
    eta_50 = [am.eta_star_free_x(1.0, 0.50, u, r=0.5)[0] for u in us]
    yc_vals = [am.yc_for_pos(1.0, u, r=0.5, eps=0.05, ext=1.01) for u in us]

    print(f"  eta*_empty(nbar=1.0, r=0.5) = {eta0:.6f}")
    print("    u   | eta*(y=0.30) [G_30]  | eta*(y=0.50) [G_50]  | y_c(u) for 1% ext")
    print("  ------+----------------------+----------------------+------------------")
    for i, u in enumerate(us):
        g30 = eta_30[i] / eta0 - 1.0
        g50 = eta_50[i] / eta0 - 1.0
        print(f"  {u:5.2f} | {eta_30[i]:.6f} (+{100*g30:5.2f}%) | {eta_50[i]:.6f} (+{100*g50:5.2f}%) | {yc_vals[i]:.6f}")

    mono_30 = all(eta_30[i] < eta_30[i + 1] for i in range(4))
    mono_50 = all(eta_50[i] < eta_50[i + 1] for i in range(4))
    mono_yc = all(yc_vals[i] > yc_vals[i + 1] for i in range(4))
    yc_ratio = yc_vals[0] / yc_vals[4]
    print(f"  mono(y=0.30) = {mono_30}, mono(y=0.50) = {mono_50}, mono(y_c) = {mono_yc}, y_c(0)/y_c(1) = {yc_ratio:.3f}x")

    if (
        mono_30
        and mono_50
        and mono_yc
        and (yc_ratio > 7.0)
        and (0.025 <= yc_vals[4] <= 0.030)
        and (0.21 <= yc_vals[0] <= 0.30)
    ):
        verdict = "HOLD"
    elif mono_30 and mono_yc and (yc_ratio > 5.0):
        verdict = "SNAP"
    else:
        verdict = "KILL"
    print(f"AM2 VERDICT: {verdict}\n")
    return verdict


def score_AM3() -> str:
    print("-" * 78)
    print("FORECAST AM3: Direct Test & Refutation of Pure Noise-Weight Hypothesis (I §14.5.2)")
    print("-" * 78)

    # Part (a): Iso-theta configurations at (eta=0.15, nbar=1.0, r=0.5, y=0.50)
    eta_a = 0.15
    nbar_a = 1.0
    y_a = 0.50
    thetas = [0.15, 0.25, 0.35]

    print("  Part (a): Iso-noise-weight triples at (eta=0.15, nbar=1.0, r=0.5, y=0.50)")
    print("  theta | (w_A, alp_A) -> d_A    | (w_B, alp_B) -> d_B    | (w_C, alp_C) -> d_C    | d_C - d_A | th_err")
    print("  ------+------------------------+------------------------+------------------------+-----------+---------")

    hold_a = True
    snap_a = True
    for th in thetas:
        f_t = th * (1.0 - eta_a)
        w_A = (eta_a * f_t) / (1.0 - f_t)
        alp_A = eta_a + w_A

        w_C = f_t / (eta_a + f_t)
        alp_C = 1.0

        w_B = 0.5 * (w_A + w_C)
        alp_B = 0.5 * (w_B + math.sqrt(w_B * w_B + 4.0 * eta_a * w_B / f_t))

        _, _, _, f_A = am.state_4mode(eta_a, w_A, alp_A, nbar_a, r=0.5, y=y_a)
        _, _, _, f_B = am.state_4mode(eta_a, w_B, alp_B, nbar_a, r=0.5, y=y_a)
        _, _, _, f_C = am.state_4mode(eta_a, w_C, alp_C, nbar_a, r=0.5, y=y_a)
        th_A = f_A / (1.0 - eta_a)
        th_B = f_B / (1.0 - eta_a)
        th_C = f_C / (1.0 - eta_a)
        th_err = abs(th_A - th_B) + abs(th_A - th_C)

        d_A = am.delta_4mode(eta_a, w_A, alp_A, nbar_a, r=0.5, y=y_a)
        d_B = am.delta_4mode(eta_a, w_B, alp_B, nbar_a, r=0.5, y=y_a)
        d_C = am.delta_4mode(eta_a, w_C, alp_C, nbar_a, r=0.5, y=y_a)

        print(
            f"  {th:5.2f} | ({w_A:.4f},{alp_A:.4f}) {d_A:.5f} | "
            f"({w_B:.4f},{alp_B:.4f}) {d_B:.5f} | "
            f"({w_C:.4f},{alp_C:.4f}) {d_C:.5f} | +{d_C - d_A:.5f} | {th_err:.1e}"
        )

        hold_a = (
            hold_a
            and (th_err < 1e-14)
            and (d_A < d_B < d_C)
            and ((d_C - d_A) > 0.015)
            and ((d_B - d_A) > 0.004)
        )
        snap_a = snap_a and (max(abs(d_C - d_A), abs(d_B - d_A)) > 0.003)

    # Part (b): Uniform N = 4 equal-loss bath at nbar = 0.5, r = 0.5
    N_b = 4
    nbar_b = 0.5
    eta0_b = am.eta_star_empty(nbar_b, r=0.5)
    eta_d4_b, _ = am.eta_star_free_x(nbar_b, 1.0, 1.0, r=0.5)
    eta_q30 = [am.eta_star_fixed_q(nbar_b, 0.30, k, N_b, r=0.5) for k in range(1, N_b + 1)]
    eta_q100 = [am.eta_star_fixed_q(nbar_b, 1.00, k, N_b, r=0.5) for k in range(1, N_b + 1)]

    print(f"\n  Part (b): Uniform N = 4 equal-loss bath (nbar=0.5, r=0.5; eta*_empty={eta0_b:.6f}, D4={eta_d4_b:.6f})")
    print("    k | theta_k(eta=0.17) | eta*_{q,k}(y=0.30) | eta*_{q,k}(y=1.00)")
    print("  ----+-------------------+--------------------+-------------------")
    for k in range(1, N_b + 1):
        wk, ak = am.equal_loss_params(0.17, k, N_b)
        _, _, _, fk = am.state_4mode(0.17, wk, ak, nbar_b, r=0.5, y=1.0)
        th_k = fk / (1.0 - 0.17)
        print(f"    {k} |      {th_k:.5f}      |      {eta_q30[k-1]:.6f}      |      {eta_q100[k-1]:.6f}")

    mono_30 = all(eta_q30[i] < eta_q30[i + 1] for i in range(3))
    max_int_100 = max(eta_q100[1], eta_q100[2])
    k_star_100 = int(np.argmax(eta_q100)) + 1
    print(f"  y=0.30 strict mono = {mono_30}; y=1.00 argmax k*_q = {k_star_100} (max_int = {max_int_100:.6f} vs D4 = {eta_d4_b:.6f}, k=4 = {eta_q100[3]:.6f})")

    hold_b = mono_30 and (max_int_100 > eta_d4_b > eta_q100[0]) and (eta_d4_b >= eta_q100[3] - 1e-12)
    snap_b = mono_30 and (max_int_100 > eta_q100[3])

    if hold_a and hold_b:
        verdict = "HOLD"
    elif snap_a and snap_b:
        verdict = "SNAP"
    else:
        verdict = "KILL"
    print(f"AM3 VERDICT: {verdict}\n")
    return verdict


def score_AM4() -> str:
    print("-" * 78)
    print("FORECAST AM4: Quantum-vs-Classical Position Split on N = 4 Equal-Loss Bath")
    print("-" * 78)
    N = 4
    nbar = 0.5
    eta0 = am.eta_star_empty(nbar, r=0.5)
    eta_q = [am.eta_star_fixed_q(nbar, 1.0, k, N, r=0.5) for k in range(1, N + 1)]
    eta_J = []
    params_J = []
    for k in range(1, N + 1):
        es, bp = am.eta_star_fixed_J(nbar, 1.0, k, N, r=0.5)
        eta_J.append(es)
        params_J.append(bp)

    print(f"  nbar = 0.5, r = 0.5, y = 1.0, N = 4 equal-loss collisions (eta*_empty = {eta0:.6f})")
    print("    k | eta*_{q,k} (G_q)       | eta*_{J,k} (G_J)       | opt Family-J (a_J, b_J, s_J, dsigma)")
    print("  ----+------------------------+------------------------+-------------------------------------")
    for k in range(1, N + 1):
        gq = eta_q[k - 1] / eta0 - 1.0
        gj = eta_J[k - 1] / eta0 - 1.0
        aj, bj, sj, ds = params_J[k - 1]
        print(
            f"    {k} | {eta_q[k-1]:.6f} (+{100*gq:6.2f}%) | {eta_J[k-1]:.6f} (+{100*gj:6.2f}%) | "
            f"({aj:.4f}, {bj:.4f}, {sj:+.3f}, {ds:.2e})"
        )

    mono_J = all(eta_J[i] < eta_J[i + 1] for i in range(3))
    k_star_q = int(np.argmax(eta_q)) + 1
    k_star_J = int(np.argmax(eta_J)) + 1
    int_peak_q = (k_star_q in (2, 3)) and (max(eta_q[1], eta_q[2]) > max(eta_q[0], eta_q[3]))
    ratio_J4_qmax = eta_J[3] / max(eta_q)
    ratio_J1_empty = eta_J[0] / eta0
    print(
        f"  mono_J = {mono_J} (k*_J = {k_star_J}), k*_q = {k_star_q}, "
        f"eta*_{{J,4}} / max_q = {ratio_J4_qmax:.4f}, eta*_{{J,1}} / eta*_empty = {ratio_J1_empty:.4f}"
    )

    if mono_J and int_peak_q and (ratio_J4_qmax > 1.10) and (ratio_J1_empty > 1.20):
        verdict = "HOLD"
    elif mono_J and (k_star_q < 4) and (max(eta_q[:3]) > eta_q[3]) and (ratio_J4_qmax > 1.0) and (ratio_J1_empty > 1.0):
        verdict = "SNAP"
    else:
        verdict = "KILL"
    print(f"AM4 VERDICT: {verdict}\n")
    return verdict


def score_AM5() -> str:
    print("-" * 78)
    print("FORECAST AM5: Closed-Form Small-Share Key Law & Multi-Mode Reversal of Release 1.1")
    print("-" * 78)

    # Part (a): Closed-form asymptotic w*ln(1/w) coefficient at F-last (y=1, u=1)
    tuples_a = [
        (0.0, 0.5, 0.20),
        (0.5, 0.5, 0.20),
        (1.0, 0.5, 0.20),
        (1.0, 0.5, 0.45),
        (1.0, 1.0, 0.20),
    ]
    w0 = 1e-5
    w1 = w0 / 10.0
    rel_errs = []

    print("  Part (a): Exact small-share coefficient A*(nbar, r) = [(nbar+1)sinh^2(r) + nbar*cosh^2(r)] / ln(2)")
    print("  (nbar,  r , eta ) |   A_exact   | A_hat(1e-5) |  rel_err ")
    print("  ------------------+-------------+-------------+----------")
    for nb, rv, et in tuples_a:
        a_exact = ((nb + 1.0) * (math.sinh(rv) ** 2) + nb * (math.cosh(rv) ** 2)) / math.log(2.0)
        i0 = am.I0_empty(et, nb, r=rv)
        d0 = am.delta_4mode(et, w0, et + w0, nb, r=rv, y=1.0)
        d1 = am.delta_4mode(et, w1, et + w1, nb, r=rv, y=1.0)
        f0 = (i0 - d0) / w0
        f1 = (i0 - d1) / w1
        a_hat = (f1 - f0) / math.log(10.0)
        r_err = abs(a_hat - a_exact) / a_exact
        rel_errs.append(r_err)
        print(f"  ({nb:4.1f}, {rv:3.1f}, {et:4.2f}) | {a_exact:11.6f} | {a_hat:11.6f} | {r_err:.3e}")

    max_rel_err = max(rel_errs)

    # Part (b): N-mode equal-loss bath at nbar = 0.05, r = 0.5, y = 1.0 (14.6x above 0.003421 sliver)
    nb_b = 0.05
    eta0_b = am.eta_star_empty(nb_b, r=0.5)
    Ns = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048]
    G_q: dict[int, float] = {}
    G_J: dict[int, float] = {}

    print(f"\n  Part (b): Multi-mode equal-loss bath at nbar = 0.05, r = 0.5, y = 1.0 (eta*_empty = {eta0_b:.6f})")
    print("    N  |     G_q(N)    |     G_J(N)    | G_q(N) / G_J(N) | winner")
    print("  -----+---------------+---------------+-----------------+---------")
    first_win_N: int | None = None
    for N in Ns:
        eq_n = am.eta_star_fixed_q(nb_b, 1.0, N, N, r=0.5)
        ej_n, _ = am.eta_star_fixed_J(nb_b, 1.0, N, N, r=0.5)
        gq = eq_n / eta0_b - 1.0
        gj = ej_n / eta0_b - 1.0
        G_q[N] = gq
        G_J[N] = gj
        ratio = gq / gj if gj > 0 else float("inf")
        win = "QUANTUM" if gq > gj else "CLASS-J"
        if gq > gj and first_win_N is None:
            first_win_N = N
        print(f"  {N:4d} | {gq:13.6e} | {gj:13.6e} |     {ratio:7.4f}     | {win}")

    ratio_N2 = G_J[2] / G_q[2]
    ratio_1024 = G_q[1024] / G_J[1024]
    wins_from_512 = all(G_q[N] > G_J[N] for N in (512, 1024, 2048))
    print(
        f"  max_rel_err_5a = {max_rel_err:.3e}; G_J(2)/G_q(2) = {ratio_N2:.4f}, "
        f"first quantum N_x = {first_win_N}, G_q(1024)/G_J(1024) = {ratio_1024:.4f}"
    )

    if (
        (max_rel_err < 1e-3)
        and (ratio_N2 > 1.5)
        and (first_win_N is not None and 8 <= first_win_N <= 512)
        and wins_from_512
        and (ratio_1024 > 1.50)
    ):
        verdict = "HOLD"
    elif (max_rel_err < 1e-2) and (G_J[2] > G_q[2]) and (G_q[2048] > G_J[2048]):
        verdict = "SNAP"
    else:
        verdict = "KILL"
    print(f"AM5 VERDICT: {verdict}\n")
    return verdict


def main() -> None:
    t0 = time.perf_counter()
    checks = run_checks()
    v1 = score_AM1()
    v2 = score_AM2()
    v3 = score_AM3()
    v4 = score_AM4()
    v5 = score_AM5()
    dt = time.perf_counter() - t0

    verdicts = {"AM1": v1, "AM2": v2, "AM3": v3, "AM4": v4, "AM5": v5}
    n_hold = sum(1 for v in verdicts.values() if v == "HOLD")
    n_snap = sum(1 for v in verdicts.values() if v == "SNAP")
    n_kill = sum(1 for v in verdicts.values() if v == "KILL")
    all_checks = all(checks.values())

    print("=" * 78)
    print("BATCH AM SUMMARY SCORECARD")
    print("=" * 78)
    print("Checks (not counted): " + ", ".join(f"{k}={ 'PASS' if v else 'FAIL' }" for k, v in checks.items()))
    for k, v in verdicts.items():
        print(f"  {k}: {v}")
    print(f"Totals: 5 lines -> {n_hold} HELD, {n_snap} SNAPPED, {n_kill} KILLED | All checks pass: {all_checks}")
    print(f"Elapsed runtime: {dt:.2f} s")


if __name__ == "__main__":
    main()
