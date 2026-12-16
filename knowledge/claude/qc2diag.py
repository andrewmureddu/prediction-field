"""
qc2diag.py — Unregistered post-scoring diagnostics (D1..D4) for Batch QC2.

Run strictly AFTER scoring qc2score.py and indep_qc2.py. Clearly labeled as
unregistered exploration.

D1: Dissecting QC2-2's kill — decomposing dMBF = [I(Q:SR) - I_forget] - I(Q:R)
    and comparing 0 vs 2 pre-scrambling layers before Release begins (100 circuits).
D2: Full (rho_corr, p_err) phase diagram of Bare 1q vs Passive 3q DFS vs Active
    4q LNCY on Sherbrooke T1=100us, T2=75us (locating exact rho_corr crossover).
D3: Dissecting QC2-4's snap — OU persistence scan a in [0.0..0.99] at sigma=1.5,
    locating temporal X/Y crossover a_x and the a >= 0.97 regime where gain > +0.20.
D4: Dissecting QC2-5's kill — coarse tree statistics (mean[0*] vs mean[1*]),
    ablation of UCT (emp-mean vs robust) and CG-HSTS (c_ucb=0.5 vs 1.0, robust
    recommendation), plus scarce-shot regime (n_shots=4, T=64).

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np
import qc2core as qc


def diag_d1():
    print("=" * 72)
    print("UNREGISTERED D1: QC2-2 PRE-SCRAMBLING & I(Q:R) DECOMPOSITION (100 CIRCUITS)")
    print("=" * 72)
    m0_list, m1_list, blk_list = qc.precompute_z_masks_5q()
    ket0 = np.zeros(32, dtype=np.complex128)
    ket0[0] = ket0[24] = 1.0 / np.sqrt(2.0)
    rho_init = np.outer(ket0, ket0.conj())

    for pre_layers in (0, 2):
        print(f"\n  Pre-scrambling layers = {pre_layers} (p_noise=0, D_meas=6, 100 circuits):")
        print("    p_meas | S(Q|R)  | I(Q:R)  | I(Q:S|R) | I_fgt   | dMBF    | I(Q:SR)-I_fgt")
        rng = np.random.default_rng(9100 + pre_layers)
        n_c = 100
        # Build circuits
        circs = []
        for _ in range(n_c):
            ls = []
            for d in range(pre_layers + 6):
                ua, ub = qc.random_haar_u4(rng), qc.random_haar_u4(rng)
                if d % 2 == 0:
                    ls.append(np.kron(qc.I2, np.kron(ua, ub)))
                else:
                    ls.append(qc.embed_2q_unitary_on_5q(ua, 2, 3) @ qc.embed_2q_unitary_on_5q(ub, 4, 1))
            circs.append(ls)

        for pm in (0.05, 0.10, 0.20, 0.35, 0.50):
            sq_a, im_a, ig_a = [], [], []
            for c in range(n_c):
                rm = rho_init.copy()
                rf = rho_init.copy()
                for d in range(pre_layers):
                    U = circs[c][d]
                    rm = U @ rm @ U.conj().T
                    rf = U @ rf @ U.conj().T
                mask = rng.random((6, 4)) < pm
                ub = rng.random((6, 4))
                for d in range(6):
                    U = circs[c][pre_layers + d]
                    rm = U @ rm @ U.conj().T
                    rf = U @ rf @ U.conj().T
                    for j in range(4):
                        if mask[d, j]:
                            rf = rf * blk_list[j]
                            p0 = float(np.sum(np.real(np.diag(rm))[m0_list[j]]))
                            p0 = min(max(p0, 0.0), 1.0)
                            if ub[d, j] < p0 and p0 > 1e-15:
                                m = m0_list[j]
                                rm = (rm * np.outer(m, m)) / p0
                            else:
                                m = m1_list[j]
                                rm = (rm * np.outer(m, m)) / max(1.0 - p0, 1e-15)
                rq, _ = qc.partial_trace_2_d(rm, 16)
                sq = qc.vn_entropy_bits(rq)
                im = qc.mutual_info_2_d(rm, 16)
                ig = qc.mutual_info_2_d(rf, 16)
                sq_a.append(sq)
                im_a.append(im)
                ig_a.append(ig)
            sq_m, im_m, ig_m = float(np.mean(sq_a)), float(np.mean(im_a)), float(np.mean(ig_a))
            iqr = 1.0 - sq_m  # since S(Q) = 1.0 bit identically
            dmbf = im_m - ig_m
            holevo_gap = dmbf + iqr  # I(Q:SR) - I_forget
            print(
                f"    {pm:6.2f} | {sq_m:7.4f} | {iqr:7.4f} | {im_m:8.4f} | "
                f"{ig_m:7.4f} | {dmbf:+7.4f} | {holevo_gap:+13.4f}"
            )


def diag_d2():
    print("\n" + "=" * 72)
    print("UNREGISTERED D2: PHASE DIAGRAM OF BARE 1q vs PASSIVE DFS vs ACTIVE LNCY")
    print("=" * 72)
    I_1q = qc.evolve_bare1_100(100.0, 75.0)
    print(f"Sherbrooke T1=100us, T2=75us, 40us: Bare 1-qubit I_1q = {I_1q:.6f} bits\n")
    print("  rho_corr | I_DFS(pass) | I_LNCY(p=0) | I_LNCY(p=3e-4) | Winner(p=0) | Winner(p=3e-4)")
    for rc in (0.0, 0.25, 0.50, 0.70, 0.85, 0.95, 0.99):
        idfs = qc.evolve_dfs3_100(100.0, 75.0, rc)
        il0 = qc.evolve_lncy_100(100.0, 75.0, rc, 0.0)
        il3 = qc.evolve_lncy_100(100.0, 75.0, rc, 3e-4)
        w0 = max([("1q", I_1q), ("DFS", idfs), ("LNCY", il0)], key=lambda z: z[1])[0]
        w3 = max([("1q", I_1q), ("DFS", idfs), ("LNCY", il3)], key=lambda z: z[1])[0]
        print(f"  {rc:8.2f} | {idfs:11.6f} | {il0:11.6f} | {il3:14.6f} | {w0:11s} | {w3}")

    # Bisect rho_corr* where I_DFS == I_LNCY(p=0) on Sherbrooke T1=100, T2=75
    lo, hi = 0.0, 0.99
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if qc.evolve_lncy_100(100.0, 75.0, mid, 0.0) > qc.evolve_dfs3_100(100.0, 75.0, mid):
            lo = mid
        else:
            hi = mid
    print(f"\n  Zero-error LNCY vs Passive DFS crossover on Sherbrooke: rho_corr* = {0.5*(lo+hi):.5f}")


def diag_d3():
    print("\n" + "=" * 72)
    print("UNREGISTERED D3: OU PERSISTENCE SCAN a in [0.0..0.99] (sigma=1.5, rho=0.95)")
    print("=" * 72)
    a_cf = np.exp(-0.5 * 1.5 ** 2)
    b_cf = 0.96 * np.exp(-1.5 ** 2) * np.sinh(0.95 * 1.5 ** 2)
    c_mem = float(np.hypot(a_cf, b_cf))
    print(f"Bare C0 = {a_cf:.4f} | Memoryless 1Y = {c_mem:.4f}\n")
    print("  a     | tau_c/tau | HMM_Y  | HMM_XY | XY - Y  | HMM_XY - mem1Y")
    for idx, a in enumerate((0.0, 0.50, 0.80, 0.90, 0.95, 0.98, 0.99)):
        p_te, my_te, malt_te = qc.simulate_ou_ensemble(1.5, a, 0.95, 0.02, 300, 450, seed=9300 + idx)
        hy = qc.eval_hmm_1d(p_te, my_te, 1.5, a, 0.95, 0.02, alternating=False, burn=50, n_grid=101)
        hxy = qc.eval_hmm_1d(p_te, malt_te, 1.5, a, 0.95, 0.02, alternating=True, burn=50, n_grid=101)
        tc = 0.0 if a == 0.0 else -1.0 / np.log(a)
        print(f"  {a:5.2f} | {tc:9.2f} | {hy:6.4f} | {hxy:6.4f} | {hxy - hy:+7.4f} | {hxy - c_mem:+14.4f}")


def diag_d4():
    print("\n" + "=" * 72)
    print("UNREGISTERED D4: DISSECTING QC2-5 (TREE STATS & CG-HSTS vs UCT ABLATION)")
    print("=" * 72)
    C_tree = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    C_star = float(np.max(C_tree))
    print(
        f"Tree coarse stats: mean[0*] (2Y) = {np.mean(C_tree[:128]):+.5f} (max={np.max(C_tree[:128]):.5f}, "
        f"std={np.std(C_tree[:128]):.5f}) | "
        f"mean[1*] (1X+1Y) = {np.mean(C_tree[128:]):+.5f} (max={np.max(C_tree[128:]):.5f}, "
        f"std={np.std(C_tree[128:]):.5f})"
    )

    # Compute exact shell Haar variance tau_k^2 of C_tree!
    print("  Exact Haar detail variance E[d_w^2] by shell k = 1..8:")
    arr = C_tree.copy()
    shell_vars = []
    for k in range(8, 0, -1):
        d = 0.5 * (arr[0::2] - arr[1::2])
        shell_vars.append((k, float(np.mean(d ** 2))))
        arr = 0.5 * (arr[0::2] + arr[1::2])
    for k, v in reversed(shell_vars):
        print(f"    shell k={k}: E[d_w^2] = {v:.6f}")

    # Ablation on 100 seeds: UCT-emp, UCT-robust (c=0.5), UCT-robust (c=1.0),
    # CG-HSTS (c=1.0, post-mean), CG-HSTS (c=0.5, post-mean), CG-HSTS (c=0.5, robust)
    def run_uct_var(T, n_shots, c_ucb, rec_mode, rng):
        L, N = 8, 256
        n = np.zeros(2 * N, dtype=np.int64)
        S = np.zeros(2 * N, dtype=np.float64)
        for _ in range(T):
            w, leaf = 1, None
            for k in range(1, L + 1):
                c0, c1 = 2 * w, 2 * w + 1
                if n[c0] == 0 or n[c1] == 0:
                    ch = c0 if n[c0] == 0 else c1
                    rem = L - k
                    leaf = ((ch << rem) | (int(rng.integers(0, 1 << rem)) if rem else 0)) - N
                    break
                lp = np.log(n[w])
                w = c0 if (S[c0] / n[c0] + c_ucb * np.sqrt(lp / n[c0])) >= (S[c1] / n[c1] + c_ucb * np.sqrt(lp / n[c1])) else c1
            if leaf is None:
                leaf = w - N
            y = 2.0 * (rng.binomial(n_shots, 0.5 * (1 + C_tree[leaf])) / n_shots) - 1.0
            nd = N + leaf
            while nd >= 1:
                n[nd] += 1
                S[nd] += y
                nd >>= 1
        ln = n[N:]
        if rec_mode == "emp":
            vis = np.where(ln > 0)[0]
            return int(vis[int(np.argmax(S[N + vis] / ln[vis]))])
        else:
            mx = int(np.max(ln))
            cands = np.where(ln == mx)[0]
            return int(cands[int(np.argmax(S[N + cands] / ln[cands]))])

    for label, T, n_shots in [("QC2-5 (T=128, shots=16)", 128, 16), ("High-noise scarce (T=64, shots=4)", 64, 4)]:
        print(f"\n  Ablation — {label} (100 seeds):")
        r_uct_emp, r_uct_r05, r_uct_r10 = [], [], []
        r_cg10, r_cg05, r_cg03 = [], [], []
        for s in range(100):
            r_uct_emp.append(C_star - C_tree[run_uct_var(T, n_shots, 0.5, "emp", np.random.default_rng(94000 + s))])
            r_uct_r05.append(C_star - C_tree[run_uct_var(T, n_shots, 0.5, "rob", np.random.default_rng(94100 + s))])
            r_uct_r10.append(C_star - C_tree[run_uct_var(T, n_shots, 1.0, "rob", np.random.default_rng(94200 + s))])
            r_cg10.append(C_star - C_tree[qc.run_cg_hsts_v2(C_tree, T, n_shots, np.random.default_rng(94300 + s), c_ucb=1.0)])
            r_cg05.append(C_star - C_tree[qc.run_cg_hsts_v2(C_tree, T, n_shots, np.random.default_rng(94400 + s), c_ucb=0.5)])
            r_cg03.append(C_star - C_tree[qc.run_cg_hsts_v2(C_tree, T, n_shots, np.random.default_rng(94500 + s), c_ucb=0.3)])
        for name, arr in [
            ("UCT (emp-mean, c=0.5)", r_uct_emp),
            ("UCT (robust,   c=0.5)", r_uct_r05),
            ("UCT (robust,   c=1.0)", r_uct_r10),
            ("CG-HSTS v2    (c=1.0)", r_cg10),
            ("CG-HSTS v2    (c=0.5)", r_cg05),
            ("CG-HSTS v2    (c=0.3)", r_cg03),
        ]:
            m = float(np.mean(arr))
            se = float(np.std(arr, ddof=1) / np.sqrt(len(arr)))
            print(f"    {name:24s}: regret = {m:.5f} +/- {se:.5f}")


def main():
    t0 = time.perf_counter()
    diag_d1()
    diag_d2()
    diag_d3()
    diag_d4()
    print(f"\nUNREGISTERED QC2 DIAGNOSTICS COMPLETE | elapsed = {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
