"""
qc3diag.py — Unregistered post-scoring diagnostics (D1..D4) for Batch QC3.

Written and run strictly AFTER qc3score.py and indep_qc3.py finished Run 1.
Clearly labelled as unregistered exploration.

  - D1: Surgical ablation of CG-HSTS v2.1's components (c_ucb sweep 0.3..1.0 vs
        v2.0's root-starvation collapse; heteroscedastic lambda_c on/off;
        Posterior-LCB beta_lcb=0.5 vs raw posterior mean beta_lcb=0.0) on QC3-1 & QC3-3.
  - D2: Dissecting QC3-2a & QC3-3 snaps — shot-count & query-budget scaling
        across n_shots in {4, 8, 16, 32} (T=64) and T in {128, 192, 256, 384} on
        the 1,024-leaf two-shell zero-mean-split 4-spectator quantum tree.
  - D3: Dissecting QC3-5's +0.00069-bit L=4 snap — pre-scrambling depth D_pre in
        {0, 2, 4} at L=4, plus fine sparse-Release scan testing the Poisson/Page
        perturbative zero-crossing law mu_x = L * D * p_x across L in {4, 6, 8}.
  - D4: Page-curve Forgetting collapse I_forget(mu / L) & Reset-Release vs
        Dephase-Release MBF peak scaling out to L = 6, 8 (approaching 2.0 bits).

Pure NumPy + stdlib math only.
Author: Gemini 4 Carbon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import hashlib
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qc3core as qc


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_v21_variant(
    f_true: np.ndarray,
    L: int,
    T: int,
    n_shots: int,
    rng: np.random.Generator,
    c_ucb: float = 0.85,
    beta_lcb: float = 0.50,
    use_het: bool = True,
) -> int:
    """Instrumented CG-HSTS v2.1 allowing heteroscedastic lambda_c and beta_lcb ablation."""
    N = 1 << L
    br_rank = qc.bit_reverse_table(L)
    n_leaf = np.zeros(N, dtype=np.int64)
    S_leaf = np.zeros(N, dtype=np.float64)
    mean_leaf = np.zeros(N, dtype=np.float64)
    M2_leaf = np.zeros(N, dtype=np.float64)
    df_within = 0

    n_node = np.zeros(2 * N, dtype=np.int64)
    S_node = np.zeros(2 * N, dtype=np.float64)
    mean_node = np.zeros(2 * N, dtype=np.float64)
    M2_node = np.zeros(2 * N, dtype=np.float64)

    pw = np.array([2.0 ** (-0.7 * k) for k in range(1, L + 1)], dtype=np.float64)
    pw /= float(np.sum(pw))
    k_het_max = (1 if L <= 8 else 2) if use_het else 0
    tau2 = np.zeros(L + 1, dtype=np.float64)
    v_edge = np.zeros(2 * N, dtype=np.float64)

    def compute_post():
        n_tot = int(n_node[1])
        V_tot = float(M2_node[1] / (n_tot - 1)) if n_tot >= 2 else 0.50
        if df_within >= 2:
            ss_noise, df_noise = float(np.sum(M2_leaf)), int(df_within)
        else:
            qf, dff = 0.0, 0
            for k in range(L // 2 + 1, L + 1):
                for w in range(1 << (k - 1), 1 << k):
                    n0, n1 = int(n_node[2 * w]), int(n_node[2 * w + 1])
                    if n0 > 0 and n1 > 0:
                        dw = 0.5 * (S_node[2 * w] / n0 - S_node[2 * w + 1] / n1)
                        hw = (2.0 * n0 * n1) / (n0 + n1)
                        qf += 2.0 * hw * dw * dw
                        dff += 1
            ss_noise, df_noise = qf, dff
        sig2_hat = max((ss_noise + V_tot) / (df_noise + 2.0), 1e-4)
        V_sig = max(V_tot - sig2_hat, 0.25 * sig2_hat)

        cur_sig2 = sig2_hat
        for k in range(L, 0, -1):
            Hk, D2k, mk = 0.0, 0.0, 0
            for w in range(1 << (k - 1), 1 << k):
                n0, n1 = int(n_node[2 * w]), int(n_node[2 * w + 1])
                if n0 > 0 and n1 > 0:
                    dw = 0.5 * (S_node[2 * w] / n0 - S_node[2 * w + 1] / n1)
                    hw = (2.0 * n0 * n1) / (n0 + n1)
                    Hk += hw
                    D2k += hw * dw * dw
                    mk += 1
            t02 = V_sig * pw[k - 1]
            if mk > 0:
                tr = max(0.0, (D2k - 0.5 * mk * cur_sig2) / Hk)
                tau2[k] = (mk * tr + 2.0 * t02) / (mk + 2.0)
            else:
                tau2[k] = t02
            cur_sig2 += tau2[k]

        lam = np.ones(2 * N, dtype=np.float64)
        for k in range(1, k_het_max + 1):
            sg = max(float(np.sum(tau2[k + 1 : L + 1])), 1e-6)
            for p in range(1 << (k - 1), 1 << k):
                ests = []
                for c in (2 * p, 2 * p + 1):
                    nc = int(n_node[c])
                    if nc >= 2:
                        sc2 = max(0.0, float(M2_node[c] / (nc - 1)) - sig2_hat)
                        ests.append(((nc - 1) * sc2 + 4.0 * sg) / (nc + 3.0))
                    else:
                        ests.append(sg)
                av = 0.5 * (ests[0] + ests[1])
                if av > 1e-15:
                    lam[2 * p] = min(max(ests[0] / av, 0.5), 2.0)
                    lam[2 * p + 1] = min(max(ests[1] / av, 0.5), 2.0)

        cum = np.ones(2 * N, dtype=np.float64)
        for k in range(1, L + 1):
            cs, ce = 1 << k, 1 << (k + 1)
            pm = np.repeat(cum[1 << (k - 1) : 1 << k], 2)
            v_edge[cs:ce] = 2.0 * tau2[k] * pm
            cum[cs:ce] = pm * lam[cs:ce] if k <= k_het_max else pm

        mu0 = float(S_node[1] / n_tot) if n_tot >= 1 else 0.0
        V0 = max(V_tot, sig2_hat, 0.05)
        return qc.tree_schur_posterior(L, n_leaf, S_leaf, v_edge, sig2_hat, mu0, V0)

    for t in range(T):
        mu_l, V_l = compute_post()
        sc = mu_l + c_ucb * np.sqrt(V_l * math.log(t + 2.0))
        mx = float(np.max(sc))
        tied = np.where(sc >= mx - 1e-12)[0]
        leaf = int(tied[int(np.argmin(br_rank[tied]))])

        p_plus = min(max(0.5 * (1.0 + float(f_true[leaf])), 0.0), 1.0)
        y = 2.0 * (rng.binomial(n_shots, p_plus) / n_shots) - 1.0

        cnt = int(n_leaf[leaf]) + 1
        n_leaf[leaf] = cnt
        S_leaf[leaf] += y
        dl = y - mean_leaf[leaf]
        mean_leaf[leaf] += dl / cnt
        M2_leaf[leaf] += dl * (y - mean_leaf[leaf])
        if cnt >= 2:
            df_within += 1

        nd = N + leaf
        while nd >= 1:
            cn = int(n_node[nd]) + 1
            n_node[nd] = cn
            S_node[nd] += y
            dn = y - mean_node[nd]
            mean_node[nd] += dn / cn
            M2_node[nd] += dn * (y - mean_node[nd])
            nd >>= 1

    mu_l, V_l = compute_post()
    vis = np.where(n_leaf > 0)[0]
    lcb = mu_l[vis] - beta_lcb * np.sqrt(V_l[vis])
    mx = float(np.max(lcb))
    cands = vis[np.where(lcb >= mx - 1e-12)[0]]
    return int(cands[int(np.argmin(br_rank[cands]))])


def run_d1():
    print("=" * 78)
    print("D1 (UNREGISTERED): CG-HSTS v2.1 COMPONENT & c_ucb ABLATION (100 PAIRED SEEDS)")
    print("=" * 78)
    C256 = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    c256_s = float(np.max(C256))

    print("\n1. Exploration scale c_ucb stability on QC2-5 (N=256, shots=16, T=128) — v2.1 vs v2.0 vs UCT:")
    print(f"   {'c_ucb':>5} | {'v2.1 regret ([1*])':>22} | {'v2.0 regret ([1*])':>22} | {'UCT-rob regret ([1*])':>22}")
    for c_val in (0.30, 0.50, 0.85, 1.00):
        r21, r20, ruc = [], [], []
        b21, b20, buc = 0, 0, 0
        for s in range(100):
            sb = 910000 + s
            x21 = run_v21_variant(C256, 8, 128, 16, np.random.default_rng(sb), c_ucb=c_val, beta_lcb=0.50, use_het=True)
            x20 = qc.run_cg_hsts_v20(C256, 8, 128, "binomial", 16, np.random.default_rng(sb), c_ucb=c_val)
            xuc = qc.run_standard_uct(C256, 8, 128, "binomial", 16, np.random.default_rng(sb), c_ucb=c_val)
            r21.append(c256_s - C256[x21])
            r20.append(c256_s - C256[x20])
            ruc.append(c256_s - C256[xuc])
            b21 += int(x21 >= 128)
            b20 += int(x20 >= 128)
            buc += int(xuc >= 128)
        print(
            f"   {c_val:5.2f} | {np.mean(r21):.5f} ({b21:3d}%)        | "
            f"{np.mean(r20):.5f} ({b20:3d}%)        | {np.mean(ruc):.5f} ({buc:3d}%)"
        )

    print("\n2. Orthogonal mechanism ablation on QC3-1 (N=256) and QC3-3 (N=1024, 100 seeds):")
    C1024 = qc.build_qc33_4spec_tree_coherence(1.5, 0.95, 0.02)
    c1024_s = float(np.max(C1024))
    configs = [
        ("Full v2.1 (het=ON,  LCB=0.50)", True, 0.50),
        ("No-LCB    (het=ON,  LCB=0.00)", True, 0.00),
        ("Homog-GP  (het=OFF, LCB=0.50)", False, 0.50),
        ("Bare-GP   (het=OFF, LCB=0.00)", False, 0.00),
    ]
    for name, u_het, b_lcb in configs:
        a256, a1024, q1024 = [], [], 0
        for s in range(100):
            x1 = run_v21_variant(C256, 8, 128, 16, np.random.default_rng(915000 + s), c_ucb=0.85, beta_lcb=b_lcb, use_het=u_het)
            x3 = run_v21_variant(C1024, 10, 192, 16, np.random.default_rng(916000 + s), c_ucb=0.85, beta_lcb=b_lcb, use_het=u_het)
            a256.append(c256_s - C256[x1])
            a1024.append(c1024_s - C1024[x3])
            q1024 += int(x3 >= 768)
        print(f"   {name:30s}: QC3-1={np.mean(a256):.5f} | QC3-3={np.mean(a1024):.5f} ([11*]={q1024:2d}%)")


def run_d2():
    print("\n" + "=" * 78)
    print("D2 (UNREGISTERED): SHOT-SNR & QUERY-BUDGET SCALING ON QC3-2a & QC3-3 (100 SEEDS)")
    print("=" * 78)
    C256 = qc.build_qc25_tree_coherence(1.5, 1.0, 0.02)
    c256_s = float(np.max(C256))

    print("\n1. Scarce query budget T=64 on N=256 across n_shots in {4, 8, 16, 32}:")
    print(f"   {'n_shots':>7} | {'CG-HSTS v2.1':>14} | {'UCT-rob(0.5)':>14} | {'CG-HSTS v2.0':>14} | {'t(UCT-v2.1)':>12}")
    for ns in (4, 8, 16, 32):
        r21, ruc, r20 = np.empty(100), np.empty(100), np.empty(100)
        for s in range(100):
            sb = 920000 + 1000 * ns + s
            r21[s] = c256_s - C256[qc.run_cg_hsts_v21(C256, 8, 64, "binomial", ns, np.random.default_rng(sb))]
            ruc[s] = c256_s - C256[qc.run_standard_uct(C256, 8, 64, "binomial", ns, np.random.default_rng(sb), c_ucb=0.5)]
            r20[s] = c256_s - C256[qc.run_cg_hsts_v20(C256, 8, 64, "binomial", ns, np.random.default_rng(sb), c_ucb=1.0)]
        t_st = qc.paired_t_stat(ruc - r21)
        print(f"   {ns:7d} | {np.mean(r21):14.5f} | {np.mean(ruc):14.5f} | {np.mean(r20):14.5f} | {t_st:+12.3f}")

    C1024 = qc.build_qc33_4spec_tree_coherence(1.5, 0.95, 0.02)
    c1024_s = float(np.max(C1024))
    print("\n2. Query budget T in {128, 192, 256, 384} on N=1024 two-shell zero-split 4-spectator tree (shots=16):")
    print(f"   {'T':>5} | {'v2.1 regret ([11*])':>21} | {'UCT-rob(0.5) ([11*])':>21} | {'v2.0 regret ([11*])':>21}")
    for T_val in (128, 192, 256, 384):
        r21, ruc, r20 = [], [], []
        q21, quc, q20 = 0, 0, 0
        for s in range(100):
            sb = 925000 + 10 * T_val + s
            x21 = qc.run_cg_hsts_v21(C1024, 10, T_val, "binomial", 16, np.random.default_rng(sb))
            xuc = qc.run_standard_uct(C1024, 10, T_val, "binomial", 16, np.random.default_rng(sb), c_ucb=0.5)
            x20 = qc.run_cg_hsts_v20(C1024, 10, T_val, "binomial", 16, np.random.default_rng(sb), c_ucb=1.0)
            r21.append(c1024_s - C1024[x21])
            ruc.append(c1024_s - C1024[xuc])
            r20.append(c1024_s - C1024[x20])
            q21 += int(x21 >= 768)
            quc += int(xuc >= 768)
            q20 += int(x20 >= 768)
        print(
            f"   {T_val:5d} | {np.mean(r21):.5f} ({q21:3d}%)       | "
            f"{np.mean(ruc):.5f} ({quc:3d}%)       | {np.mean(r20):.5f} ({q20:3d}%)"
        )


def run_d3():
    print("\n" + "=" * 78)
    print("D3 (UNREGISTERED): PRE-SCRAMBLING SHIFT & SPARSE ZERO-CROSSING LAW mu_x(L)")
    print("=" * 78)

    print("\n1. Effect of pre-scrambling depth D_pre in {0, 2, 4} on L=4, D=6 (100 circuits x 4 Born):")
    p_sub = (0.05, 0.08, 0.10, 0.15, 0.20, 0.35)
    for d_pre in (0, 2, 4):
        res = qc.run_mipt_mbf_scaling_L(4, 6, pre_layers=d_pre, p_meas_list=p_sub, n_circuits=100, n_born=4, seed=930000 + d_pre)
        vals = " | ".join(f"p={p:.2f}: {res[p]['dMBF']:+.4f}" for p in p_sub)
        print(f"   D_pre={d_pre}: {vals}")

    print("\n2. Constant-mu sparse scaling mu = L*D*p_meas in {0.5, 1.0, 1.5, 2.0, 3.0, 4.0} across L=4, 6, 8:")
    print("   (Testing perturbative sign change near mu_x ~ 1.3..2.5 and 2^L * dMBF collapse!)")
    mu_list = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0)
    for L, D in [(4, 6), (6, 9), (8, 12)]:
        p_mu = tuple(mu / (L * D) for mu in mu_list)
        n_c = 80 if L < 8 else 50
        res = qc.run_mipt_mbf_scaling_L(L, D, pre_layers=L, p_meas_list=p_mu, n_circuits=n_c, n_born=4, seed=935000 + L)
        row_str = " | ".join(f"mu={mu:.1f}: {res[p]['dMBF']:+.5f}" for mu, p in zip(mu_list, p_mu))
        print(f"   (L={L}, D={D:2d}): {row_str}")


def run_d4():
    print("\n" + "=" * 78)
    print("D4 (UNREGISTERED): RESET-RELEASE vs DEPHASE-RELEASE PEAK SCALING TO L = 6, 8")
    print("=" * 78)
    p_list = (0.05, 0.10, 0.15, 0.20, 0.35)
    for L, D, nc in [(4, 6, 60), (6, 9, 50), (8, 12, 40)]:
        b_res = qc.run_paired_dephase_vs_reset(L, D, L, p_list, n_circuits=nc, n_born=4, seed=940000 + L)
        print(f"\n  (L={L}, D={D:2d}, D_pre={L}, {nc} paired circuits):")
        print("    p_meas | mu=LDp | I_mon(d/r)      | I_fgt_deph -> dMBF_deph | I_fgt_rst -> dMBF_reset")
        for p in p_list:
            r = b_res[p]
            mu = L * D * p
            print(
                f"      {p:4.2f} |  {mu:5.2f} | {r['I_mon_deph']:.4f} / {r['I_mon_reset']:.4f} | "
                f"    {r['I_fgt_deph']:.4f} ->  {r['dMBF_deph']:+8.4f} | "
                f"   {r['I_fgt_reset']:.4f} ->   {r['dMBF_reset']:+8.4f}"
            )
        pk_d = max(b_res[p]["dMBF_deph"] for p in p_list)
        pk_r = max(b_res[p]["dMBF_reset"] for p in p_list)
        print(f"    --> Peak dMBF(L={L}): Dephase = {pk_d:+.4f} bits | Reset = {pk_r:+.4f} bits (of 2.0000 max)")


def main():
    t0 = time.perf_counter()
    print("Batch QC3 Unregistered Post-Scoring Diagnostics (D1-D4)")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"qc3diag.py SHA-256: {sha256_file(os.path.abspath(__file__))}")

    run_d1()
    run_d2()
    run_d3()
    run_d4()

    print(f"\nDiagnostics D1-D4 completed cleanly in {time.perf_counter() - t0:.2f} s.")


if __name__ == "__main__":
    main()
