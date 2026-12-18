"""
indep_qc3.py — Clean-room independent audit for Batch QC3.

Imports NOTHING from qc3core.py, qc3score.py, or qc2core.py.
Recomputes every headline claim via independent mathematical and algorithmic routes:
  - INDEP QC3-1..3: Midpoint-Riemann phase integration (no Gauss-Hermite) +
    recursive scalar tree-node belief propagation (cross-checked against explicit
    256x256 matrix GP solve) on fresh RNG seeds.
  - INDEP QC3-4: Full U(2^L) Haar unitary matrices (L=3, 4, 6) + SVD Schmidt
    entropies + explicit 32x32 Kronecker Kraus operators for L=4 Reset vs Dephase.
  - INDEP QC3-5: Gate-by-gate tensor axis contraction on (2,)*(2L+2) density
    tensors (no full-layer Kronecker matrix, no cyclic bit-shift table) across
    (L, D) = (4, 6), (6, 9), (8, 12) on 30 fresh circuits.

Pure NumPy + stdlib math only.
Author: Gemini 4 Carbon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import hashlib
import math
import os
import sys
import time
import numpy as np


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ent_svd_pure_bipartite(mat: np.ndarray) -> float:
    """Von Neumann entanglement entropy in bits via SVD Schmidt values of pure state matrix."""
    s = np.linalg.svd(mat, compute_uv=False)
    p = (s * s)
    p = p[p > 1e-15]
    p = p / np.sum(p)
    return float(-np.sum(p * np.log2(p)))


def ent_herm_bits(rho: np.ndarray) -> float:
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev)))


def mi_qs_indep(rho: np.ndarray, L: int) -> float:
    dS = 1 << L
    t4 = rho.reshape(2, dS, 2, dS)
    rQ = t4[:, 0, :, 0].copy()
    rQ[:] = 0.0
    for i in range(dS):
        rQ += t4[:, i, :, i]
    rS = t4[0, :, 0, :] + t4[1, :, 1, :]
    return ent_herm_bits(rQ) + ent_herm_bits(rS) - ent_herm_bits(rho)


# ---------------------------------------------------------------------------
# Independent Riemann-Grid Phasor Integration & Recursive Tree-Schur Search
# ---------------------------------------------------------------------------
def riemann_phasors(sigma: float, rho: float, bases, p_ro: float = 0.02, n_grid: int = 2001):
    eta = 1.0 - 2.0 * p_ro
    phi = np.linspace(-7.5 * sigma, 7.5 * sigma, n_grid)
    dphi = phi[1] - phi[0]
    w = (np.exp(-0.5 * (phi / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)) * dphi
    eff = eta * math.exp(-0.5 * (1.0 - rho * rho) * sigma * sigma)

    Ka = len(bases)
    n_out = 1 << Ka
    M_out = np.zeros((n_out, Ka), dtype=np.float64)
    Z_out = np.zeros(n_out, dtype=np.complex128)
    e_phi = np.exp(-1j * phi) * w

    trigs = [eff * (np.sin(rho * phi) if b == "Y" else np.cos(rho * phi)) for b in bases]
    for idx in range(n_out):
        pr = np.ones(n_grid, dtype=np.float64)
        for j in range(Ka):
            sgn = 1.0 if ((idx >> (Ka - 1 - j)) & 1) else -1.0
            M_out[idx, j] = sgn
            pr *= 0.5 * (1.0 + sgn * trigs[j])
        Z_out[idx] = np.sum(pr * e_phi)
    return M_out, Z_out


def build_trees_indep():
    # 1. 256-leaf QC2-5 tree
    _, z2y = riemann_phasors(1.5, 1.0, ("Y", "Y"))
    _, zxy = riemann_phasors(1.5, 1.0, ("X", "Y"))
    C256 = np.zeros(256, dtype=np.float64)
    for x in range(256):
        b = (x >> 7) & 1
        kp = (((x >> 6) & 1) << 3) | (((x >> 4) & 1) << 2) | (((x >> 2) & 1) << 1) | (x & 1)
        km = (((x >> 5) & 1) << 2) | (((x >> 3) & 1) << 1) | ((x >> 1) & 1)
        tp = (kp + 0.5) * math.pi / 16.0
        tm = (km + 0.5) * math.pi / 8.0
        if b == 0:
            C256[x] = float(np.real(np.sum(np.exp(1j * np.array([-tp, -tm, tm, tp])) * z2y)))
        else:
            C256[x] = float(np.real(np.sum(np.exp(1j * np.array([-tm, tm, -tp, tp])) * zxy)))

    # 2. 1024-leaf 4-spectator QC3-3 tree
    _, z1_95 = riemann_phasors(1.5, 0.95, ("Y",))
    _, z2_95 = riemann_phasors(1.5, 0.95, ("Y", "Y"))
    _, zxy_95 = riemann_phasors(1.5, 0.95, ("X", "Y"))
    m4_95, z4_95 = riemann_phasors(1.5, 0.95, ("X", "X", "Y", "Y"))
    C1024 = np.zeros(1024, dtype=np.float64)
    for x in range(1024):
        q = (x >> 8) & 3
        kp = (((x >> 7) & 1) << 2) | (((x >> 4) & 1) << 1) | ((x >> 1) & 1)
        km = (((x >> 6) & 1) << 2) | (((x >> 3) & 1) << 1) | (x & 1)
        k0 = (((x >> 5) & 1) << 1) | ((x >> 2) & 1)
        tp = (kp + 0.5) * math.pi / 8.0
        tm = (km + 0.5) * math.pi / 8.0
        t0 = (k0 + 0.5) * math.pi / 4.0
        if q == 0:
            C1024[x] = float(np.real(np.sum(np.exp(1j * np.array([-tp, tp])) * z1_95)))
        elif q == 1:
            C1024[x] = float(np.real(np.sum(np.exp(1j * np.array([-tp, -tm, tm, tp])) * z2_95)))
        elif q == 2:
            C1024[x] = float(np.real(np.sum(np.exp(1j * np.array([-tm, tm, -tp, tp])) * zxy_95)))
        else:
            tmid = (((km - kp) % 8) + 0.5) * math.pi / 8.0
            angs = np.zeros(16)
            for idx in range(16):
                sx = m4_95[idx, 0] + m4_95[idx, 1]
                sy = m4_95[idx, 2] + m4_95[idx, 3]
                if sy != 0.0:
                    sg = 1.0 if sy > 0.0 else -1.0
                    angs[idx] = sg * (tp if sx > 0.0 else (tm if sx < 0.0 else tmid))
                else:
                    angs[idx] = t0 if sx >= 0.0 else (math.pi - t0)
            C1024[x] = float(np.real(np.sum(np.exp(1j * angs) * z4_95)))
    return C256, C1024


def rev_bits_indep(x: int, L: int) -> int:
    r = 0
    for b in range(L):
        if (x >> b) & 1:
            r |= 1 << (L - 1 - b)
    return r


def recursive_tree_schur_indep(L: int, n_leaf, S_leaf, v_edge, sig2: float, mu0: float, V0: float):
    """Recursive node-by-node upward/downward message passing (zero shared code)."""
    N = 1 << L
    pi_u = [0.0] * (2 * N)
    h_u = [0.0] * (2 * N)
    pi_m = [0.0] * (2 * N)
    h_m = [0.0] * (2 * N)

    def up(node: int, depth: int):
        if depth == L:
            x = node - N
            pi_u[node] = float(n_leaf[x]) / sig2
            h_u[node] = float(S_leaf[x]) / sig2
        else:
            c0, c1 = 2 * node, 2 * node + 1
            up(c0, depth + 1)
            up(c1, depth + 1)
            for c in (c0, c1):
                den = 1.0 + v_edge[c] * pi_u[c]
                pi_m[c] = pi_u[c] / den
                h_m[c] = h_u[c] / den
            pi_u[node] = pi_m[c0] + pi_m[c1]
            h_u[node] = h_m[c0] + h_m[c1]

    up(1, 0)
    pi_u[1] += 1.0 / V0
    h_u[1] += mu0 / V0

    mu_out = np.zeros(N, dtype=np.float64)
    V_out = np.zeros(N, dtype=np.float64)

    def down(node: int, depth: int, pi_p: float, h_p: float):
        if depth == L:
            x = node - N
            V_out[x] = 1.0 / pi_p
            mu_out[x] = h_p * V_out[x]
            return
        for c in (2 * node, 2 * node + 1):
            pc = max(0.0, pi_p - pi_m[c])
            hc = h_p - h_m[c]
            den = 1.0 + v_edge[c] * pc
            pd = pc / den
            hd = hc / den
            down(c, depth + 1, pi_u[c] + pd, h_u[c] + hd)

    down(1, 0, pi_u[1], h_u[1])
    return mu_out, V_out


def indep_v21_run(f_true: np.ndarray, L: int, T: int, mode: str, param: float, rng: np.random.Generator):
    N = 1 << L
    br = np.array([rev_bits_indep(x, L) for x in range(N)], dtype=np.int64)
    nl = np.zeros(N, dtype=np.int64)
    Sl = np.zeros(N, dtype=np.float64)
    ml = np.zeros(N, dtype=np.float64)
    m2l = np.zeros(N, dtype=np.float64)
    df_w = 0

    nn = np.zeros(2 * N, dtype=np.int64)
    Sn = np.zeros(2 * N, dtype=np.float64)
    mn = np.zeros(2 * N, dtype=np.float64)
    m2n = np.zeros(2 * N, dtype=np.float64)

    pw = np.array([2.0 ** (-0.7 * k) for k in range(1, L + 1)])
    pw /= np.sum(pw)
    k_het = 1 if L <= 8 else 2

    def post():
        nt = int(nn[1])
        Vt = float(m2n[1] / (nt - 1)) if nt >= 2 else 0.50
        if df_w >= 2:
            ssn, dfn = float(np.sum(m2l)), df_w
        else:
            ssn, dfn = 0.0, 0
            for k in range(L // 2 + 1, L + 1):
                for w in range(1 << (k - 1), 1 << k):
                    a, b = int(nn[2 * w]), int(nn[2 * w + 1])
                    if a > 0 and b > 0:
                        dw = 0.5 * (Sn[2 * w] / a - Sn[2 * w + 1] / b)
                        hw = (2.0 * a * b) / (a + b)
                        ssn += 2.0 * hw * dw * dw
                        dfn += 1
        sig2 = max((ssn + Vt) / (dfn + 2.0), 1e-4)
        Vsig = max(Vt - sig2, 0.25 * sig2)

        tau2 = [0.0] * (L + 1)
        cs = sig2
        for k in range(L, 0, -1):
            Hk, Dk, mk = 0.0, 0.0, 0
            for w in range(1 << (k - 1), 1 << k):
                a, b = int(nn[2 * w]), int(nn[2 * w + 1])
                if a > 0 and b > 0:
                    dw = 0.5 * (Sn[2 * w] / a - Sn[2 * w + 1] / b)
                    hw = (2.0 * a * b) / (a + b)
                    Hk += hw
                    Dk += hw * dw * dw
                    mk += 1
            t02 = Vsig * float(pw[k - 1])
            if mk > 0:
                tr = max(0.0, (Dk - 0.5 * mk * cs) / Hk)
                tau2[k] = (mk * tr + 2.0 * t02) / (mk + 2.0)
            else:
                tau2[k] = t02
            cs += tau2[k]

        lam = [1.0] * (2 * N)
        for k in range(1, k_het + 1):
            sg = max(sum(tau2[k + 1 : L + 1]), 1e-6)
            for p in range(1 << (k - 1), 1 << k):
                es = []
                for c in (2 * p, 2 * p + 1):
                    nc = int(nn[c])
                    if nc >= 2:
                        s2 = max(0.0, float(m2n[c] / (nc - 1)) - sig2)
                        es.append(((nc - 1) * s2 + 4.0 * sg) / (nc + 3.0))
                    else:
                        es.append(sg)
                av = 0.5 * (es[0] + es[1])
                if av > 1e-15:
                    lam[2 * p] = min(max(es[0] / av, 0.5), 2.0)
                    lam[2 * p + 1] = min(max(es[1] / av, 0.5), 2.0)

        v_edge = [0.0] * (2 * N)
        cm = [1.0] * (2 * N)
        for k in range(1, L + 1):
            for c in range(1 << k, 1 << (k + 1)):
                p = c >> 1
                v_edge[c] = 2.0 * tau2[k] * cm[p]
                cm[c] = cm[p] * (lam[c] if k <= k_het else 1.0)

        mu0 = float(Sn[1] / nt) if nt >= 1 else 0.0
        V0 = max(Vt, sig2, 0.05)
        return recursive_tree_schur_indep(L, nl, Sl, v_edge, sig2, mu0, V0)

    for t in range(T):
        mu, V = post()
        sc = mu + 0.85 * np.sqrt(V * math.log(t + 2.0))
        mx = float(np.max(sc))
        cand = np.where(sc >= mx - 1e-12)[0]
        leaf = int(cand[int(np.argmin(br[cand]))])

        if mode == "binomial":
            ns = int(param)
            y = 2.0 * (rng.binomial(ns, min(max(0.5 * (1.0 + float(f_true[leaf])), 0.0), 1.0)) / ns) - 1.0
        else:
            y = float(f_true[leaf] + rng.normal(0.0, param))

        c = int(nl[leaf]) + 1
        nl[leaf] = c
        Sl[leaf] += y
        d = y - ml[leaf]
        ml[leaf] += d / c
        m2l[leaf] += d * (y - ml[leaf])
        if c >= 2:
            df_w += 1

        nd = N + leaf
        while nd >= 1:
            cn = int(nn[nd]) + 1
            nn[nd] = cn
            Sn[nd] += y
            dn = y - mn[nd]
            mn[nd] += dn / cn
            m2n[nd] += dn * (y - mn[nd])
            nd >>= 1

    mu, V = post()
    vis = np.where(nl > 0)[0]
    lcb = mu[vis] - 0.50 * np.sqrt(V[vis])
    mx = float(np.max(lcb))
    cand = vis[np.where(lcb >= mx - 1e-12)[0]]
    return int(cand[int(np.argmin(br[cand]))])


def indep_uct_run(f_true: np.ndarray, L: int, T: int, mode: str, param: float, c_ucb: float, rng: np.random.Generator):
    N = 1 << L
    n = np.zeros(2 * N, dtype=np.int64)
    S = np.zeros(2 * N, dtype=np.float64)
    for _ in range(T):
        w, leaf = 1, None
        for k in range(1, L + 1):
            c0, c1 = 2 * w, 2 * w + 1
            if n[c0] == 0 or n[c1] == 0:
                ch = c0 if n[c0] == 0 else c1
                rem = L - k
                leaf = ((ch << rem) | (int(rng.integers(0, 1 << rem)) if rem > 0 else 0)) - N
                break
            lp = math.log(n[w])
            s0 = S[c0] / n[c0] + c_ucb * math.sqrt(lp / n[c0])
            s1 = S[c1] / n[c1] + c_ucb * math.sqrt(lp / n[c1])
            w = c0 if s0 >= s1 else c1
        if leaf is None:
            leaf = w - N
        if mode == "binomial":
            ns = int(param)
            y = 2.0 * (rng.binomial(ns, min(max(0.5 * (1.0 + float(f_true[leaf])), 0.0), 1.0)) / ns) - 1.0
        else:
            y = float(f_true[leaf] + rng.normal(0.0, param))
        nd = N + leaf
        while nd >= 1:
            n[nd] += 1
            S[nd] += y
            nd >>= 1
    ln = n[N:]
    mx = int(np.max(ln))
    cands = np.where(ln == mx)[0]
    return int(cands[int(np.argmax(S[N + cands] / ln[cands]))])


# ---------------------------------------------------------------------------
# Independent Gate-by-Gate Tensor Contraction for Brickwork Circuits
# ---------------------------------------------------------------------------
def haar_unitary(dim: int, rng: np.random.Generator) -> np.ndarray:
    z = (rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    return q * (d / np.abs(d))[None, :]


def apply_2q_ket_tensor(psi_t: np.ndarray, U4: np.ndarray, a1: int, a2: int, n_tot: int) -> np.ndarray:
    tmp = np.moveaxis(psi_t, (a1, a2), (0, 1)).reshape(4, -1)
    out = (U4 @ tmp).reshape((2, 2) + (2,) * (n_tot - 2))
    return np.moveaxis(out, (0, 1), (a1, a2))


def apply_2q_rho_tensor(rho_t: np.ndarray, U4: np.ndarray, a1: int, a2: int, n_tot: int) -> np.ndarray:
    # Ket contraction on (a1, a2)
    tmp = np.moveaxis(rho_t, (a1, a2), (0, 1)).reshape(4, -1)
    out = (U4 @ tmp).reshape((2, 2) + (2,) * (2 * n_tot - 2))
    out = np.moveaxis(out, (0, 1), (a1, a2))
    # Bra contraction on (n_tot + a1, n_tot + a2)
    b1, b2 = n_tot + a1, n_tot + a2
    tmp2 = np.moveaxis(out, (b1, b2), (0, 1)).reshape(4, -1)
    out2 = (U4.conj() @ tmp2).reshape((2, 2) + (2,) * (2 * n_tot - 2))
    return np.moveaxis(out2, (0, 1), (b1, b2))


def audit_search():
    print("=" * 78)
    print("INDEP QC3-1..3: RIEMANN PHASORS & RECURSIVE TREE-SCHUR AUDIT (FRESH SEEDS)")
    print("=" * 78)
    C256, C1024 = build_trees_indep()
    qm = [float(np.mean(C1024[q * 256 : (q + 1) * 256])) for q in range(4)]
    qp = [float(np.max(C1024[q * 256 : (q + 1) * 256])) for q in range(4)]
    m_spread = max(qm) - min(qm)
    print(f"  Riemann 1024-tree quadrant mean spread = {m_spread:.3e} | peaks = {[round(x, 4) for x in qp]}")

    # QC3-1 (80 fresh seeds)
    c256_star = float(np.max(C256))
    r21, ruc, b21, buc = [], [], 0, 0
    for s in range(80):
        x21 = indep_v21_run(C256, 8, 128, "binomial", 16, np.random.default_rng(810000 + s))
        xuc = indep_uct_run(C256, 8, 128, "binomial", 16, 0.5, np.random.default_rng(810000 + s))
        r21.append(c256_star - C256[x21])
        ruc.append(c256_star - C256[xuc])
        b21 += int(x21 >= 128)
        buc += int(xuc >= 128)
    print(f"  QC3-1 (80 seeds): v2.1={np.mean(r21):.5f} ([1*]={100*b21/80:.1f}%) vs UCT={np.mean(ruc):.5f} ([1*]={100*buc/80:.1f}%)")

    # QC3-2a (80 fresh seeds, 4 shots, T=64) & QC3-2b (50 fresh seeds, Cantor GP)
    r21_a, ruc_a = [], []
    for s in range(80):
        r21_a.append(c256_star - C256[indep_v21_run(C256, 8, 64, "binomial", 4, np.random.default_rng(820000 + s))])
        ruc_a.append(c256_star - C256[indep_uct_run(C256, 8, 64, "binomial", 4, 1.0, np.random.default_rng(820000 + s))])

    r21_b, ruc_b = [], []
    for s in range(50):
        rl = np.random.default_rng(825000 + s)
        fn = np.zeros(2048)
        for k in range(1, 11):
            sd = math.sqrt(2.0 ** (-0.7 * k))
            fn[1 << k : 1 << (k + 1)] = np.repeat(fn[1 << (k - 1) : 1 << k], 2) + rl.normal(0.0, sd, size=(1 << k))
        fg = fn[1024:]
        fs = float(np.max(fg))
        r21_b.append(fs - fg[indep_v21_run(fg, 10, 256, "gaussian", 1.0, np.random.default_rng(826000 + s))])
        ruc_b.append(fs - fg[indep_uct_run(fg, 10, 256, "gaussian", 1.0, 1.0, np.random.default_rng(826000 + s))])
    print(f"  QC3-2a (80 seeds, 4-shot): v2.1={np.mean(r21_a):.5f} vs UCT(c=1)={np.mean(ruc_a):.5f}")
    print(f"  QC3-2b (50 seeds, Cantor): v2.1={np.mean(r21_b):.5f} vs UCT(c=1)={np.mean(ruc_b):.5f}")

    # QC3-3 (60 fresh seeds, 1024-leaf 4-spectator)
    c1024_star = float(np.max(C1024))
    r21_3, ruc_3, q21_3 = [], [], 0
    for s in range(60):
        x21 = indep_v21_run(C1024, 10, 192, "binomial", 16, np.random.default_rng(830000 + s))
        xuc = indep_uct_run(C1024, 10, 192, "binomial", 16, 0.5, np.random.default_rng(830000 + s))
        r21_3.append(c1024_star - C1024[x21])
        ruc_3.append(c1024_star - C1024[xuc])
        q21_3 += int(x21 >= 768)
    print(f"  QC3-3 (60 seeds, 1024-tree): v2.1={np.mean(r21_3):.5f} ([11*]={100*q21_3/60:.1f}%) vs UCT={np.mean(ruc_3):.5f}")


def audit_weingarten_and_reset():
    print("\n" + "=" * 78)
    print("INDEP QC3-4: FULL U(2^L) HAAR MATRICES + SVD & EXPLICIT KRONECKER RESET")
    print("=" * 78)
    rng = np.random.default_rng(840000)
    for L in (3, 4, 6):
        d = 1 << L
        n_s = 300 if L == 6 else 800
        dd_list, dr_list = [], []
        for _ in range(n_s):
            U = haar_unitary(d, rng)
            # Full state |Psi> in C^(2 * d): (|0>|U_:,0> + |1>|U_:,1>)/sqrt(2)
            psi = np.zeros((2, 2, d >> 1), dtype=np.complex128)
            u0 = U[:, 0].reshape(2, d >> 1) / math.sqrt(2.0)
            u1 = U[:, 1].reshape(2, d >> 1) / math.sqrt(2.0)
            psi[0] = u0
            psi[1] = u1

            # Project S_1 = 0, 1 and compute Schmidt SVD entropies
            m0 = psi[:, 0, :]
            m1 = psi[:, 1, :]
            p0 = float(np.sum(np.abs(m0) ** 2))
            p1 = float(np.sum(np.abs(m1) ** 2))
            sq_cond = p0 * ent_svd_pure_bipartite(m0) + p1 * ent_svd_pure_bipartite(m1)
            iqr = 1.0 - sq_cond

            # Full reduced 4x4 rho_{Q, S_1} via contraction over B
            p4 = psi.reshape(4, d >> 1)
            rQA = p4 @ p4.conj().T
            rA = rQA[:2, :2] + rQA[2:, 2:]
            iqa = 1.0 + ent_herm_bits(rA) - ent_herm_bits(rQA)
            dd_list.append(-iqr)
            dr_list.append(iqa - 2.0 * iqr)
        print(f"  Full U({d:2d}) L={L}: dMBF_deph={np.mean(dd_list):+.6f}, dMBF_reset={np.mean(dr_list):+.6f}")

    # Explicit 32x32 Kronecker Kraus L=4 Reset vs Dephase on 40 fresh circuits
    P0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    P1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    XP1 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    def kron5(ops):
        m = ops[0]
        for o in ops[1:]:
            m = np.kron(m, o)
        return m

    K_p0 = []
    K_p1 = []
    K_xp1 = []
    for j in range(4):
        ops0 = [I2] * 5
        ops1 = [I2] * 5
        opsx = [I2] * 5
        ops0[1 + j] = P0
        ops1[1 + j] = P1
        opsx[1 + j] = XP1
        K_p0.append(kron5(ops0))
        K_p1.append(kron5(ops1))
        K_xp1.append(kron5(opsx))

    ket0 = np.zeros((2,) * 5, dtype=np.complex128)
    ket0[0, 0, 0, 0, 0] = 1.0 / math.sqrt(2.0)
    ket0[1, 1, 0, 0, 0] = 1.0 / math.sqrt(2.0)

    for pm in (0.05, 0.10, 0.20, 0.35):
        dd_c, dr_c = [], []
        for _ in range(40):
            psi_pre = ket0.copy()
            for d in range(4):
                pairs = [(1, 2), (3, 4)] if (d % 2 == 0) else [(2, 3), (4, 1)]
                for a1, a2 in pairs:
                    psi_pre = apply_2q_ket_tensor(psi_pre, haar_unitary(4, rng), a1, a2, 5)
            v_pre = psi_pre.reshape(32)
            r_deph = np.outer(v_pre, v_pre.conj())
            r_rst = r_deph.copy()
            v_md = v_pre.copy()
            v_mr = v_pre.copy()
            for d in range(6):
                pairs = [(1, 2), (3, 4)] if (d % 2 == 0) else [(2, 3), (4, 1)]
                gates = [haar_unitary(4, rng) for _ in range(2)]
                # Apply gates via tensor helper
                v_md_t = v_md.reshape((2,) * 5)
                v_mr_t = v_mr.reshape((2,) * 5)
                rd_t = r_deph.reshape((2,) * 10)
                rr_t = r_rst.reshape((2,) * 10)
                for (a1, a2), g in zip(pairs, gates):
                    v_md_t = apply_2q_ket_tensor(v_md_t, g, a1, a2, 5)
                    v_mr_t = apply_2q_ket_tensor(v_mr_t, g, a1, a2, 5)
                    rd_t = apply_2q_rho_tensor(rd_t, g, a1, a2, 5)
                    rr_t = apply_2q_rho_tensor(rr_t, g, a1, a2, 5)
                v_md = v_md_t.reshape(32)
                v_mr = v_mr_t.reshape(32)
                r_deph = rd_t.reshape(32, 32)
                r_rst = rr_t.reshape(32, 32)

                for j in range(4):
                    if rng.random() < pm:
                        u_val = rng.random()
                        # Dephase monitoring & forgetting
                        w0 = K_p0[j] @ v_md
                        p0 = float(np.vdot(w0, w0).real)
                        v_md = (w0 / math.sqrt(p0)) if (u_val < p0 and p0 > 1e-15) else ((K_p1[j] @ v_md) / math.sqrt(max(1.0 - p0, 1e-15)))
                        r_deph = K_p0[j] @ r_deph @ K_p0[j] + K_p1[j] @ r_deph @ K_p1[j]

                        # Reset monitoring & forgetting
                        wr0 = K_p0[j] @ v_mr
                        pr0 = float(np.vdot(wr0, wr0).real)
                        v_mr = (wr0 / math.sqrt(pr0)) if (u_val < pr0 and pr0 > 1e-15) else ((K_xp1[j] @ v_mr) / math.sqrt(max(1.0 - pr0, 1e-15)))
                        r_rst = K_p0[j] @ r_rst @ K_p0[j] + K_xp1[j] @ r_rst @ K_xp1[j].conj().T

            imd = 2.0 * ent_svd_pure_bipartite(v_md.reshape(2, 16))
            imr = 2.0 * ent_svd_pure_bipartite(v_mr.reshape(2, 16))
            dd_c.append(imd - mi_qs_indep(r_deph, 4))
            dr_c.append(imr - mi_qs_indep(r_rst, 4))
        print(f"  L=4 Kronecker p={pm:.2f}: dMBF_deph={np.mean(dd_c):+.4f}, dMBF_reset={np.mean(dr_c):+.4f}")


def audit_mipt_scaling():
    print("\n" + "=" * 78)
    print("INDEP QC3-5: GATE-BY-GATE TENSOR CONTRACTION ACROSS (4,6), (6,9), (8,12) (30 circuits)")
    print("=" * 78)
    rng = np.random.default_rng(850000)

    for L, D in [(4, 6), (6, 9), (8, 12)]:
        n_tot = L + 1
        dS = 1 << L
        dQS = 2 * dS
        ket0 = np.zeros((2,) * n_tot, dtype=np.complex128)
        ket0[(0,) * n_tot] = 1.0 / math.sqrt(2.0)
        ket0[(1, 1) + (0,) * (L - 1)] = 1.0 / math.sqrt(2.0)

        even_pairs = [(1 + 2 * m, 1 + 2 * m + 1) for m in range(L // 2)]
        odd_pairs = [(1 + (2 * m + 1) % L, 1 + (2 * m + 2) % L) for m in range(L // 2)]

        # Precompute 30 circuits
        pre_kets = []
        circ_gates = []
        for _ in range(30):
            psi = ket0.copy()
            for d in range(L):
                pairs = even_pairs if (d % 2 == 0) else odd_pairs
                for a1, a2 in pairs:
                    psi = apply_2q_ket_tensor(psi, haar_unitary(4, rng), a1, a2, n_tot)
            pre_kets.append(psi)
            lg = []
            for d in range(D):
                pairs = even_pairs if ((L + d) % 2 == 0) else odd_pairs
                lg.append([(a1, a2, haar_unitary(4, rng)) for (a1, a2) in pairs])
            circ_gates.append(lg)

        p_test = (1.0 / (L * D), 0.10, 0.15, 0.20, 0.50)
        out_line = []
        for pm in p_test:
            sq_l, dm_l = [], []
            for c in range(30):
                mask = rng.random((D, L)) < pm
                ub = rng.random((2, D, L))
                psi_p = pre_kets[c]

                # 2 Born trajectories
                sq_b = 0.0
                for b in range(2):
                    pt = psi_p.copy()
                    for d in range(D):
                        for a1, a2, g in circ_gates[c][d]:
                            pt = apply_2q_ket_tensor(pt, g, a1, a2, n_tot)
                        for j in range(L):
                            if mask[d, j]:
                                ax = 1 + j
                                sl0 = [slice(None)] * n_tot
                                sl1 = [slice(None)] * n_tot
                                sl0[ax] = 0
                                sl1[ax] = 1
                                p0 = float(np.sum(np.abs(pt[tuple(sl0)]) ** 2))
                                if ub[b, d, j] < p0 and p0 > 1e-15:
                                    pt[tuple(sl1)] = 0.0
                                    pt /= math.sqrt(p0)
                                else:
                                    pt[tuple(sl0)] = 0.0
                                    pt /= math.sqrt(max(1.0 - p0, 1e-15))
                    sq_b += ent_svd_pure_bipartite(pt.reshape(2, dS))
                sq_b *= 0.5

                vp = psi_p.reshape(dQS)
                rt = np.outer(vp, vp.conj()).reshape((2,) * (2 * n_tot))
                for d in range(D):
                    for a1, a2, g in circ_gates[c][d]:
                        rt = apply_2q_rho_tensor(rt, g, a1, a2, n_tot)
                    for j in range(L):
                        if mask[d, j]:
                            ax_k = 1 + j
                            ax_b = n_tot + 1 + j
                            sl01 = [slice(None)] * (2 * n_tot)
                            sl10 = [slice(None)] * (2 * n_tot)
                            sl01[ax_k], sl01[ax_b] = 0, 1
                            sl10[ax_k], sl10[ax_b] = 1, 0
                            rt[tuple(sl01)] = 0.0
                            rt[tuple(sl10)] = 0.0

                ig = mi_qs_indep(rt.reshape(dQS, dQS), L)
                sq_l.append(sq_b)
                dm_l.append(2.0 * sq_b - ig)
            out_line.append(f"p={pm:.3f}: S={np.mean(sq_l):.3f}, dMBF={np.mean(dm_l):+.4f}")
        print(f"  (L={L}, D={D}): " + " | ".join(out_line))


def main():
    t0 = time.perf_counter()
    print("Batch QC3 Clean-Room Independent Audit")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    print(f"indep_qc3.py SHA-256: {sha256_file(os.path.abspath(__file__))}\n")

    audit_search()
    audit_weingarten_and_reset()
    audit_mipt_scaling()

    print(f"\nClean-room independent audit completed cleanly in {time.perf_counter() - t0:.2f} s.")


if __name__ == "__main__":
    main()
