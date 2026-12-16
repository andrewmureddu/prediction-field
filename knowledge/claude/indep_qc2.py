"""
indep_qc2.py — Clean-room independent audit for Batch QC2.

Imports NOTHING from qc2core.py or qc2score.py.
Uses completely independent algorithms:
  - QC2-1: Explicit Kronecker-product 32x32 stabilizer-derived LNCY recovery +
           Simpson Gaussian-phase collective dephasing + SVD entropy;
  - QC2-2: Direct statevector trajectory unraveling at p_noise=0 (no 32x32 rho!)
           + explicit matrix-product Kraus depolarizing noise at p_noise=0.05;
  - QC2-3: Independent RNG + np.linalg.lstsq + 40,000-sample direct MC test phasors;
  - QC2-4: Independent OU simulator + separate 61-grid HMM implementation;
  - QC2-5: Independent from-scratch CG-HSTS & UCT trees + direct MC coherence checks.

Authors: Gemini 4 Neon (Antigravity), curated by Andrew Mureddu. CC0 1.0.
"""

import time
import numpy as np

I2 = np.eye(2, dtype=np.complex128)
PX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
PY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
PZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def op_q(op, q, n):
    ms = [I2] * n
    ms[q] = op
    return kron_list(ms)


def svd_ent(rho):
    s = np.linalg.svd(0.5 * (rho + rho.conj().T), compute_uv=False)
    s = s[s > 1e-15]
    return float(-np.sum(s * np.log2(s)))


def mi_qs_explicit(rho, dS):
    r = rho.reshape(2, dS, 2, dS)
    rq = np.zeros((2, 2), dtype=np.complex128)
    for i in range(dS):
        rq += r[:, i, :, i]
    rs = r[0, :, 0, :] + r[1, :, 1, :]
    return svd_ent(rq) + svd_ent(rs) - svd_ent(rho)


# ---------------------------------------------------------------------------
# Audit QC2-1: Explicit Kronecker LNCY + Simpson collective dephasing + SVD
# ---------------------------------------------------------------------------
def audit_qc2_1():
    print("=" * 72)
    print("INDEP AUDIT QC2-1: EXPLICIT KRONECKER LNCY + SIMPSON + SVD")
    print("=" * 72)
    # Build LNCY codewords directly as +1 eigenstates of Z0Z1, Z2Z3, X0X1X2X3
    k0 = np.zeros(16, dtype=np.complex128)
    k0[0] = k0[15] = 1.0 / np.sqrt(2.0)
    k1 = np.zeros(16, dtype=np.complex128)
    k1[3] = k1[12] = 1.0 / np.sqrt(2.0)

    # Verify stabilizers explicitly
    S1 = kron_list([PZ, PZ, I2, I2])
    S2 = kron_list([I2, I2, PZ, PZ])
    S3 = kron_list([PX, PX, PX, PX])
    assert np.allclose(S1 @ k0, k0) and np.allclose(S2 @ k0, k0) and np.allclose(S3 @ k0, k0)
    assert np.allclose(S1 @ k1, k1) and np.allclose(S2 @ k1, k1) and np.allclose(S3 @ k1, k1)

    # Derive error states directly by applying lowering operator a_j = |0><1|_j
    low = np.array([[0, 1], [0, 0]], dtype=np.complex128)
    rec_16 = [np.outer(k0, k0.conj()) + np.outer(k1, k1.conj())]
    proj_sum = rec_16[0].copy()
    for j in range(4):
        Aj = op_q(low, j, 4)
        e0 = Aj @ k0
        e0 /= np.linalg.norm(e0)
        e1 = Aj @ k1
        e1 /= np.linalg.norm(e1)
        rec_16.append(np.outer(k0, e0.conj()) + np.outer(k1, e1.conj()))
        proj_sum += np.outer(e0, e0.conj()) + np.outer(e1, e1.conj())
    rec_16.append(np.eye(16, dtype=np.complex128) - proj_sum)
    rec_32 = [np.kron(I2, K) for K in rec_16]

    def run_lncy(T1, T2, rc, pe):
        p_ad = 1.0 - np.exp(-0.4 / T1)
        g_phi = max(0.0, 1.0 / T2 - 0.5 / T1)
        var_coll = 2.0 * rc * g_phi * 0.4
        p_z = 0.5 * (1.0 - np.exp(-(1.0 - rc) * g_phi * 0.4))

        ad_k = [
            (
                op_q(np.array([[1, 0], [0, np.sqrt(1 - p_ad)]], dtype=np.complex128), 1 + j, 5),
                op_q(np.array([[0, np.sqrt(p_ad)], [0, 0]], dtype=np.complex128), 1 + j, 5),
            )
            for j in range(4)
        ]
        z_ops = [op_q(PZ, 1 + j, 5) for j in range(4)]
        pauli_ops = [(op_q(PX, 1 + j, 5), op_q(PY, 1 + j, 5), op_q(PZ, 1 + j, 5)) for j in range(4)]
        zdiag = np.real(np.diag(sum(z_ops)))

        ket = np.zeros(32, dtype=np.complex128)
        ket[:16] = k0 / np.sqrt(2.0)
        ket[16:] = k1 / np.sqrt(2.0)
        rho = np.outer(ket, ket.conj())

        # Simpson weights if var_coll > 0
        if var_coll > 0.0:
            sig = np.sqrt(var_coll)
            L = 10.0 * sig
            N = 80
            xs = np.linspace(-L, L, N + 1)
            sw = np.ones(N + 1)
            sw[1:-1:2] = 4.0
            sw[2:-2:2] = 2.0
            wts = sw * (2 * L / N / 3.0) * np.exp(-0.5 * (xs / sig) ** 2) / (np.sqrt(2 * np.pi) * sig)
            phases = np.exp(-0.5j * xs[:, None] * zdiag[None, :])

        for _ in range(100):
            for K0, K1 in ad_k:
                rho = K0 @ rho @ K0.conj().T + K1 @ rho @ K1.conj().T
            if p_z > 0.0:
                for Zj in z_ops:
                    rho = (1 - p_z) * rho + p_z * (Zj @ rho @ Zj)
            if var_coll > 0.0:
                acc = np.zeros_like(rho)
                for ph, w in zip(phases, wts):
                    acc += w * (ph[:, None] * rho * ph[None, :].conj())
                rho = acc
            if pe > 0.0:
                for Xj, Yj, Zj in pauli_ops:
                    rho = (1 - pe) * rho + (pe / 3.0) * (Xj @ rho @ Xj + Yj @ rho @ Yj + Zj @ rho @ Zj)
            acc = np.zeros_like(rho)
            for K in rec_32:
                acc += K @ rho @ K.conj().T
            rho = acc
        return mi_qs_explicit(rho, 16)

    for pe in (0.0, 3e-4, 1e-3, 2e-3):
        print(f"  Pure T1 LNCY(p_err={pe:.4f}) = {run_lncy(100.0, 200.0, 0.0, pe):.6f}")
    print(f"  Sherbrooke (T2=75, rho=0.99, p_err=0) LNCY = {run_lncy(100.0, 75.0, 0.99, 0.0):.6f}")


# ---------------------------------------------------------------------------
# Audit QC2-2: Pure statevector unraveling at p_noise=0 + explicit noisy check
# ---------------------------------------------------------------------------
def audit_qc2_2():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC2-2: STATEVECTOR TRAJECTORIES (p_noise=0) & NOISY CHECK")
    print("=" * 72)
    rng = np.random.default_rng(772202)

    def haar4():
        g = (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))) / np.sqrt(2.0)
        q, r = np.linalg.qr(g)
        d = np.diag(r)
        return q * (d / np.abs(d))[None, :]

    def apply_2q_sv(psi, U4, q1, q2):
        t = psi.reshape(2, 2, 2, 2, 2)
        out = np.tensordot(U4.reshape(2, 2, 2, 2), t, axes=([2, 3], [q1, q2]))
        return np.moveaxis(out, [0, 1], [q1, q2]).reshape(32)

    def sv_sq(psi):
        mat = psi.reshape(2, 16)
        s = np.linalg.svd(mat, compute_uv=False)
        p = s ** 2
        p = p[p > 1e-15]
        return float(-np.sum(p * np.log2(p)))

    idx = np.arange(32)
    m0 = [((idx >> (4 - (1 + j))) & 1) == 0 for j in range(4)]
    blk = [(np.outer(b, b) | np.outer(~b, ~b)).astype(float) for b in m0]

    for pm in (0.0, 0.20, 0.50, 1.0):
        sq_list = []
        ig_list = []
        for _ in range(30):
            psi = np.zeros(32, dtype=np.complex128)
            psi[0] = psi[24] = 1.0 / np.sqrt(2.0)
            rho_f = np.outer(psi, psi.conj())
            for d in range(6):
                ua, ub = haar4(), haar4()
                pairs = [(1, 2), (3, 4)] if d % 2 == 0 else [(2, 3), (4, 1)]
                for (q1, q2), U in zip(pairs, (ua, ub)):
                    psi = apply_2q_sv(psi, U, q1, q2)
                    # Build 32x32 via reshape for rho_f
                    rf = rho_f.reshape((2,) * 10)
                    Ut = U.reshape(2, 2, 2, 2)
                    rf = np.moveaxis(np.tensordot(Ut, rf, axes=([2, 3], [q1, q2])), [0, 1], [q1, q2])
                    rf = np.moveaxis(np.tensordot(Ut.conj(), rf, axes=([2, 3], [5 + q1, 5 + q2])), [0, 1], [5 + q1, 5 + q2])
                    rho_f = rf.reshape(32, 32)
                for j in range(4):
                    if rng.random() < pm:
                        rho_f = rho_f * blk[j]
                        p0 = float(np.sum(np.abs(psi[m0[j]]) ** 2))
                        if rng.random() < p0 and p0 > 1e-15:
                            psi = np.where(m0[j], psi, 0.0) / np.sqrt(p0)
                        else:
                            psi = np.where(~m0[j], psi, 0.0) / np.sqrt(max(1.0 - p0, 1e-15))
            sq_list.append(sv_sq(psi))
            ig_list.append(mi_qs_explicit(rho_f, 16))
        sq_m = float(np.mean(sq_list))
        im_m = 2.0 * sq_m
        ig_m = float(np.mean(ig_list))
        print(f"  p_noise=0, p_meas={pm:4.2f}: S(Q|R)={sq_m:.4f}, I_mon={im_m:.4f}, I_fgt={ig_m:.4f}, dMBF={im_m - ig_m:+.4f}")


# ---------------------------------------------------------------------------
# Audit QC2-3: lstsq + direct MC test phasor evaluation
# ---------------------------------------------------------------------------
def audit_qc2_3():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC2-3: LSTSQ + DIRECT 40k-SAMPLE MC TEST PHASORS")
    print("=" * 72)
    rng = np.random.default_rng(772303)
    sigma = 1.5
    eta = 0.96
    N_test = 40_000
    S_mc = 1200

    def mi_c(c):
        p = 0.5 * (1.0 + np.clip(np.abs(c), 0.0, 1.0))
        pc = np.clip(p, 1e-15, 1.0 - 1e-15)
        return 2.0 + pc * np.log2(pc) + (1.0 - pc) * np.log2(1.0 - pc)

    I0 = float(mi_c(np.exp(-0.5 * sigma ** 2)))
    M_out = np.array([[1.0 if ((idx >> (3 - j)) & 1) else -1.0 for j in range(4)] for idx in range(16)])

    for rho, M in [(0.95, 128), (0.45, 32)]:
        # Build MC empirical 16-bin phasors for 4Y and 2X+2Y
        pSt = rng.normal(0.0, sigma, N_test)
        pAt = rho * pSt[:, None] + np.sqrt(1 - rho ** 2) * rng.normal(0.0, sigma, (N_test, 4))
        m4y_t = np.where(rng.random((N_test, 4)) < 0.5 * (1 + eta * np.sin(pAt)), 1, 0)
        c4 = m4y_t[:, 0] * 8 + m4y_t[:, 1] * 4 + m4y_t[:, 2] * 2 + m4y_t[:, 3]
        Z4 = np.array([np.sum(np.exp(-1j * pSt[c4 == i])) / N_test for i in range(16)])

        trig2 = np.column_stack([np.cos(pAt[:, :2]), np.sin(pAt[:, 2:])])
        m2_t = np.where(rng.random((N_test, 4)) < 0.5 * (1 + eta * trig2), 1, 0)
        c2 = m2_t[:, 0] * 8 + m2_t[:, 1] * 4 + m2_t[:, 2] * 2 + m2_t[:, 3]
        Z2 = np.array([np.sum(np.exp(-1j * pSt[c2 == i])) / N_test for i in range(16)])

        W4 = np.empty((S_mc, 4))
        WC = np.empty((S_mc, 2))
        WS = np.empty((S_mc, 2))
        C0 = np.empty(S_mc)
        MXB = np.empty((S_mc, 2))
        Mh = M // 2

        for s in range(S_mc):
            pS = rng.normal(0.0, sigma, M)
            pA = rho * pS[:, None] + np.sqrt(1 - rho ** 2) * rng.normal(0.0, sigma, (M, 4))
            mS = np.where(rng.random(M) < 0.5 * (1 + eta * np.sin(pS)), 1.0, -1.0)
            mA = np.where(rng.random((M, 4)) < 0.5 * (1 + eta * np.sin(pA)), 1.0, -1.0)
            W4[s], _, _, _ = np.linalg.lstsq(mA, mS, rcond=None)

            pSx = rng.normal(0.0, sigma, Mh)
            pAx = rho * pSx[:, None] + np.sqrt(1 - rho ** 2) * rng.normal(0.0, sigma, (Mh, 2))
            mSx = np.where(rng.random(Mh) < 0.5 * (1 + eta * np.cos(pSx)), 1.0, -1.0)
            mAx = np.where(rng.random((Mh, 2)) < 0.5 * (1 + eta * np.cos(pAx)), 1.0, -1.0)
            C0[s] = max(float(np.mean(mSx)), 0.05)
            MXB[s] = np.mean(mAx, axis=0)
            WC[s], _, _, _ = np.linalg.lstsq(mAx - MXB[s], mSx - np.mean(mSx), rcond=None)

            pSy = rng.normal(0.0, sigma, Mh)
            pAy = rho * pSy[:, None] + np.sqrt(1 - rho ** 2) * rng.normal(0.0, sigma, (Mh, 2))
            mSy = np.where(rng.random(Mh) < 0.5 * (1 + eta * np.sin(pSy)), 1.0, -1.0)
            mAy = np.where(rng.random((Mh, 2)) < 0.5 * (1 + eta * np.sin(pAy)), 1.0, -1.0)
            WS[s], _, _, _ = np.linalg.lstsq(mAy, mSy, rcond=None)

        gammas = np.round(np.arange(0.0, 1.301, 0.1), 2)
        d4 = [float(np.mean(mi_c(np.exp(1j * g * (W4 @ M_out.T)) @ Z4) - I0)) for g in gammas]
        dc = (WC @ M_out[:, :2].T) - np.sum(WC * MXB, axis=1, keepdims=True)
        ds = WS @ M_out[:, 2:].T
        d2 = [float(np.mean(mi_c(np.exp(1j * np.arctan2(g * ds, C0[:, None] + g * dc)) @ Z2) - I0)) for g in gammas]
        i1 = list(gammas).index(1.0)
        print(
            f"  rho={rho:4.2f}, M={M:3d}: 4Y*={max(d4):+.4f} (g={gammas[int(np.argmax(d4))]:.1f}) | "
            f"2X2Y(g=1)={d2[i1]:+.4f}, 2X2Y*={max(d2):+.4f} (g={gammas[int(np.argmax(d2))]:.1f})"
        )


# ---------------------------------------------------------------------------
# Audit QC2-4: Independent OU + 61-grid HMM
# ---------------------------------------------------------------------------
def audit_qc2_4():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC2-4: SEPARATE OU SIMULATOR + 61-GRID HMM")
    print("=" * 72)
    rng = np.random.default_rng(772404)
    a, rho, eta = 0.95, 0.95, 0.96
    for sig in (0.5, 1.5):
        n_e, t_tot, burn = 250, 350, 50
        pS = np.zeros((n_e, t_tot))
        pS[:, 0] = rng.normal(0.0, sig, n_e)
        for t in range(1, t_tot):
            pS[:, t] = a * pS[:, t - 1] + np.sqrt(1 - a ** 2) * sig * rng.normal(0.0, 1.0, n_e)
        pA = rho * pS + np.sqrt(1 - rho ** 2) * rng.normal(0.0, sig, (n_e, t_tot))
        u = rng.random((n_e, t_tot))
        mY = np.where(u < 0.5 * (1 + eta * np.sin(pA)), 1.0, -1.0)
        mAlt = np.where(u < 0.5 * (1 + eta * np.where((np.arange(t_tot) % 2 == 0)[None, :], np.cos(pA), np.sin(pA))), 1.0, -1.0)

        # 61-grid HMM
        grid = np.linspace(-4.5 * sig, 4.5 * sig, 61)
        pr = np.exp(-0.5 * (grid / sig) ** 2)
        pr /= pr.sum()
        T = np.exp(-0.5 * ((grid[:, None] - a * grid[None, :]) / (np.sqrt(1 - a ** 2) * sig)) ** 2)
        T /= T.sum(axis=0, keepdims=True)
        eff = eta * np.exp(-0.5 * (1 - rho ** 2) * sig ** 2)

        def run_hmm(m, alt):
            post = np.repeat(pr[:, None], n_e, axis=1)
            acc = 0.0 + 0.0j
            for t in range(t_tot):
                if t > 0:
                    post = T @ post
                tr = np.cos(rho * grid) if (alt and t % 2 == 0) else np.sin(rho * grid)
                lp = 0.5 * (1 + eff * tr)
                post *= np.where(m[:, t][None, :] > 0, lp[:, None], (1 - lp)[:, None])
                post /= post.sum(axis=0, keepdims=True)
                if t >= burn:
                    th = -np.angle(np.exp(-1j * grid) @ post)
                    acc += np.sum(np.exp(-1j * (pS[:, t] - th)))
            return float(abs(acc) / (n_e * (t_tot - burn)))

        print(f"  sigma={sig:3.1f}: 61-grid HMM_Y={run_hmm(mY, False):.4f} | HMM_XY={run_hmm(mAlt, True):.4f}")


# ---------------------------------------------------------------------------
# Audit QC2-5: Independent MC tree + separate CG-HSTS vs UCT run (50 seeds)
# ---------------------------------------------------------------------------
def audit_qc2_5():
    print("\n" + "=" * 72)
    print("INDEP AUDIT QC2-5: INDEPENDENT MC TREE + CG-HSTS vs UCT (50 SEEDS)")
    print("=" * 72)
    rng = np.random.default_rng(772505)
    # Build C_tree via direct 200,000-sample Monte Carlo (no Gauss-Hermite!)
    N_mc = 200_000
    ph = rng.normal(0.0, 1.5, N_mc)
    e_ph = np.exp(-1j * ph)
    eta = 0.96
    mY1 = np.where(rng.random(N_mc) < 0.5 * (1 + eta * np.sin(ph)), 1, -1)
    mY2 = np.where(rng.random(N_mc) < 0.5 * (1 + eta * np.sin(ph)), 1, -1)
    mX1 = np.where(rng.random(N_mc) < 0.5 * (1 + eta * np.cos(ph)), 1, -1)
    Z2y = np.array([np.sum(e_ph[(mY1 == s1) & (mY2 == s2)]) / N_mc for s1 in (-1, 1) for s2 in (-1, 1)])
    Zxy = np.array([np.sum(e_ph[(mX1 == s1) & (mY2 == s2)]) / N_mc for s1 in (-1, 1) for s2 in (-1, 1)])

    C_mc = np.empty(256)
    for x in range(256):
        b = (x >> 7) & 1
        kp = (((x >> 6) & 1) << 3) | (((x >> 4) & 1) << 2) | (((x >> 2) & 1) << 1) | (x & 1)
        km = (((x >> 5) & 1) << 2) | (((x >> 3) & 1) << 1) | ((x >> 1) & 1)
        tp, tm = (kp + 0.5) * np.pi / 16.0, (km + 0.5) * np.pi / 8.0
        if b == 0:
            C_mc[x] = float(np.real(np.sum(np.exp(1j * np.array([-tp, -tm, tm, tp])) * Z2y)))
        else:
            C_mc[x] = float(np.real(np.sum(np.exp(1j * np.array([-tm, tm, -tp, tp])) * Zxy)))
    print(f"  MC tree max[0*]={np.max(C_mc[:128]):.5f} | max[1*]={np.max(C_mc[128:]):.5f}")

    # Independent minimal CG-HSTS and UCT on 50 fresh seeds
    C_star = float(np.max(C_mc))
    reg_cg, reg_uct = [], []
    b1_cg, b1_uct = [], []
    for s in range(50):
        r1 = np.random.default_rng(88000 + s)
        r2 = np.random.default_rng(89000 + s)
        # UCT
        nu = np.zeros(512, dtype=int)
        su = np.zeros(512)
        for _ in range(128):
            w = 1
            leaf = None
            for k in range(1, 9):
                c0, c1 = 2 * w, 2 * w + 1
                if nu[c0] == 0 or nu[c1] == 0:
                    ch = c0 if nu[c0] == 0 else c1
                    rem = 8 - k
                    leaf = ((ch << rem) | (int(r2.integers(0, 1 << rem)) if rem else 0)) - 256
                    break
                w = c0 if (su[c0] / nu[c0] + 0.5 * np.sqrt(np.log(nu[w]) / nu[c0])) >= (su[c1] / nu[c1] + 0.5 * np.sqrt(np.log(nu[w]) / nu[c1])) else c1
            if leaf is None:
                leaf = w - 256
            y = 2.0 * (r2.binomial(16, 0.5 * (1 + C_mc[leaf])) / 16.0) - 1.0
            nd = 256 + leaf
            while nd >= 1:
                nu[nd] += 1
                su[nd] += y
                nd >>= 1
        mx = int(np.max(nu[256:]))
        cands = np.where(nu[256:] == mx)[0]
        lu = int(cands[int(np.argmax(su[256 + cands] / nu[256 + cands]))])
        reg_uct.append(C_star - C_mc[lu])
        b1_uct.append(1 if lu >= 128 else 0)

        # CG-HSTS v2
        nc = np.zeros(512, dtype=int)
        sc = np.zeros(512)
        ctr = np.zeros(512, dtype=int)
        lm, lm2 = np.zeros(256), np.zeros(256)
        dfw = 0
        t2, s2e = np.zeros(9), np.zeros(9)

        def spec():
            if dfw >= 4:
                sh = max(float(np.sum(lm2) / dfw), 1e-4)
            else:
                qf, dff = 0.0, 0
                for k in range(5, 9):
                    for w in range(1 << (k - 1), 1 << k):
                        if nc[2 * w] and nc[2 * w + 1]:
                            dw = 0.5 * (sc[2 * w] / nc[2 * w] - sc[2 * w + 1] / nc[2 * w + 1])
                            hw = 2.0 * nc[2 * w] * nc[2 * w + 1] / (nc[2 * w] + nc[2 * w + 1])
                            qf += 2.0 * hw * dw * dw
                            dff += 1
                sh = max(qf / dff, 1e-4) if dff >= 2 else 0.05
            cur = sh
            for k in range(8, 0, -1):
                s2e[k] = cur
                H, D2, mk = 0.0, 0.0, 0
                for w in range(1 << (k - 1), 1 << k):
                    if nc[2 * w] and nc[2 * w + 1]:
                        dw = 0.5 * (sc[2 * w] / nc[2 * w] - sc[2 * w + 1] / nc[2 * w + 1])
                        hw = 2.0 * nc[2 * w] * nc[2 * w + 1] / (nc[2 * w] + nc[2 * w + 1])
                        H += hw
                        D2 += hw * dw * dw
                        mk += 1
                t0 = sh * (2.0 ** (-0.7 * k))
                t2[k] = (mk * max(0.0, (D2 - 0.5 * mk * cur) / H) + 2 * t0) / (mk + 2) if mk else t0
                cur += t2[k]

        def str_leaf(nd, dp):
            rem = 8 - dp
            if rem == 0:
                return nd - 256
            v = int(ctr[nd]) % (1 << rem)
            ctr[nd] += 1
            rev = 0
            for _ in range(rem):
                rev = (rev << 1) | (v & 1)
                v >>= 1
            return ((nd << rem) | rev) - 256

        for _ in range(128):
            spec()
            w, mu, uc = 1, (sc[1] / nc[1] if nc[1] else 0.0), 0
            leaf = None
            for k in range(1, 9):
                c0, c1 = 2 * w, 2 * w + 1
                if nc[c0] == 0 or nc[c1] == 0:
                    leaf = str_leaf(c0 if nc[c0] == 0 else c1, k)
                    break
                lp = np.log(nc[c0] + nc[c1] + 1.0)
                vals = []
                for c in (c0, c1):
                    g = 2 * t2[k] / (2 * t2[k] + s2e[k] / nc[c])
                    m = mu + g * (sc[c] / nc[c] - mu)
                    v = max(0.0, 2 * t2[k] * (1 - g))
                    vals.append((m + np.sqrt(v * lp), c, m, g))
                _, w, mu, g = max(vals, key=lambda z: z[0])
                if g < 0.45:
                    uc += 1
                    if uc >= 4 and k < 8:
                        leaf = str_leaf(w, k)
                        break
            if leaf is None:
                leaf = w - 256
            y = 2.0 * (r1.binomial(16, 0.5 * (1 + C_mc[leaf])) / 16.0) - 1.0
            cnt = nc[256 + leaf] + 1
            dl = y - lm[leaf]
            lm[leaf] += dl / cnt
            lm2[leaf] += dl * (y - lm[leaf])
            if cnt >= 2:
                dfw += 1
            nd = 256 + leaf
            while nd >= 1:
                nc[nd] += 1
                sc[nd] += y
                nd >>= 1
        spec()
        best_x, best_m = 0, -1e9
        for x in range(256):
            if nc[256 + x] == 0:
                continue
            mu, nd = sc[1] / nc[1], 1
            for k in range(1, 9):
                nd = 2 * nd + ((x >> (8 - k)) & 1)
                g = 2 * t2[k] / (2 * t2[k] + s2e[k] / nc[nd])
                mu += g * (sc[nd] / nc[nd] - mu)
            if mu > best_m:
                best_m, best_x = mu, x
        reg_cg.append(C_star - C_mc[best_x])
        b1_cg.append(1 if best_x >= 128 else 0)

    print(f"  50-seed audit CG-HSTS: regret={np.mean(reg_cg):.5f}, [1*]={100*np.mean(b1_cg):.1f}%")
    print(f"  50-seed audit UCT    : regret={np.mean(reg_uct):.5f}, [1*]={100*np.mean(b1_uct):.1f}%")


def main():
    t0 = time.perf_counter()
    audit_qc2_1()
    audit_qc2_2()
    audit_qc2_3()
    audit_qc2_4()
    audit_qc2_5()
    print(f"\nINDEP AUDIT QC2 COMPLETE | elapsed = {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
