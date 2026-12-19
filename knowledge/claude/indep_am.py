"""Clean-room independent verification for Batch AM (§44: Many-mode interleavings).

Imports NOTHING from `amcore.py`, `amscore.py`, `ocore.py`, or `gauss_core.py`.
Independent numerical routes:
  1. Explicit 2n x 2n covariance matrices in interleaved (x_1, p_1, ..., x_n, p_n) order
     evolved by explicit symplectic two-mode squeezers and beam-splitter matrices
     (9-mode / 18x18 circuit for AM1, AM2, AM3a, AM5; explicit 11-mode / 22x22 4-collision
     circuit for AM3b and AM4 — never uses the derived 4x4 closed-form matrix!).
  2. Symplectic eigenvalues via |eigvals(1j * Omega @ V)| with adjacent-pair averaging.
  3. Classical Family-J readout via full 8x8 linear measurement map C V_BB C^T + Sigma_n
     and coordinate/pattern search (no X/P block decomposition, no Nelder-Mead).
"""

from __future__ import annotations

import math
import time
import numpy as np


def omega_mat(n_modes: int) -> np.ndarray:
    Om = np.zeros((2 * n_modes, 2 * n_modes), dtype=np.float64)
    for k in range(n_modes):
        Om[2 * k, 2 * k + 1] = 1.0
        Om[2 * k + 1, 2 * k] = -1.0
    return Om


def g_bos_bits(nu: np.ndarray) -> np.ndarray:
    out = np.zeros_like(nu, dtype=np.float64)
    m = nu > 1.0 + 1e-15
    if np.any(m):
        v = nu[m]
        out[m] = 0.5 * (v + 1.0) * np.log2(0.5 * (v + 1.0)) - 0.5 * (v - 1.0) * np.log2(0.5 * (v - 1.0))
    return out


def vn_entropy(V: np.ndarray, modes: list[int] | None = None) -> float:
    if modes is not None:
        idx: list[int] = []
        for m in modes:
            idx.extend([2 * m, 2 * m + 1])
        V = V[np.ix_(idx, idx)]
    n_m = V.shape[0] // 2
    Om = omega_mat(n_m)
    ev = np.sort(np.abs(np.linalg.eigvals(1j * (Om @ V))))
    nus = np.maximum(1.0, 0.5 * (ev[0::2] + ev[1::2]))
    return float(np.sum(g_bos_bits(nus)))


def apply_bs_symp(V: np.ndarray, m1: int, m2: int, tau: float) -> None:
    """In-place symplectic beam splitter on modes (m1, m2) in xpxp order."""
    tau_c = float(np.clip(tau, 0.0, 1.0))
    ct = math.sqrt(tau_c)
    st = math.sqrt(1.0 - tau_c)
    for offset in (0, 1):
        i = 2 * m1 + offset
        j = 2 * m2 + offset
        ri = V[i, :].copy()
        rj = V[j, :].copy()
        V[i, :] = ct * ri + st * rj
        V[j, :] = -st * ri + ct * rj
        ci = V[:, i].copy()
        cj = V[:, j].copy()
        V[:, i] = ct * ci + st * cj
        V[:, j] = -st * ci + ct * cj


def init_tmsv_block(V: np.ndarray, m1: int, m2: int, diag_val: float) -> None:
    """Initialize modes (m1, m2) as TMSV with diagonal variance `diag_val` >= 1."""
    off = math.sqrt(max(0.0, diag_val * diag_val - 1.0))
    i_x, i_p = 2 * m1, 2 * m1 + 1
    j_x, j_p = 2 * m2, 2 * m2 + 1
    V[i_x, i_x] = V[i_p, i_p] = V[j_x, j_x] = V[j_p, j_p] = diag_val
    V[i_x, j_x] = V[j_x, i_x] = off
    V[i_p, j_p] = V[j_p, i_p] = -off


def circuit_3stage_8x8(
    eta: float,
    w: float,
    alpha: float,
    nbar: float,
    r: float = 0.5,
    y: float = 1.0,
) -> np.ndarray:
    """Explicit 9-mode (18x18) symplectic circuit returning 8x8 covariance of (Q, S', F_k, R_k^y)."""
    eta = float(np.clip(eta, 1e-14, 1.0 - 1e-14))
    w = float(np.clip(w, 0.0, 1.0 - eta))
    alpha = float(np.clip(alpha, eta + w, 1.0))
    y = float(np.clip(y, 0.0, 1.0))

    # Modes: 0:Q, 1:S, 2:E_pre, 3:R_pre, 4:E_k, 5:R_k, 6:E_post, 7:R_post, 8:A_vac
    V = np.eye(18, dtype=np.float64)
    c = math.cosh(2.0 * r)
    a = 2.0 * nbar + 1.0
    init_tmsv_block(V, 0, 1, c)
    init_tmsv_block(V, 2, 3, a)
    init_tmsv_block(V, 4, 5, a)
    init_tmsv_block(V, 6, 7, a)

    tau_pre = alpha
    tau_k = (alpha - w) / alpha if alpha > 0.0 else 1.0
    tau_post = eta / (alpha - w) if (alpha - w) > 0.0 else 1.0

    apply_bs_symp(V, 1, 2, tau_pre)
    apply_bs_symp(V, 1, 4, tau_k)
    apply_bs_symp(V, 1, 6, tau_post)
    apply_bs_symp(V, 5, 8, y)

    keep = [0, 1, 4, 5]
    idx: list[int] = []
    for m in keep:
        idx.extend([2 * m, 2 * m + 1])
    return V[np.ix_(idx, idx)].copy()


def circuit_equal_loss_8x8(
    eta: float,
    k_pos: int,
    N_modes: int,
    nbar: float,
    r: float = 0.5,
    y: float = 1.0,
) -> np.ndarray:
    """Explicit (2N + 3)-mode symplectic circuit for N <= 8, or 9-mode collapsed circuit for large N."""
    if N_modes <= 8:
        M_tot = 2 * N_modes + 3
        V = np.eye(2 * M_tot, dtype=np.float64)
        c = math.cosh(2.0 * r)
        a = 2.0 * nbar + 1.0
        init_tmsv_block(V, 0, 1, c)
        for j in range(1, N_modes + 1):
            init_tmsv_block(V, 2 * j, 2 * j + 1, a)

        w0 = (1.0 - eta) / float(N_modes)
        for j in range(1, N_modes + 1):
            alp_prev = 1.0 - float(j - 1) * w0
            tau_j = (alp_prev - w0) / alp_prev
            apply_bs_symp(V, 1, 2 * j, tau_j)

        apply_bs_symp(V, 2 * k_pos + 1, 2 * N_modes + 2, y)
        keep = [0, 1, 2 * k_pos, 2 * k_pos + 1]
        idx: list[int] = []
        for m in keep:
            idx.extend([2 * m, 2 * m + 1])
        return V[np.ix_(idx, idx)].copy()

    w0 = (1.0 - eta) / float(N_modes)
    alp_k = 1.0 - float(k_pos - 1) * w0
    return circuit_3stage_8x8(eta, w0, alp_k, nbar, r=r, y=y)


def cmi_quantum_8x8(V8: np.ndarray) -> float:
    return (
        vn_entropy(V8, [0, 2, 3])
        + vn_entropy(V8, [1, 2, 3])
        - vn_entropy(V8, [2, 3])
        - vn_entropy(V8, [0, 1, 2, 3])
    )


def I0_symp(eta: float, nbar: float, r: float = 0.5) -> float:
    V8 = circuit_3stage_8x8(eta, 0.0, 1.0, nbar, r=r, y=0.0)
    return vn_entropy(V8, [0]) + vn_entropy(V8, [1]) - vn_entropy(V8, [0, 1])


def cmi_J_8x8(V8: np.ndarray, a_J: float, b_J: float, s_J: float, dsigma: float) -> float:
    """Full 8x8 linear-measurement Schur complement for Family-J."""
    V_AA = V8[:4, :4]
    V_AB = V8[:4, 4:]
    V_BB = V8[4:, 4:]
    C = np.array(
        [
            [1.0, 0.0, -a_J, 0.0],
            [0.0, 1.0, 0.0, b_J],
        ],
        dtype=np.float64,
    )
    base = abs(1.0 - a_J * b_J) + max(0.0, dsigma)
    s_c = float(np.clip(s_J, -8.5, 8.5))
    Sigma_n = np.diag([base * math.exp(-2.0 * s_c), base * math.exp(2.0 * s_c)])
    M_zz = C @ V_BB @ C.T + Sigma_n
    K_cr = V_AB @ C.T
    V_c = V_AA - K_cr @ np.linalg.solve(M_zz, K_cr.T)
    V_c = 0.5 * (V_c + V_c.T)
    return vn_entropy(V_c, [0]) + vn_entropy(V_c, [1]) - vn_entropy(V_c, [0, 1])


def opt_J_8x8(V8: np.ndarray) -> float:
    """Coordinate-pattern search over Family-J on 8x8 covariance V8."""
    best = cmi_J_8x8(V8, 1.0, 1.0, 0.0, 0.0)
    best_p = [1.0, 1.0, 0.0, 0.0]

    for kap in np.concatenate([np.linspace(0.0, 0.85, 18), np.linspace(0.86, 1.16, 61), np.linspace(1.2, 3.2, 21)]):
        kf = float(kap)
        v = cmi_J_8x8(V8, kf, kf, 0.0, 0.0)
        if v < best:
            best, best_p = v, [kf, kf, 0.0, 0.0]

    for ds in (1e-4, 1e-3, 6.7e-3, 2e-2, 7e-2):
        for kf in (0.99, 0.997, 1.0, 1.005):
            v = cmi_J_8x8(V8, kf, kf, 0.0, ds)
            if v < best:
                best, best_p = v, [kf, kf, 0.0, ds]

    for ap in np.linspace(0.55, 1.95, 29):
        af = float(ap)
        v = cmi_J_8x8(V8, af, 1.0 / af, 0.0, 0.0)
        if v < best:
            best, best_p = v, [af, 1.0 / af, 0.0, 0.0]

    # Coordinate pattern refinement (first isotropic, then full 4D)
    kap_cur, ds_cur = best_p[0], best_p[3]
    step_k, step_d = 0.01, 0.01
    for _ in range(28):
        improved = False
        for dk, dd in ((step_k, 0.0), (-step_k, 0.0), (0.0, step_d), (0.0, -step_d)):
            kn = kap_cur + dk
            dn = max(0.0, ds_cur + dd)
            v = cmi_J_8x8(V8, kn, kn, 0.0, dn)
            if v < best:
                best = v
                kap_cur, ds_cur = kn, dn
                best_p = [kn, kn, 0.0, dn]
                improved = True
        if not improved:
            step_k *= 0.5
            step_d *= 0.5
            if step_k < 1e-7:
                break

    steps = [0.008, 0.008, 0.04, 0.005]
    for _ in range(20):
        improved = False
        for dim in range(4):
            for sgn in (1.0, -1.0):
                cand = best_p.copy()
                cand[dim] += sgn * steps[dim]
                if dim == 2:
                    cand[2] = float(np.clip(cand[2], -8.5, 8.5))
                if dim == 3:
                    cand[3] = max(0.0, cand[3])
                v = cmi_J_8x8(V8, cand[0], cand[1], cand[2], cand[3])
                if v < best:
                    best, best_p = v, cand
                    improved = True
        if not improved:
            steps = [s * 0.5 for s in steps]
            if max(steps) < 1e-7:
                break
    return best


def bisect_root(fn_le_eps, lo: float, hi: float, n_iter: int = 44) -> float:
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        if fn_le_eps(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


_IND_X_GRID = np.unique(np.concatenate([np.array([0.0]), np.geomspace(1e-5, 0.05, 20), np.linspace(0.05, 1.0, 77)]))


def min_q_free_x(eta: float, nbar: float, y: float, u: float, r: float = 0.5) -> float:
    def fn(xv: float) -> float:
        w = xv * (1.0 - eta)
        alp = 1.0 - u * (1.0 - xv) * (1.0 - eta)
        return cmi_quantum_8x8(circuit_3stage_8x8(eta, w, alp, nbar, r=r, y=y))

    vals = [fn(float(x)) for x in _IND_X_GRID]
    i = int(np.argmin(vals))
    best = vals[i]

    # Ternary search refinement on best bracket
    a = float(_IND_X_GRID[max(0, i - 1)])
    b = float(_IND_X_GRID[min(len(_IND_X_GRID) - 1, i + 1)])
    for _ in range(36):
        m1 = a + (b - a) / 3.0
        m2 = b - (b - a) / 3.0
        f1, f2 = fn(m1), fn(m2)
        if f1 < best:
            best = f1
        if f2 < best:
            best = f2
        if f1 < f2:
            b = m2
        else:
            a = m1
    return min(best, fn(0.5 * (a + b)))


def eta_empty_ind(nbar: float, r: float = 0.5, eps: float = 0.05) -> float:
    return bisect_root(lambda et: I0_symp(et, nbar, r=r) <= eps, 1e-12, 1.0 - 1e-12, n_iter=52)


def eta_free_q_ind(nbar: float, y: float, u: float, r: float = 0.5, eps: float = 0.05) -> float:
    e0 = eta_empty_ind(nbar, r=r, eps=eps)
    return bisect_root(lambda et: min_q_free_x(et, nbar, y, u, r=r) <= eps, e0 * 0.999, 1.0 - 1e-10, n_iter=42)


def yc_ind(nbar: float, u: float, r: float = 0.5, eps: float = 0.05) -> float:
    et_t = 1.01 * eta_empty_ind(nbar, r=r, eps=eps)
    lo, hi = 0.0, 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if min_q_free_x(et_t, nbar, mid, u, r=r) <= eps:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def eta_fixed_q_ind(nbar: float, y: float, k_pos: int, N_modes: int, r: float = 0.5, eps: float = 0.05) -> float:
    return bisect_root(
        lambda et: cmi_quantum_8x8(circuit_equal_loss_8x8(et, k_pos, N_modes, nbar, r=r, y=y)) <= eps,
        1e-9,
        1.0 - 1e-9,
        n_iter=44,
    )


def eta_fixed_J_ind(nbar: float, y: float, k_pos: int, N_modes: int, r: float = 0.5, eps: float = 0.05) -> float:
    return bisect_root(
        lambda et: opt_J_8x8(circuit_equal_loss_8x8(et, k_pos, N_modes, nbar, r=r, y=y)) <= eps,
        1e-9,
        1.0 - 1e-9,
        n_iter=38,
    )


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("CLEAN-ROOM INDEPENDENT AUDIT — BATCH AM (indep_am.py)")
    print("=" * 78)

    # 1. AM1 spot-check across nbar in {0.5, 1.0, 2.0}, u in {0, 0.25, 0.50, 0.75, 1.0}
    print("\n[AM1 Independent — 9-mode 18x18 symplectic circuit + |eig(i*Omega*V)|]")
    us = [0.0, 0.25, 0.50, 0.75, 1.0]
    for nb in (0.5, 1.0, 2.0):
        row = [eta_free_q_ind(nb, 1.0, u, r=0.5) for u in us]
        max_g = max(row[i] / row[4] - 1.0 for i in (1, 2, 3))
        print(f"  nbar={nb:3.1f}: " + ", ".join(f"u={u:.2f}:{v:.5f}" for u, v in zip(us, row)) + f" | peak=+{100*max_g:.2f}%")

    # 2. AM2 spot-check
    print("\n[AM2 Independent — y=0.30, y=0.50, and y_c(u) at nbar=1.0, r=0.5]")
    e30 = [eta_free_q_ind(1.0, 0.30, u, r=0.5) for u in us]
    e50 = [eta_free_q_ind(1.0, 0.50, u, r=0.5) for u in us]
    ycs = [yc_ind(1.0, u, r=0.5) for u in us]
    print("  eta*(y=0.30): " + ", ".join(f"{v:.6f}" for v in e30))
    print("  eta*(y=0.50): " + ", ".join(f"{v:.6f}" for v in e50))
    print("  y_c(u):       " + ", ".join(f"{v:.6f}" for v in ycs) + f" (ratio={ycs[0]/ycs[4]:.3f}x)")

    # 3. AM3 Independent (iso-theta + explicit 11-mode / 22x22 4-collision circuit!)
    print("\n[AM3 Independent — 18x18 iso-theta & explicit 11-mode 22x22 N=4 circuit]")
    eta_a = 0.15
    for th in (0.15, 0.25, 0.35):
        ft = th * (1.0 - eta_a)
        wA = eta_a * ft / (1.0 - ft)
        wC = ft / (eta_a + ft)
        wB = 0.5 * (wA + wC)
        alpB = 0.5 * (wB + math.sqrt(wB * wB + 4.0 * eta_a * wB / ft))
        dA = cmi_quantum_8x8(circuit_3stage_8x8(eta_a, wA, eta_a + wA, 1.0, r=0.5, y=0.5))
        dB = cmi_quantum_8x8(circuit_3stage_8x8(eta_a, wB, alpB, 1.0, r=0.5, y=0.5))
        dC = cmi_quantum_8x8(circuit_3stage_8x8(eta_a, wC, 1.0, 1.0, r=0.5, y=0.5))
        print(f"  theta={th:.2f}: dA={dA:.5f}, dB={dB:.5f}, dC={dC:.5f} (dC-dA=+{dC-dA:.5f})")

    eq_30_4 = [eta_fixed_q_ind(0.5, 0.30, k, 4, r=0.5) for k in range(1, 5)]
    eq_100_4 = [eta_fixed_q_ind(0.5, 1.00, k, 4, r=0.5) for k in range(1, 5)]
    print("  N=4 y=0.30 (22x22 circuit): " + ", ".join(f"k={k}:{eq_30_4[k-1]:.6f}" for k in range(1, 5)))
    print("  N=4 y=1.00 (22x22 circuit): " + ", ".join(f"k={k}:{eq_100_4[k-1]:.6f}" for k in range(1, 5)))

    # 4. AM4 Independent (explicit 22x22 circuit + 8x8 linear-map Schur Family-J)
    print("\n[AM4 Independent — explicit 22x22 N=4 circuit + 8x8 Family-J Schur complement]")
    ej_100_4 = [eta_fixed_J_ind(0.5, 1.00, k, 4, r=0.5) for k in range(1, 5)]
    print("  N=4 Family-J (22x22+8x8):   " + ", ".join(f"k={k}:{ej_100_4[k-1]:.6f}" for k in range(1, 5)))

    # 5. AM5 Independent
    print("\n[AM5 Independent — small-share log law & N-mode bath reversal at nbar=0.05]")
    w0, w1 = 1e-5, 1e-6
    for nb, rv, et in ((0.0, 0.5, 0.20), (0.5, 0.5, 0.20), (1.0, 0.5, 0.20), (1.0, 0.5, 0.45), (1.0, 1.0, 0.20)):
        a_ex = ((nb + 1.0) * (math.sinh(rv) ** 2) + nb * (math.cosh(rv) ** 2)) / math.log(2.0)
        i0 = I0_symp(et, nb, r=rv)
        d0 = cmi_quantum_8x8(circuit_3stage_8x8(et, w0, et + w0, nb, r=rv, y=1.0))
        d1 = cmi_quantum_8x8(circuit_3stage_8x8(et, w1, et + w1, nb, r=rv, y=1.0))
        ahat = (((i0 - d1) / w1) - ((i0 - d0) / w0)) / math.log(10.0)
        print(f"  ({nb:.1f},{rv:.1f},{et:.2f}): A_exact={a_ex:.6f}, A_hat={ahat:.6f}, rel_err={abs(ahat-a_ex)/a_ex:.3e}")

    e0_05 = eta_empty_ind(0.05, r=0.5)
    for N in (2, 8, 32, 64, 128, 256, 512, 1024, 2048):
        gq = eta_fixed_q_ind(0.05, 1.0, N, N, r=0.5) / e0_05 - 1.0
        gj = eta_fixed_J_ind(0.05, 1.0, N, N, r=0.5) / e0_05 - 1.0
        print(f"  N={N:4d}: G_q={gq:.6e}, G_J={gj:.6e}, G_q/G_J={gq/gj:.4f}")

    print(f"\nIndependent audit completed in {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
