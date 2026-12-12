"""
Independent check for Batch AI: imports NONE of aicore, aiscore, or gauss_core.
Uses full xpxp covariance matrices, expm gates, and |eigvals(1j * Omega @ V)| entropies.
Author: Gemini 4 Neon (Antigravity), 2026-12-12.
"""
import time
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar, brentq

R0 = 0.5
EPS = 0.05


def ent_g(nu):
    t = np.maximum(0.5 * (np.asarray(nu, float) - 1.0), 0.0)
    out = (1.0 + t) * np.log2(1.0 + t)
    m = t > 0.0
    out[m] -= t[m] * np.log2(t[m])
    return float(out.sum())


def symp_form(n):
    J = np.array([[0.0, 1.0], [-1.0, 0.0]])
    return np.kron(np.eye(n), J)


def S_xpxp(V, modes):
    if len(modes) == 0:
        return 0.0
    ix = [2 * m + q for m in modes for q in (0, 1)]
    W = V[np.ix_(ix, ix)]
    n = len(modes)
    ev = np.linalg.eigvals(1j * symp_form(n) @ W)
    nu = np.sort(np.abs(ev.real))[::2]
    return ent_g(nu)


def CMI_xpxp(V, F):
    return S_xpxp(V, [0] + F) + S_xpxp(V, [1] + F) - S_xpxp(V, F) - S_xpxp(V, [0, 1] + F)


def full_chain_xpxp(r, N, lam, g, nbar):
    n = N + 2
    v = 2.0 * nbar + 1.0
    V = v * np.eye(2 * n)
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    V[0:4, 0:4] = np.array([
        [c, 0, s, 0],
        [0, c, 0, -s],
        [s, 0, c, 0],
        [0, -s, 0, c],
    ])
    A = np.array([
        [0.0, 0.0, -lam * g, 0.0],
        [0.0, 0.0, 0.0, -g],
        [g, 0.0, 0.0, 0.0],
        [0.0, lam * g, 0.0, 0.0],
    ])
    M = expm(A)
    for j in range(N):
        ix = [2, 3, 2 * (2 + j), 2 * (2 + j) + 1]
        V[ix, :] = M @ V[ix, :]
        V[:, ix] = V[:, ix] @ M.T
    return V


def three_mode_xpxp(lam, G_tot, x, nbar, r=R0):
    """Independent 6x6 xpxp covariance built directly by applying two sequential effective collisions:
    Wait: in the squeezed basis, F_coll and Fbar_coll are two sequential beam splitters with weights wF and wFb!
    Build it via explicit local squeezing D_inv @ BS(F) @ BS(Fbar) @ D on a 4-mode state, then trace Fbar!"""
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    v = 2.0 * nbar + 1.0
    # 4 modes: 0=Q, 1=S, 2=F, 3=Fbar
    V = v * np.eye(8)
    V[0:4, 0:4] = np.array([
        [c, 0, s, 0],
        [0, c, 0, -s],
        [s, 0, c, 0],
        [0, -s, 0, c],
    ])
    if lam == 0.0:
        # Pure QND with 2 collective env modes of strengths G_F and G_Fb
        GF = x * G_tot
        GFb = (1.0 - x) * G_tot
        M = np.eye(8)
        M[4, 2] = np.sqrt(GF);  M[3, 5] = -np.sqrt(GF)
        M[6, 2] = np.sqrt(GFb); M[3, 7] = -np.sqrt(GFb)
        V = M @ V @ M.T
        return V[:6, :6]
    eta = float(np.exp(-lam * G_tot))
    wF = x * (1.0 - eta)
    wFb = (1.0 - x) * (1.0 - eta)
    # Local squeezing D: S by lam^(-1/4), F and Fbar by lam^(+1/4)
    q = lam ** 0.25
    D = np.diag([1.0, 1.0, 1.0 / q, q, q, 1.0 / q, q, 1.0 / q])
    V = D @ V @ D.T
    # Sequential beam splitters in tilde frame: first with Fbar (transmissivity t1 = 1 - wFb),
    # then with F (transmissivity t2 = eta / t1)
    def bs4(i, j, tau):
        B = np.eye(8)
        tau = min(max(tau, 0.0), 1.0)
        a, b = np.sqrt(tau), np.sqrt(1.0 - tau)
        for o in (0, 1):
            B[2 * i + o, 2 * i + o] = a;  B[2 * j + o, 2 * j + o] = a
            B[2 * i + o, 2 * j + o] = -b; B[2 * j + o, 2 * i + o] = b
        return B
    t1 = max(1.0 - wFb, 0.0)
    B1 = bs4(1, 3, t1)
    V = B1 @ V @ B1.T
    t2 = eta / t1 if t1 > 1e-15 else 1.0
    B2 = bs4(1, 2, t2)
    V = B2 @ V @ B2.T
    # Undo local squeezing D^{-1}
    Dinv = np.diag([1.0, 1.0, q, 1.0 / q, 1.0 / q, q, 1.0 / q, q])
    V = Dinv @ V @ Dinv.T
    return V[:6, :6]


def delta_indep(lam, G_tot, x, nbar):
    V = three_mode_xpxp(lam, G_tot, x, nbar)
    if x <= 0.0:
        return S_xpxp(V, [0]) + S_xpxp(V, [1]) - S_xpxp(V, [0, 1])
    return CMI_xpxp(V, [2])


def min_delta_indep(lam, G_tot, nbar):
    xs = np.unique(np.concatenate([np.linspace(0.0, 1.0, 61), [1e-4, 1e-3, 1e-2, 0.99, 0.999]]))
    vals = [delta_indep(lam, G_tot, float(x), nbar) for x in xs]
    i = int(np.argmin(vals))
    best_v, best_x = vals[i], float(xs[i])
    lo, hi = float(xs[max(i - 1, 0)]), float(xs[min(i + 1, len(xs) - 1)])
    if hi > lo:
        r = minimize_scalar(lambda z: delta_indep(lam, G_tot, float(z), nbar), bounds=(lo, hi), method="bounded", options={"xatol": 1e-9})
        if r.fun < best_v:
            best_v, best_x = float(r.fun), float(r.x)
    if vals[0] <= best_v:
        return float(vals[0]), 0.0
    return float(best_v), float(best_x)


def G_empty_indep(lam, nbar, eps=EPS):
    lo, hi = 0.0, 1.0 / lam
    while delta_indep(lam, hi, 0.0, nbar) > eps:
        lo, hi = hi, hi * 2.0
    return float(brentq(lambda g: delta_indep(lam, g, 0.0, nbar) - eps, lo, hi, xtol=1e-10))


def G_any_indep(lam, nbar, eps=EPS):
    hi = G_empty_indep(lam, nbar, eps=eps)
    m_hi, _ = min_delta_indep(lam, hi, nbar)
    if m_hi >= eps - 1e-11:
        return hi, 0.0, delta_indep(lam, hi, 0.0, nbar)
    lo = 0.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if min_delta_indep(lam, mid, nbar)[0] <= eps:
            hi = mid
        else:
            lo = mid
    G = 0.5 * (lo + hi)
    _, xs = min_delta_indep(lam, G, nbar)
    return float(G), float(xs), float(delta_indep(lam, G, 0.0, nbar))


def main():
    t0 = time.time()
    print("=" * 78)
    print("Independent audit (indep_ai.py): full xpxp expm + physical BS circuit")
    print("=" * 78)

    # 1. Verify full N=6 chain vs physical BS circuit at 2 thermal cases
    worst = 0.0
    for lam, nb in ((0.15, 0.5), (0.4, 2.0)):
        V6 = full_chain_xpxp(R0, 6, lam, 0.3, nb)
        th = 0.3 * np.sqrt(lam)
        w = np.array([(np.cos(th) ** 2) ** j * (np.sin(th) ** 2) for j in range(6)])
        eta = float((np.cos(th) ** 2) ** 6)
        G_tot = -np.log(eta) / lam
        for F in ([0, 2, 4], [1, 3, 5], [0, 1, 2, 3], [2, 5], [0, 1, 2, 3, 4, 5]):
            d_full = CMI_xpxp(V6, [2 + j for j in F])
            x = float(w[F].sum() / (1.0 - eta))
            d_bs = delta_indep(lam, G_tot, x, nb)
            worst = max(worst, abs(d_full - d_bs))
    print(f"  1. Full N=6 expm vs physical 4-mode BS circuit (10 thermal fragments): worst diff = {worst:.3e}")

    # 2. Direct full multi-mode chain verification at lam=0.5, nbar=0.5, g=0.3
    lam_t, nb_t, g_t = 0.5, 0.5, 0.3
    G_e = G_empty_indep(lam_t, nb_t)
    eta_e = np.exp(-lam_t * G_e)
    tau = np.cos(g_t * np.sqrt(lam_t)) ** 2
    N_pred = int(np.ceil(np.log(eta_e) / np.log(tau)))
    V_Nm1 = full_chain_xpxp(R0, N_pred - 1, lam_t, g_t, nb_t)
    V_N = full_chain_xpxp(R0, N_pred, lam_t, g_t, nb_t)
    Itr_Nm1 = S_xpxp(V_Nm1, [0]) + S_xpxp(V_Nm1, [1]) - S_xpxp(V_Nm1, [0, 1])
    Itr_N = S_xpxp(V_N, [0]) + S_xpxp(V_N, [1]) - S_xpxp(V_N, [0, 1])
    # Check several fragments on full N_pred chain (should all be >= Itr_N if in dead zone!)
    d_first = CMI_xpxp(V_N, list(range(2, 2 + N_pred // 2)))
    d_odd = CMI_xpxp(V_N, list(range(2, 2 + N_pred, 2)))
    print(f"  2. Direct full chain (lam=0.5, nbar=0.5, g=0.3): N_pred={N_pred}, "
          f"I_tr(N-1)={Itr_Nm1:.5f}, I_tr(N)={Itr_N:.5f}, delta(first half)={d_first:.5f}, delta(odd)={d_odd:.5f}")

    # 3. Recompute headline numbers: lambda_c(0.5), lambda_c(2.0), Lambda_c(50)
    for nb in (0.5, 2.0, 50.0):
        v = 2.0 * nb + 1.0
        lo, hi = 0.02 / v, 0.3 / v
        lc = brentq(lambda l: G_any_indep(l, nb)[2] - 0.5, lo, hi, xtol=1e-7)
        Gs, xs, it = G_any_indep(lc, nb)
        print(f"  3. nbar={nb:<4}: lambda_c = {lc:.6f}  lambda_c*v = {lc*v:.6f}  G_tot* = {Gs:.3f}  x* = {xs:.4f}")

    # 4. Recompute lambda_dead(0.5), lambda_dead(2.0), Lambda_0(50; 0.05), Lambda_0(50; 1e-4)
    for nb, eps in ((0.5, 0.05), (2.0, 0.05), (50.0, 0.05), (50.0, 1e-4)):
        v = 2.0 * nb + 1.0
        lo, hi = 0.1 / v, 1.3 / v
        # Ensure bracket
        def helps(l):
            ge = G_empty_indep(l, nb, eps=eps)
            m, _ = min_delta_indep(l, ge, nb)
            return (eps - m) > 1e-8
        while not helps(lo):
            lo *= 0.5
        while helps(hi):
            hi = min(hi * 1.5, 1.0)
            if hi == 1.0:
                break
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            if helps(mid):
                lo = mid
            else:
                hi = mid
        ld = 0.5 * (lo + hi)
        print(f"  4. nbar={nb:<4}, eps={eps:<6}: lambda_dead = {ld:.7f}   Lambda_0 = {ld*v:.6f}")

    # 5. Recompute lambda_inv
    lam_inv = brentq(lambda l: G_any_indep(l, 0.5)[0] - G_any_indep(l, 0.0)[0], 0.10, 0.70, xtol=1e-7)
    G_i, x_i, I_i = G_any_indep(lam_inv, 0.5)
    print(f"  5. Thermal inversion: lambda_inv = {lam_inv:.6f}   G_tot* = {G_i:.4f}   x*(0.5) = {x_i:.4f}")
    print(f"  Done in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
