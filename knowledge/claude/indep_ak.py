"""
Independent audit script for Batch AK: imports NONE of akcore, akscore, gauss_core, aicore, or ajcore.
Uses:
  - explicit first-order Euler splitting R(omega dt) M(lam, sqrt(dt)) via full 2(N+2)x2(N+2)
    symplectic matrix multiplication (refined N -> 2N);
  - non-Hermitian eigenvalue route |eigvals(1j * Omega @ W)| for von Neumann entropies;
  - explicit discrete-slice Gaussian Schur-complement conditioning for R_[0, T/2] and R_odd.
Author: Gemini 4 Neon (Antigravity), 2026-12-14.
"""
import time
import numpy as np

R0 = 0.5


def ent_bits(nu):
    t = np.maximum(0.5 * (np.asarray(nu, float) - 1.0), 0.0)
    out = (1.0 + t) * np.log1p(t) / np.log(2.0)
    m = t > 0.0
    out[m] -= t[m] * np.log2(t[m])
    return float(out.sum())


def omega_mat(m):
    return np.kron(np.eye(m), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def S_eig(V, modes):
    if not modes:
        return 0.0
    ix = [2 * m + q for m in modes for q in (0, 1)]
    W = V[np.ix_(ix, ix)]
    ev = np.linalg.eigvals(1j * omega_mat(len(modes)) @ W)
    nu = np.sort(np.abs(ev.real))[::2]
    return ent_bits(nu)


def I_qs_eig(V):
    return S_eig(V, [0]) + S_eig(V, [1]) - S_eig(V, [0, 1])


def delta_eig(V, F):
    return S_eig(V, [0] + F) + S_eig(V, [1] + F) - S_eig(V, F) - S_eig(V, [0, 1] + F)


def init_qs(r=R0):
    c, s = np.cosh(2.0 * r), np.sinh(2.0 * r)
    return np.array([
        [c, 0, s, 0],
        [0, c, 0, -s],
        [s, 0, c, 0],
        [0, -s, 0, c],
    ], dtype=float)


def euler_chain_cov(T, N, omega=0.0, nbar=0.0, r=R0):
    """
    Independent global symplectic product S_tot = prod_j (R_j @ M_j) via Euler splitting
    (lam = 0 exact QND gate), returning V = S_tot V0 S_tot^T.
    """
    dt = float(T) / N
    g = np.sqrt(dt)
    v = 2.0 * nbar + 1.0
    Mtot = N + 2
    d = 2 * Mtot

    # Build total symplectic propagator S_tot (d x d)
    S = np.eye(d, dtype=float)
    th = omega * dt
    R2 = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]], dtype=float)
    M4 = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, -g],
        [g, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ], dtype=float)

    for j in range(N):
        m = j + 2
        ix = [2, 3, 2 * m, 2 * m + 1]
        S[ix, :] = M4 @ S[ix, :]
        if omega != 0.0:
            S[2:4, :] = R2 @ S[2:4, :]

    V0 = np.zeros((d, d), dtype=float)
    V0[:4, :4] = init_qs(r)
    for m in range(2, Mtot):
        V0[2 * m, 2 * m] = v
        V0[2 * m + 1, 2 * m + 1] = v
    V = S @ V0 @ S.T
    return 0.5 * (V + V.T)


def discrete_readout_euler(T, nsteps, omega=1.0, nbar=0.0, eta_d=1.0, t_start=0.0, t_end=None, r=R0):
    """Independent discrete-slice Euler + Gaussian Schur complement for homodyne alpha=0."""
    if t_end is None:
        t_end = T
    dt = float(T) / nsteps
    g = np.sqrt(dt)
    v = 2.0 * nbar + 1.0
    sig = (1.0 - eta_d) / eta_d if eta_d > 0.0 else np.inf
    th = omega * dt
    R4 = np.eye(4)
    R4[2:, 2:] = [[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]]
    M6 = np.eye(6)
    M6[3, 5] = -g
    M6[4, 2] = g

    V = init_qs(r)
    for k in range(nsteps):
        t_mid = (k + 0.5) * dt
        V6 = np.zeros((6, 6), dtype=float)
        V6[:4, :4] = V
        V6[4, 4] = v
        V6[5, 5] = v
        V6 = M6 @ V6 @ M6.T
        if (t_start <= t_mid <= t_end) and (eta_d > 0.0):
            A = V6[:4, :4]
            B = V6[:4, 4:5]
            C = V6[4, 4] + sig
            V = A - (B @ B.T) / C
        else:
            V = V6[:4, :4]
        V = R4 @ V @ R4.T
        V = 0.5 * (V + V.T)
    return I_qs_eig(V)


def main():
    t0 = time.time()
    print("=" * 72)
    print("INDEPENDENT AUDIT FOR BATCH AK (global S_tot Euler + |eig(i Omega V)|)")
    print("=" * 72)

    # 1. AK1: blinding peak at w = pi/8 and RWA at w = pi/2 (T = 4, nbar = 0)
    print("\n1. AK1 (T=4, nbar=0):")
    for label, w in [("0", 0.0), ("pi/8", np.pi / 8.0), ("pi/2", np.pi / 2.0)]:
        for N in (64, 128):
            V = euler_chain_cov(4.0, N, omega=w, nbar=0.0)
            env = list(range(2, N + 2))
            de = delta_eig(V, env[: N // 2])
            do = delta_eig(V, env[0::2])
            print(f"  w={label:>4s}, N={N:3d}: early={de:.6f}, odd={do:.6f}, odd/early={do/de:.5f}")

    # 2. AK2: multi-cycle contiguous vs interleaved at w = pi/2, nbar = 0, T = 8, 12
    print("\n2. AK2 (w=pi/2, nbar=0, N=128):")
    for T in (4.0, 8.0, 12.0):
        V = euler_chain_cov(T, 128, omega=np.pi / 2.0, nbar=0.0)
        env = list(range(2, 130))
        de = delta_eig(V, env[:64])
        do = delta_eig(V, env[0::2])
        print(f"  T={T:4.1f}: early={de:.6e}, odd={do:.6e}, odd/early={do/de:.5f}")

    # 3. AK3: vacuum holding vs reading at w = 1, nbar = 0, T = 1, 8, 12, 16
    print("\n3. AK3 (w=1, nbar=0):")
    for T in (1.0, 8.0, 12.0, 16.0):
        N = 128
        V = euler_chain_cov(T, N, omega=1.0, nbar=0.0)
        env = list(range(2, N + 2))
        dh = delta_eig(V, env[: N // 2])
        dr = discrete_readout_euler(T, 1600, omega=1.0, nbar=0.0, eta_d=1.0, t_start=0.0, t_end=0.5 * T)
        print(f"  T={T:4.1f}: hold={dh:.6e}, read_early={dr:.6e}, read/hold={dr/dh:.5f}")
    dr_l12 = discrete_readout_euler(12.0, 1600, omega=1.0, nbar=0.0, eta_d=1.0, t_start=6.0, t_end=12.0)
    print(f"  T=12.0 late-half readout R_[6,12] = {dr_l12:.6e}")

    # 4. AK4: thermal late vs early at nbar = 20
    print("\n4. AK4 (nbar=20, N=128):")
    for w_lbl, w, T in [("pi/2", np.pi / 2.0, 8.0), ("pi", np.pi, 2.0)]:
        V = euler_chain_cov(T, 128, omega=w, nbar=20.0)
        env = list(range(2, 130))
        Iu = I_qs_eig(V)
        de = delta_eig(V, env[:64])
        dl = delta_eig(V, env[64:])
        print(f"  w={w_lbl:>4s}, T={T:3.1f}: I_un={Iu:.6e}, early/Iu={de/Iu:.5f}, late/Iu={dl/Iu:.5f}, late/early={dl/de:.5f}")

    # 5. AK5: thermal hierarchy & rates at nbar = 1, w = pi/2, T = 8, 12
    print("\n5. AK5 (nbar=1, w=pi/2, N=128):")
    res5 = {}
    for T in (8.0, 12.0):
        V = euler_chain_cov(T, 128, omega=np.pi / 2.0, nbar=1.0)
        env = list(range(2, 130))
        Iu = I_qs_eig(V)
        de = delta_eig(V, env[:64])
        dm = delta_eig(V, env[32:96])
        dl = delta_eig(V, env[64:])
        do = delta_eig(V, env[0::2])
        dro = discrete_readout_euler(T, 1600, omega=np.pi / 2.0, nbar=1.0, eta_d=0.5, t_start=0.0, t_end=T)
        res5[T] = (do, dro)
        print(f"  T={T:4.1f}: Iu={Iu:.5e}, early={de:.5e}, mid={dm:.5e}, late={dl:.5e}, odd={do:.5e}, R_odd(0.5)={dro:.5e}")
    gh = -0.25 * np.log(res5[12.0][0] / res5[8.0][0])
    gr = -0.25 * np.log(res5[12.0][1] / res5[8.0][1])
    print(f"  Rates [8,12]: hold_odd={gh:.5f}, read_odd(0.5)={gr:.5f}")
    print(f"\nIndependent audit runtime: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
