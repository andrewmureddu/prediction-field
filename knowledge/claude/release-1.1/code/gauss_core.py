"""
Shared Gaussian machinery for addendum F. Same conventions and definitions as gaussian_records.py, loss_records.py and
mixed_records.py in release 1.0 (x = a + a†, p = −i(a − a†), vacuum covariance I, entropies in bits; mode 0 = Q,
mode 1 = S, then environment modes), but self-contained and with the stable (Cholesky) entropy routine throughout,
so it does not carry the double-precision roundoff noted under E1.
"""
import numpy as np
from scipy.linalg import expm


def f(nu):
    t = np.maximum((np.atleast_1d(np.asarray(nu, float)) - 1) / 2, 0.0)
    out = (1 + t) * np.log2(1 + t)
    nz = t > 0
    out[nz] -= t[nz] * np.log2(t[nz])
    return out


def f1(nu):
    return float(f(nu)[0])


def omega(n):
    return np.kron(np.eye(n), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def idx(modes):
    return [2 * m + q for m in modes for q in (0, 1)]


def S(V, modes):
    modes = list(modes)
    if len(modes) == 0: return 0.0
    W = V[np.ix_(idx(modes), idx(modes))]
    if len(modes) == 1:
        return f1(np.sqrt(max(W[0, 0] * W[1, 1] - W[0, 1] * W[1, 0], 1.0)))
    Lc = np.linalg.cholesky(W)
    K = Lc.T @ omega(len(modes)) @ Lc
    nu = np.sort(np.abs(np.linalg.eigvalsh(1j * K)))[::2]
    return float(f(nu).sum())


def I(V, A, B):
    return S(V, A) + S(V, B) - S(V, list(A) + list(B))


def CMI(V, A, B, C):
    A, B, C = list(A), list(B), list(C)
    return S(V, A + C) + S(V, B + C) - S(V, C) - S(V, A + B + C)


def tmsv(c):
    s = np.sqrt(c * c - 1)
    Z = np.diag([1.0, -1.0])
    return np.block([[c * np.eye(2), s * Z], [s * Z, c * np.eye(2)]])


def state(r, gs, nbar=0.0):
    """Q–S two-mode squeezed; environment modes thermal(nbar); QND records x_E += g x_S, p_S -= g p_E."""
    N = len(gs); n = 2 + N
    V = (2 * nbar + 1) * np.eye(2 * n)
    V[:4, :4] = tmsv(np.cosh(2 * r))
    M = np.eye(2 * n)
    for j, g in enumerate(gs):
        e = 2 + j
        M[2 * e, 2] += g
        M[3, 2 * e + 1] -= g
    return M @ V @ M.T


def rot(V, a, mode):
    """Rotate one mode so that its x quadrature becomes x cos a + p sin a."""
    R = np.eye(V.shape[0]); c, s = np.cos(a), np.sin(a)
    R[np.ix_(idx([mode]), idx([mode]))] = [[c, s], [-s, c]]
    return R @ V @ R.T


def condition(V, A, meas, kind, eta=0.0):
    """Covariance after reading modes `meas` (x, p or heterodyne): a Schur complement, embedded back into V."""
    ia = idx(A)
    im = {"x": [2 * m for m in meas], "p": [2 * m + 1 for m in meas], "het": idx(meas)}[kind]
    VA, C, VM = V[np.ix_(ia, ia)], V[np.ix_(ia, im)], V[np.ix_(im, im)]
    add = np.eye(len(im)) * (1.0 if kind == "het" else eta)
    out = V.copy()
    out[np.ix_(ia, ia)] = VA - C @ np.linalg.solve(VM + add, C.T)
    return out


def T_read(V, meas, kind="x"):
    if len(meas) == 0: return I(V, [0], [1])
    return I(condition(V, [0, 1], meas, kind), [0], [1])


def chi(V, mode, meas, kind):
    return S(V, [mode]) - S(condition(V, [mode], meas, kind), [mode])


# ---- loss (beam splitter) environment
def bs(n, i, j, tau):
    M = np.eye(2 * n)
    tau = min(max(tau, 0.0), 1.0)
    a, b = np.sqrt(tau), np.sqrt(1 - tau)
    ii, jj = idx([i]), idx([j])
    M[np.ix_(ii, ii)] = a * np.eye(2); M[np.ix_(jj, jj)] = a * np.eye(2)
    M[np.ix_(ii, jj)] = b * np.eye(2); M[np.ix_(jj, ii)] = -b * np.eye(2)
    return M


def loss_state(r, taus, nbar=0.0):
    V = state(r, [0.0] * len(taus), nbar)
    n = V.shape[0] // 2
    for j, t in enumerate(taus):
        M = bs(n, 1, 2 + j, t); V = M @ V @ M.T
    return V


def loss_coll(eta, wF, wFb, r, nbar=0.0):
    """Modes Q, S', F, Fbar: S keeps eta of its light, F gets wF, Fbar gets wFb (eta + wF + wFb = 1)."""
    V = state(r, [0.0, 0.0], nbar)
    t1 = 1 - wFb
    M = bs(4, 1, 3, t1); V = M @ V @ M.T
    t2 = eta / t1 if t1 > 0 else 1.0
    M = bs(4, 1, 2, t2); V = M @ V @ M.T
    return V


# ---- mixed collisions, H = (g/2)(x_S p_E − lam p_S x_E)
def gate(lam, g):
    A = np.zeros((4, 4))
    A[0, 2] = -lam * g; A[1, 3] = -g; A[2, 0] = g; A[3, 1] = lam * g
    return expm(A)


def mixed_state(r, N, lam, g):
    n = N + 2
    V = np.eye(2 * n)
    V[:4, :4] = tmsv(np.cosh(2 * r))
    M = gate(lam, g)
    for j in range(N):
        ii = idx([1, 2 + j])
        V[ii, :] = M @ V[ii, :]
        V[:, ii] = V[:, ii] @ M.T
    return V


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)
