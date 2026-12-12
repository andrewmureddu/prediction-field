"""
Part XV, X3: the quantum Zeno commons.  n observers continuously measure sigma_z of one qubit (H = Omega/2 sigma_x,
Omega = 1).  Observer i reads only its own record; the others' measurements dephase its state unread.
Harvest (Part IV section 17): H_i = 2 g_i E[1 - <sigma_z>_i^2].
Registered predictions: predictions_xv.md (sha256 a3a45e11...).
python3 quantum_commons.py   (numba; about 20-30 minutes on two cores)
"""
import numpy as np, sys, time
from numba import njit, prange
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize_scalar, brentq

OMEGA = 1.0

@njit(parallel=True, cache=True)
def mean_gap(g, Gtot, T, burn, dt, ntraj, seed):
    """Time-and-ensemble average of 1 - z^2 for an observer of strength g when total strength is Gtot."""
    out = np.zeros(ntraj)
    th = OMEGA * dt
    c, s_ = np.cos(th), np.sin(th)
    deph = np.exp(-2.0 * (Gtot - g) * dt)
    sg = np.sqrt(g)
    nsteps = int(T / dt); nburn = int(burn / dt)
    for k in prange(ntraj):
        np.random.seed(seed * 100003 + k)
        x, y, z = 0.0, 0.0, 1.0
        acc = 0.0
        for t in range(nsteps):
            # own measurement: exact Gaussian Kraus update
            dY = 2.0 * sg * z * dt + np.sqrt(dt) * np.random.randn()
            lam = 4.0 * sg * dY          # log-likelihood ratio of the two sigma_z outcomes
            if lam > 50.0: lam = 50.0
            if lam < -50.0: lam = -50.0
            e = np.exp(lam)
            p = 0.5 * (1.0 + z)
            Z = p * e + (1.0 - p)
            z = (p * e - (1.0 - p)) / Z
            f = np.sqrt(e) / Z
            x *= f; y *= f
            # unread dephasing by the other observers
            x *= deph; y *= deph
            # Hamiltonian: rotation about x
            y, z = y * c - z * s_, y * s_ + z * c
            if t >= nburn:
                acc += 1.0 - z * z
        out[k] = acc / (nsteps - nburn)
    return out

def harvest(g, Gother, seed=0, quick=False):
    G = g + Gother
    dt = min(2e-3, 0.02 / max(G, 1.0))
    tau = max(1.0, 4.0 * G / OMEGA ** 2, 1.0 / max(g, 1e-3))     # slowest relaxation
    T = (100 if quick else 300) * tau
    v = mean_gap(g, G, T, 10 * tau, dt, 32, seed)
    return 2 * g * v.mean(), 2 * g * v.std(ddof=1) / np.sqrt(len(v))

SECT = sys.argv[1] if len(sys.argv) > 1 else "all"
t0 = time.time()

if SECT in ("all", "X30"):
    print("=" * 78)
    print("X3.0 reproduction of section 17 (n = 1)")
    print("=" * 78)
    for g in (0.2, 0.5, 0.7, 1.0, 1.4, 2.0, 5.0):
        h, e = harvest(g, 0.0, seed=1)
        print(f"  g = {g:4.1f}:  H = {h:.4f} +/- {e:.4f}   (section 17: 0.2:0.181 0.5:0.332 0.7:0.379 1:0.391 2:0.362 5:0.236)", flush=True)
    print(f"  [{time.time() - t0:.0f} s]")

if SECT in ("all", "X3"):
    print("\n" + "=" * 78)
    print("X3.1-2 harvest table h(g, G_other) and the commons")
    print("=" * 78)
    gs = np.logspace(-1, 1, 13)
    Go = np.concatenate([[0.0], np.logspace(-1, np.log10(20), 13)])
    Ht = np.zeros((len(gs), len(Go))); Et = np.zeros_like(Ht)
    for i, g in enumerate(gs):
        for j, G in enumerate(Go):
            Ht[i, j], Et[i, j] = harvest(g, G, seed=1000 + 31 * i + j)
        print(f"  row g = {g:6.3f} done  [{time.time() - t0:.0f} s]  max rel. s.e. {np.max(Et[i] / Ht[i]):.3f}", flush=True)
    np.savez("quantum_commons_table.npz", gs=gs, Go=Go, H=Ht, E=Et)
    # interpolate log H in (log g, log(Go + G0)) with G0 shift so Go = 0 is on the grid
    G0 = 0.05
    spl = RectBivariateSpline(np.log(gs), np.log(Go + G0), np.log(Ht), kx=3, ky=3, s=len(gs) * len(Go) * 4e-4)
    h = lambda g, Gm: float(np.exp(spl(np.log(g), np.log(Gm + G0))[0, 0]))
    lo, hi = gs[0], gs[-1]
    def br(Gm):
        r = minimize_scalar(lambda lg: -h(np.exp(lg), Gm), bounds=(np.log(lo), np.log(hi)), method="bounded")
        return np.exp(r.x)
    gstar1 = br(0.0)
    print(f"\n  n = 1 optimum from the table: g* = {gstar1:.3f}, H = {h(gstar1, 0):.4f}")
    for n in (2, 3):
        soc = minimize_scalar(lambda lG: -n * h(np.exp(lG) / n, (n - 1) * np.exp(lG) / n),
                              bounds=(np.log(n * lo), np.log(n * hi / 1.5)), method="bounded")
        Gs = np.exp(soc.x)
        f = lambda lg: np.log(br((n - 1) * np.exp(lg))) - lg
        grid = np.linspace(np.log(lo), np.log(hi / n), 60)
        vals = [f(x) for x in grid]
        roots = [brentq(f, grid[k], grid[k + 1]) for k in range(len(grid) - 1) if vals[k] > 0 >= vals[k + 1]]
        print(f"  n = {n}: social optimum G = {Gs:.3f} (per observer {Gs / n:.3f}, total harvest {-soc.fun:.4f})")
        print(f"         br(g) - g sign along grid: " + "".join("+" if v > 0 else "-" for v in vals))
        if roots:
            gN = np.exp(roots[0]); GN = n * gN
            print(f"         symmetric Nash g = {gN:.3f}, G = {GN:.3f}, total harvest {n * h(gN, (n - 1) * gN):.4f}"
                  f"   Theta = {GN / Gs:.3f}   (exponential commons: {n})")
        else:
            print("         no symmetric Nash point on the grid")
    print(f"  [{time.time() - t0:.0f} s]")
