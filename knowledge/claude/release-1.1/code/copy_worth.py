"""
Addendum H: why a noisy S' makes copies worthless. The "S' only" model of addendum G §12.3.
Lines H0a–H5 of predictions_gauss_h.md (sha256 bbbcb71e72c60173..., frozen 2026-11-20 07:17 UTC).
python3 copy_worth.py   (needs gauss_core.py for check H0a only)

Model: Q–S two-mode squeezed (c = cosh 2r, s = sqrt(c^2 - 1)); S splits by vacuum beam splitters into S' (weight eta),
F (weight w = x(1 - eta)) and Fbar; then classical noise nu = 2 nbar (1 - eta) is added to S' only.
Every state here is phase-symmetric: the p-quadrature block is D X D with D = diag(-1 on Q, +1 elsewhere),
so the squared symplectic eigenvalues are the eigenvalues of X D X D.
Closed form: one- and two-mode entropies from trace and determinant; Q S' F has at most two non-trivial
eigenvalues (a pure-state marginal with one non-trivial eigenvalue, plus rank-one noise), so its entropy also
comes from trace and determinant, with the third eigenvalue equal to 1.
"""
import numpy as np
from scipy.optimize import minimize_scalar, brentq

EPS = 0.05


def g(nu):
    nu = max(nu, 1.0)
    t = (nu - 1) / 2
    return (1 + t) * np.log2(1 + t) - (t * np.log2(t) if t > 0 else 0.0)


def X_of(eta, x, r, nb, cov="bs"):
    """x-quadrature covariance of (Q, S', F)."""
    c = np.cosh(2 * r); s = np.sqrt(c * c - 1)
    w = x * (1 - eta); nu = 2 * nb * (1 - eta)
    sf = np.sqrt(eta * w) * ((c - 1) if cov == "bs" else c)
    return np.array([[c, np.sqrt(eta) * s, np.sqrt(w) * s],
                     [np.sqrt(eta) * s, 1 + eta * (c - 1) + nu, sf],
                     [np.sqrt(w) * s, sf, 1 + w * (c - 1)]])


def ent(X, modes, third_is_one=False):
    W = X[np.ix_(modes, modes)]
    D = np.diag([-1.0 if m == 0 else 1.0 for m in modes])
    K = W @ D @ W @ D
    if len(modes) == 1:
        return g(W[0, 0])
    t, d = np.trace(K), np.linalg.det(K)
    if len(modes) == 3:
        if not third_is_one: raise ValueError
        t -= 1.0
    disc = max(t * t - 4 * d, 0.0)
    l1, l2 = (t + np.sqrt(disc)) / 2, (t - np.sqrt(disc)) / 2
    return g(np.sqrt(max(l1, 1))) + g(np.sqrt(max(l2, 1)))


def delta(eta, x, r=0.5, nb=0.0, cov="bs"):
    X = X_of(eta, x, r, nb, cov)
    if x <= 0:
        return ent(X, [0]) + ent(X, [1]) - ent(X, [0, 1])
    return ent(X, [0, 2]) + ent(X, [1, 2]) - ent(X, [2]) - ent(X, [0, 1, 2], third_is_one=True)


def I0(eta, r, nb): return delta(eta, 0.0, r, nb)


def hr(t): print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


# ------------------------------------------------------------------ thresholds
XS = np.linspace(0, 1, 201)


def best(eta, r, nb, cov="bs"):
    fn = lambda x: delta(eta, x, r, nb, cov)
    vals = np.array([fn(x) for x in XS])
    i = int(np.argmin(vals))
    lo, hi = XS[max(i - 1, 0)], XS[min(i + 1, len(XS) - 1)]
    res = minimize_scalar(fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-12})
    return (res.fun, res.x) if res.fun < vals[i] else (vals[i], XS[i])


def eta_empty(r, nb):
    return brentq(lambda e: I0(e, r, nb) - EPS, 1e-6, 1 - 1e-9, xtol=1e-14)


def eta_any(r, nb):
    e0 = eta_empty(r, nb)
    # screened set {eta: min_x delta <= eps} is an interval from 0 (checked on a coarse grid below)
    a, b = e0, min(1 - 1e-9, e0 * 3)
    while best(b, r, nb)[0] <= EPS and b < 1 - 1e-6:
        a, b = b, min(1 - 1e-9, b + (1 - b) / 2)
    root = brentq(lambda e: best(e, r, nb)[0] - EPS, a, b, xtol=1e-13) if best(a, r, nb)[0] <= EPS < best(b, r, nb)[0] else a
    return e0, root, best(root, r, nb)[1]


if __name__ == "__main__":
    import sys
    sys.path.insert(0, ".")
    from gauss_core import loss_coll, CMI, idx

    # -------------------------------------------------------------- H0a
    hr("H0a closed form vs gauss_core (200 random points)")
    rng = np.random.default_rng(11)
    worst = 0.0
    for _ in range(200):
        r = rng.uniform(0.1, 1.5); eta = rng.uniform(0.01, 0.99); x = rng.uniform(0.01, 1); nb = rng.uniform(0, 3)
        V = loss_coll(eta, x * (1 - eta), (1 - x) * (1 - eta), r)
        V[np.ix_(idx([1]), idx([1]))] += 2 * nb * (1 - eta) * np.eye(2)
        worst = max(worst, abs(CMI(V, [0], [1], [2]) - delta(eta, x, r, nb)))
    print(f"  worst |closed form - gauss_core| = {worst:.2e} bits   H0a {'PASS' if worst < 1e-10 else 'FAIL'}")

    # -------------------------------------------------------------- H0b
    hr("H0b reproduce G §12.3 'S' only' column (r = 0.5)")
    G_REF = {0.0: (1.881, .50), 0.003: (1.635, .48), 0.01: (1.474, .46), 0.03: (1.321, .43), 0.1: (1.179, .36),
             0.2: (1.119, .31), 0.5: (1.066, .25), 1.0: (1.042, .21), 2.0: (1.028, .18)}
    ok = True
    for nb, (rr, sh) in G_REF.items():
        e0, ea, x = eta_any(0.5, nb)
        good = abs(round(ea / e0, 3) - rr) < 0.0015 and abs(x - sh) <= 0.02
        ok &= good
        print(f"  nbar {nb:6}: eta*_empty {e0:.5f}  eta*_any {ea:.5f}  ratio {ea / e0:.4f} (G: {rr})  share {x:.3f} (G: {sh})  {'ok' if good else 'MISMATCH'}")
    # interval check
    for nb in (0.0, 0.1, 2.0):
        es = np.linspace(0.002, 0.95, 120)
        okk = np.array([best(e, 0.5, nb)[0] <= EPS for e in es])
        print(f"  screened set is an interval from 0 at nbar {nb}: {bool(np.all(np.diff(okk.astype(int)) <= 0))}")
    print(f"  H0b {'PASS' if ok else 'FAIL'}")

    # -------------------------------------------------------------- gain curve
    G0 = None
    def gain(nb, r=0.5):
        e0, ea, x = eta_any(r, nb)
        return ea / e0 - 1, x, e0
    G0 = gain(0.0)[0]

    hr("H1 small-nbar onset: fit G(0) - G(nbar) = A nbar^p")
    nbs = np.array([1e-4, 3e-4, 1e-3, 3e-3, 1e-2])
    drops = []
    for nb in nbs:
        G, x, _ = gain(nb); drops.append(G0 - G)
        print(f"  nbar {nb:.0e}: G = {G:.5f}  drop {G0 - G:.5f}  share {x:.3f}")
    p, lnA = np.polyfit(np.log(nbs), np.log(drops), 1)
    loc = np.diff(np.log(drops)) / np.diff(np.log(nbs))
    print(f"  G(0) = {G0:.5f};  fitted p = {p:.3f}, A = {np.exp(lnA):.3f};  local slopes {np.round(loc, 3)}")
    h1 = "HOLDS" if 0.35 <= p <= 0.65 else ("KILLED" if (p >= 0.9 or p < 0.2) else "SNAPS")
    print(f"  H1: {h1}")

    hr("H2 large-nbar tail")
    big = [2, 5, 10, 20, 50, 100]
    Gs, shares_big = [], []
    for nb in big:
        G, x, e0 = gain(float(nb)); Gs.append(G); shares_big.append(x)
        print(f"  nbar {nb:4}: eta*_empty {e0:.5f}  G = {G:.3e}  share {x:.3f}")
    Gs = np.array(Gs)
    q = -(np.log(Gs[5]) - np.log(Gs[2])) / (np.log(100) - np.log(10))
    pos = bool(np.all(Gs > 1e-5))
    h2 = ("HOLDS" if 0.3 <= q <= 0.8 else "SNAPS") if pos else "KILLED"
    print(f"  all G > 1e-5: {pos};  log-slope q(10..100) = {q:.3f}   H2: {h2}")

    hr("H3 best share against nbar")
    grid = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 0.03, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]
    sh = [gain(float(nb))[1] for nb in grid]
    rises = [sh[i + 1] - sh[i] for i in range(len(sh) - 1)]
    print("  " + "  ".join(f"{nb}:{s:.3f}" for nb, s in zip(grid, sh)))
    mono = max(rises) <= 0.01
    h3 = ("HOLDS" if sh[-1] < 0.12 else "SNAPS") if mono else "KILLED"
    print(f"  largest rise {max(rises):+.4f};  share at nbar 100 = {sh[-1]:.3f}   H3: {h3}")

    hr("H4 collapse in kappa* = 2 nbar (1 - eta*_empty) / (eta*_empty (c - 1))")
    lg = np.logspace(-4, 2.5, 40)
    curves = {}
    for r in (0.25, 0.5, 1.0):
        c = np.cosh(2 * r)
        k, G = [], []
        for nb in lg:
            Gv, _, e0 = gain(nb, r)
            k.append(2 * nb * (1 - e0) / (e0 * (c - 1))); G.append(Gv)
        curves[r] = (np.array(k), np.array(G))
    kq = [0.1, 0.3, 1, 3, 10]
    worst = 0.0
    print("   kappa*   " + "  ".join(f"r={r:<6}" for r in curves))
    for kk in kq:
        vals = [np.exp(np.interp(np.log(kk), np.log(curves[r][0]), np.log(curves[r][1]))) for r in curves]
        spread = max(vals) / min(vals) - 1
        worst = max(worst, spread)
        print(f"   {kk:<6}   " + "  ".join(f"{v:.4f}  " for v in vals) + f"   spread {spread:.1%}")
    h4 = "HOLDS" if worst <= 0.15 else ("SNAPS" if worst <= 0.5 else "KILLED")
    print(f"  worst spread {worst:.1%}   H4: {h4}")
    print("  G(0) by r: " + ", ".join(f"r={r}: {curves[r][1][0]:.4f}" for r in curves))

    hr("H5 explaining-away without the shared vacuum (eta = 0.03, x = 0.5, r = 0.5)")
    def valid(eta, x, r, nb, cov):
        X = X_of(eta, x, r, nb, cov)
        D = np.diag([-1.0, 1, 1])
        P = D @ X @ D
        n = 3
        V = np.zeros((6, 6))
        for i in range(n):
            for j in range(n):
                V[2 * i, 2 * j] = X[i, j]; V[2 * i + 1, 2 * j + 1] = P[i, j]
        Om = np.kron(np.eye(n), np.array([[0, 1], [-1, 0]]))
        return np.linalg.eigvalsh(V + 1j * Om).min()
    mv = valid(0.03, 0.5, 0.5, 0.0, "indep")
    print(f"  min eigenvalue of V + i Omega (independent vacua, nbar 0): {mv:.4e}  -> {'valid quantum state' if mv > -1e-12 else 'NOT a quantum state'}")

    def J_cls(eta, x, r, nb, cov):
        """classical differential-entropy CMI, x quadrature and p quadrature (each a Gaussian vector)."""
        X = X_of(eta, x, r, nb, cov)
        D = np.diag([-1.0, 1, 1]); P = D @ X @ D
        out = 0.0
        for M in (X, P):
            ld = lambda m: np.log2(np.linalg.det(M[np.ix_(m, m)]))
            cmi = 0.5 * (ld([0, 2]) + ld([1, 2]) - ld([2]) - ld([0, 1, 2]))
            i0 = 0.5 * (ld([0]) + ld([1]) - ld([0, 1]))
            out += cmi - i0
        return out

    Jv0 = delta(0.03, 0.5, 0.5, 0.0) - I0(0.03, 0.5, 0.0)
    Jv5 = delta(0.03, 0.5, 0.5, 0.5) - I0(0.03, 0.5, 0.5)
    print(f"  J_S'only: nbar 0 {Jv0:+.5f} (G: -0.0367), nbar 0.5 {Jv5:+.5f} (G: -0.0005);  ratio {Jv5 / Jv0:.4f}")
    if mv > -1e-12:
        Ji0 = delta(0.03, 0.5, 0.5, 0.0, "indep") - I0(0.03, 0.5, 0.0)
        Ji5 = delta(0.03, 0.5, 0.5, 0.5, "indep") - I0(0.03, 0.5, 0.5)
        route = "quantum"
    else:
        Ji0 = J_cls(0.03, 0.5, 0.5, 0.0, "indep"); Ji5 = J_cls(0.03, 0.5, 0.5, 0.5, "indep")
        route = "classical fallback"
    ri, rv = Ji5 / Ji0, Jv5 / Jv0
    print(f"  J_indep ({route}): nbar 0 {Ji0:+.5f}, nbar 0.5 {Ji5:+.5f};  ratio {ri:.4f}")
    if ri > 0.5: h5 = "KILLED"
    elif rv > 0 and abs(ri / rv - 1) <= 0.3: h5 = "HOLDS"
    elif rv > 0 and 1 / 3 <= ri / rv <= 3: h5 = "SNAPS"
    else: h5 = "SNAPS (outside factor 3)"
    print(f"  ratio of ratios {ri / rv:.3f}   H5: {h5}")
    # also the classical analogue of the real (beam splitter) model, for reading
    print(f"  (reading) classical analogue of the beam-splitter model: J nbar 0 {J_cls(0.03, .5, .5, 0, 'bs'):+.5f}, nbar 0.5 {J_cls(0.03, .5, .5, .5, 'bs'):+.5f}")
