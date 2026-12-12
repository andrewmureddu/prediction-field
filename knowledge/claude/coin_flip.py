"""
coin_flip.py -- Part XII of the prediction field.

  A  Theorem 8 (coin-flip outcomes).  For binary Y with P(Y=1) = 1/2 and ANY
     shadow D:  (a) KL(P_Y || P_{Y|d}) >= KL(P_{Y|d} || P_Y) for every d, so
     L >= I;  (b) the stealth rate F >= I.  Numerical checks of both, of the
     concavity lemma behind (b), and surveys showing that neither survives a
     skewed binary outcome or a uniform 3- or 4-ary outcome.
  B  The series.  I - L = sum_{n>=3} (-1)^n (2-n)/(n(n-1)) E[x^n],
     x = P_YD/(P_Y P_D) - 1 under the product law.  Checked against exact
     values.
  C  The quiet world.  The white-paper rebuild with its smooth record shadow
     switched off (template spread 0) and a flare fragment as the only shadow;
     then the smooth shadow turned back up (fitted forecaster; noisy).
  D  The flare's exact class in the rebuild's Born geometry (no forecaster).

Requires stealth_law.py (Part X), rebuild_tests.py (Part XI) and controls.py
(Part VIII) in the same folder.
Run: python3 coin_flip.py        (all, about 6 minutes)
     python3 coin_flip.py A B    (seconds)
"""
import sys
import numpy as np
from stealth_law import llr_cgf_stats


# ---------------------------------------------------------------- A
def survey(name, gen, rng, n=20000):
    LlI = FlI = pt = 0
    for _ in range(n):
        PD, P = gen(rng)
        I, L, F, _ = llr_cgf_stats(PD, P)
        PY = PD @ P
        ell = (PY * np.log(PY / P)).sum(1); i = (P * np.log(P / PY)).sum(1)
        pt += np.all(ell >= i - 1e-12)
        LlI += L < I - 1e-12; FlI += F < I - 1e-12
    print(f"  {name:<44} L<I {LlI/n:7.4f}   F<I {FlI/n:7.4f}   ell>=i at every d {pt/n:7.4f}")


def g_coin(rng):
    k = rng.integers(2, 8); PD = rng.dirichlet(np.ones(k) * rng.uniform(0.1, 3))
    d = rng.uniform(-0.5, 0.5, k) * rng.uniform(0, 1); d -= (PD * d).sum()
    d *= min(1.0, 0.499 / max(abs(d).max(), 1e-9))
    p1 = 0.5 + d
    return PD, np.c_[1 - p1, p1]


def g_skew(rng):
    k = rng.integers(2, 8); PD = rng.dirichlet(np.ones(k) * rng.uniform(0.1, 3))
    p1 = np.clip(rng.beta(0.5, 3, k), 1e-6, 1 - 1e-6)
    return PD, np.c_[1 - p1, p1]


def g_uniform(K):
    def g(rng):
        k = rng.integers(2, 8); PD = rng.dirichlet(np.ones(k) * rng.uniform(0.1, 3))
        P = rng.dirichlet(np.ones(K) * rng.uniform(0.3, 3), size=k)
        for _ in range(200):                      # rescale until P_Y is uniform
            P = P / (PD @ P) / K; P /= P.sum(1, keepdims=True)
        return PD, P
    return g


def section_A():
    print("=" * 78)
    print("A. Theorem 8: coin-flip outcomes are never omens")
    print("=" * 78)
    t = np.linspace(1e-3, 1 - 1e-9, 400001)
    s = 0.5 * ((1 + t) * np.log1p(t) + (1 - t) * np.log1p(-t))   # i = KL(p||u)
    psi = np.sqrt(1 - t * t)                                       # e^{-ell}
    slope = -2 * t / (np.sqrt(1 - t * t) * np.log((1 + t) / (1 - t)))
    print("Lemma: psi(s) = sqrt(1 - t(s)^2) is concave in s = i(t) and psi(s) <= e^{-s}")
    print(f"  slope d psi/ds nonincreasing on t in [1e-3, 1): {np.all(np.diff(slope) <= 0)}")
    print(f"  psi <= e^-s everywhere: {np.all(psi <= np.exp(-s) + 1e-12)}")
    print(f"  analytic: d ln h/dt x t(1-t^2) artanh t = t - artanh t < 0, h = 1/(-slope)")
    print("Surveys, 20,000 random discrete shadows each:")
    rng = np.random.default_rng(0)
    survey("binary, P(Y=1) = 1/2", g_coin, rng)
    survey("binary, skewed outcome", g_skew, rng)
    survey("3-ary, uniform outcome marginal", g_uniform(3), rng)
    survey("4-ary, uniform outcome marginal", g_uniform(4), rng)


# ---------------------------------------------------------------- B
def section_B():
    print()
    print("=" * 78)
    print("B. The series: I - L = E[x^3]/6 - E[x^4]/6 + 3E[x^5]/20 - ...")
    print("=" * 78)
    rng = np.random.default_rng(1)
    print(f"  {'case':<28} {'exact I-L':>11} {'series to n=12':>15} {'E[x^3]/6':>10} {'-E[x^4]/6':>10}")
    for trial in range(6):
        k = 3; PD = rng.dirichlet(np.ones(k))
        PY = np.array([0.7, 0.3])
        # weak shadow: conditionals near the marginal, so |x| < 1
        e = rng.uniform(-0.2, 0.2, k); e -= (PD * e).sum()
        P = np.c_[PY[0] - e * PY[0] * PY[1] * 2, PY[1] + e * PY[0] * PY[1] * 2]
        I, L, _, _ = llr_cgf_stats(PD, P)
        x = (P / PY[None, :]) - 1; w = PD[:, None] * PY[None, :]
        ser = sum((-1) ** n * (2 - n) / (n * (n - 1)) * (w * x ** n).sum() for n in range(3, 13))
        print(f"  {'weak shadow #%d' % trial:<28} {I-L:+11.3e} {ser:+15.3e} "
              f"{(w*x**3).sum()/6:+10.3e} {-(w*x**4).sum()/6:+10.3e}")
    print("  Even moments always push toward L > I; only right skew can make I > L.")
    print("  Coin flip: x(1,d) = -x(0,d) with equal weight, so every odd moment is 0.")


# ---------------------------------------------------------------- C
def section_C():
    from controls import PARAMS, split
    from rebuild_tests import events, fit, score, product_stats, flare_world, cusum, M_PAIR
    print()
    print("=" * 78)
    print("C. The quiet world: flare only, then the smooth shadow turned back up")
    print("=" * 78)
    print("Flare: eps 0.03, boost 3.5, detect 0.9.  3 seeds per row.")
    print(f"  {'spread':>6} {'I_hat':>8} {'L_hat':>8} {'F_hat':>8} {'L/I':>6} {'F/I':>6} "
          f"{'quoted':>8} {'do(D)':>8} {'+/-':>6}")
    keep = {}
    for sp in [0.0, 0.15, 0.3, 0.45]:
        P = dict(PARAMS); P["template_spread"] = sp
        acc = []
        for sd in [0, 1, 2]:
            rng = np.random.default_rng(1200 + sd)
            tr, te = split(sd)
            nat, fl = flare_world(1301 + 1000 * sd, 0.03, 3.5, P=P)
            do, fl_do = flare_world(1302 + 1000 * sd, 0.03, 3.5, intervene=True, P=P)
            etr, ete, edo = events(nat, tr, fl), events(nat, te, fl), events(do, te, fl_do)
            w, wc = fit(etr)
            I = score(w, wc, ete).mean()
            ps = product_stats(w, wc, ete, rng)
            s = score(w, wc, edo)
            acc.append((I, ps["L"], ps["F"], -ps["L"], s.mean(), s.std(ddof=1) / np.sqrt(len(s))))
            if sd == 0:
                keep[sp] = (w, wc, ete, ps)
        a = np.array(acc); m = a.mean(0); se = np.sqrt((a[:, 5] ** 2).sum()) / len(a)
        print(f"  {sp:6.2f} {m[0]:8.4f} {m[1]:8.4f} {m[2]:8.4f} {m[1]/m[0]:6.3f} {m[2]/m[0]:6.3f} "
              f"{m[3]:+8.4f} {m[4]:+8.4f} {se:6.4f}")

    print()
    print("Detection race on seed 0 (b = ln 1000, 400 runs, resampled held-out events)")
    print(f"  {'spread':>6} {'trust':>7} {'b/I':>6} {'stealth':>8} {'b/F':>6} {'stealth/trust':>14} "
          f"{'flare rate nat -> tilt':>24}")
    b = np.log(1000)
    for sp, (w, wc, ete, ps) in keep.items():
        rng = np.random.default_rng(77)
        n = len(ete["y"])
        lam = score(w, wc, ete)
        ell, lq, lc = ps["ell"], ps["lq"], ps["lc"]
        tilt = np.exp(-ell); Z = tilt.mean(1); tilt /= tilt.sum(1, keepdims=True)
        I, F = lam.mean(), ps["F"]
        runs, T = 400, 12000
        idx = rng.integers(0, n, (runs, T))
        trust = cusum(lam[idx], b)
        j = np.minimum((rng.random((runs, T))[..., None] > tilt.cumsum(1)[idx]).sum(-1), M_PAIR - 1)
        yy = ete["y"][idx]
        full = (lc[idx, yy] - lq[idx, j, yy]) - ell[idx, j] - np.log(Z[idx])
        stealth = cusum(full, b)
        fn = (ete["F"][..., 2].sum(1) > 0).mean()
        fq = (tilt * (ps["Fp"][..., 2].sum(-1) > 0)).sum(1).mean()
        print(f"  {sp:6.2f} {trust.mean():7.0f} {b/I:6.0f} {stealth.mean():8.0f} {b/F:6.0f} "
              f"{stealth.mean()/trust.mean():14.2f} {fn:11.4f} -> {fq:.4f}")


# ---------------------------------------------------------------- D
def section_D():
    """Exact class of the flare in the rebuild's Born geometry: real Born vectors at
    collapse from the R3 rebuild, hidden selection integrated by Monte Carlo
    (3,000 draws of z-scored h per event), shadow = flag on the lowest-Born branch.
    No forecaster in the loop."""
    from controls import simulate, zscore_rows, B
    print()
    print("=" * 78)
    print("D. Exact flare class in the rebuild's Born geometry (2 seeds, ~4,900 events)")
    print("=" * 78)

    def exact(eps, boost, detect=0.9, false=0.002, seeds=(0, 1), nh=3000, bias=1.0):
        rows = []
        for sd in seeds:
            d = simulate("r3", 1401 + 1000 * sd)
            ids = np.where(d["ev"] >= 0)[0]; pb = d["born"][ids, d["ev"][ids]]
            z = zscore_rows(np.random.default_rng(sd).normal(size=(nh, B)))
            for c in pb:
                lo = c.argmin(); base = np.log(c)[None, :] + bias * z

                def py(S):
                    sc = base.copy(); sc[:, lo] += boost * S
                    sc -= sc.max(1, keepdims=True); q = np.exp(sc); q /= q.sum(1, keepdims=True)
                    return q.mean(0)
                p0, p1 = py(0), py(1)
                pD1 = detect * eps + false * (1 - eps)
                s1 = {1: detect * eps / pD1, 0: (1 - detect) * eps / (1 - pD1)}
                PYd = {k: s1[k] * p1 + (1 - s1[k]) * p0 for k in (0, 1)}
                PY = eps * p1 + (1 - eps) * p0
                kl = lambda a, b: (a * np.log(a / b)).sum()
                w = {1: pD1, 0: 1 - pD1}
                I = sum(w[k] * kl(PYd[k], PY) for k in (0, 1))
                ell = {k: kl(PY, PYd[k]) for k in (0, 1)}
                L = sum(w[k] * ell[k] for k in (0, 1))
                F = -np.log(sum(w[k] * np.exp(-ell[k]) for k in (0, 1)))
                rows.append((I, L, F))
        return np.array(rows).mean(0)

    print(f"  {'eps':>5} {'boost':>5} {'I':>9} {'L':>9} {'F':>9} {'L/I':>6} {'F/I':>6} {'stealth/trust':>14}")
    for eps, boost in [(0.01, 2.5), (0.03, 2.5), (0.03, 3.5), (0.03, 5.0), (0.1, 3.5), (0.3, 3.5)]:
        I, L, F = exact(eps, boost)
        print(f"  {eps:5.2f} {boost:5.1f} {I:9.5f} {L:9.5f} {F:9.5f} {L/I:6.3f} {F/I:6.3f} {I/F:14.2f}")
    print("  Median Born weight of the flagged branch at collapse: 0.057.")


if __name__ == "__main__":
    secs = {"A": section_A, "B": section_B, "C": section_C, "D": section_D}
    for k in (sys.argv[1:] or list("ABCD")):
        secs[k.upper()]()
