"""
stealth_law.py -- Part X of the prediction field.

Part IX (mirror_law.py) showed that a forecaster trusting a shadow D of an
unreachable variable gains I(Y;D) per event in the wild and loses the lautum
information L(Y;D) when the shadow is scrambled.  It left two open problems:
is L >= I a theorem, and what does a gamer who wants to stay undetected do?

This script answers both.

  A  The detection-rate law.  A seizure with lab policy Q is detectable at
     rate J(Q) = KL(Q || P_D) + E_Q KL(P_Y || P_{Y|D}).  The stealthiest Q is
     a Gibbs tilt, Q* ~ P_D exp(-ell), with rate F = -ln E_{P_D} exp(-ell).
     Gaussian: F = (I + L)/2 exactly, Q* = N(0, 1 - r^2).
  B  L >= I is not a theorem.  Exact criterion: I - L = K'(0) + K'(1), K the
     CGF of the log-likelihood ratio under the product law; to leading order
     I - L = K'''(1/2)/6.  Exclusion shadows (left-skewed) have L > I;
     alarm shadows (rare values that RULE IN rare outcomes) can have L < I.
  C  Alarm shadows reverse Part IX's asymmetry: distrust is learned slower
     than trust (CUSUM simulations).
  D  Goodhart's haul.  A gamer who pushes the proxy while evading an honest
     scorekeeper: optimal push m* = r, detection rate I + L, total haul
     before the alarm = b (1 - r^2).
  E  Binary logistic world of Parts VIII-IX: F >= I in every case.

Run: python3 stealth_law.py            (all sections, about a minute)
     python3 stealth_law.py A B        (selected sections)
"""
import numpy as np
from numpy.polynomial.hermite_e import hermegauss

np.set_printoptions(precision=4, suppress=True)
X, W = hermegauss(120)
W = W / W.sum()


def sig(z):
    return 1.0 / (1.0 + np.exp(-z))


def kl_b(p, q):
    p = np.clip(p, 1e-15, 1 - 1e-15); q = np.clip(q, 1e-15, 1 - 1e-15)
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def gauss_IL(r):
    s2 = 1 - r * r
    I = -0.5 * np.log(s2)
    L = r * r / s2 + 0.5 * np.log(s2)
    return I, L


def cusum_delay(inc_fn, b, runs, rng, n=200_000):
    out = []
    for _ in range(runs):
        inc = inc_fn(n, rng)
        S = 0.0
        t_hit = n
        for t, x in enumerate(inc):
            S = max(0.0, S + x)
            if S >= b:
                t_hit = t + 1
                break
        out.append(t_hit)
    return np.array(out)


def cusum_fast(inc, b):
    """Vectorised CUSUM over rows of inc; returns first hitting index+1 (or n)."""
    m, n = inc.shape
    S = np.zeros(m); hit = np.full(m, n)
    alive = np.ones(m, bool)
    for t in range(n):
        S = np.maximum(0.0, S + inc[:, t])
        new = alive & (S >= b)
        hit[new] = t + 1
        alive &= ~new
        if not alive.any():
            break
    return hit


# ---------------------------------------------------------------- A
def section_A():
    print("=" * 76)
    print("A. Detection-rate law and the stealthiest seizure (Gaussian shadow)")
    print("=" * 76)
    print("J(Q) = KL(Q||P_D) + E_Q KL(P_Y||P_{Y|D});  Q* ~ P_D exp(-ell);  F = J(Q*)")
    print(f"{'r':>5} {'I':>8} {'L':>8} {'F (quad)':>9} {'(I+L)/2':>9} "
          f"{'score-only drift':>17} {'Q* sd':>7}")
    for r in [0.26, 0.44, 0.58, 0.8, 0.9]:
        I, L = gauss_IL(r)
        s2 = 1 - r * r
        ell = 0.5 * ((1 + r * r * X ** 2) / s2 - 1 + np.log(s2))
        F = -np.log((W * np.exp(-ell)).sum())
        score_only = 0.5 * (L - I + r * r)        # E_{Q*} ell
        print(f"{r:5.2f} {I:8.4f} {L:8.4f} {F:9.4f} {(I+L)/2:9.4f} "
              f"{score_only:17.4f} {np.sqrt(s2):7.3f}")
    print("Stealthiest gamer shrinks the proxy to sd sqrt(1-r^2): it keeps the proxy")
    print("centred and makes it as ordinary as the residual.  Rate F = (I+L)/2 >= I.")
    print()
    print("CUSUM against the stealth gamer (r = 0.58, b = ln 1000, 300 runs)")
    rng = np.random.default_rng(1)
    r = 0.58; s2 = 1 - r * r; I, L = gauss_IL(r); b = np.log(1000)

    def gen(n):
        y = rng.standard_normal((300, n)); d = np.sqrt(s2) * rng.standard_normal((300, n))
        return y, d

    y, d = gen(3000)
    # full LLR  ln [P_Y(y) Q(d) / P_YD(y,d)]
    lpY = -0.5 * y ** 2
    lQ = -0.5 * np.log(s2) - d ** 2 / (2 * s2)
    lPD = -0.5 * d ** 2
    lPYgD = -0.5 * np.log(s2) - (y - r * d) ** 2 / (2 * s2)
    full = lpY + lQ - lPD - lPYgD
    score = lpY - lPYgD                         # Part IX's alarm (score only)
    hf = cusum_fast(full, b); hs = cusum_fast(score, b)
    print(f"   full alarm (score + proxy marginal): mean delay {hf.mean():6.1f}  "
          f"b/F = {b/((I+L)/2):6.1f}")
    print(f"   score-only alarm (Part IX):          mean delay {hs.mean():6.1f}  "
          f"b/E_Q*ell = {b/(0.5*(L-I+r*r)):6.1f}")
    print(f"   trust earned at                                    b/I = {b/I:6.1f}")


# ---------------------------------------------------------------- B
def llr_cgf_stats(PD, PYgD):
    """For a discrete joint: I, L, F, and the exact and leading-order I-L."""
    PD = np.asarray(PD, float); P = np.asarray(PYgD, float)
    PY = PD @ P
    prod = PD[:, None] * PY[None, :]
    joint = PD[:, None] * P
    lam = np.log(joint / prod)
    I = (joint * lam).sum(); L = -(prod * lam).sum()
    ell = (PY * np.log(PY / P)).sum(1)
    F = -np.log((PD * np.exp(-ell)).sum())
    # tilted law at t = 1/2: prod * e^{lam/2}, normalised
    w = prod * np.exp(0.5 * lam); w /= w.sum()
    m = (w * lam).sum()
    k3 = (w * (lam - m) ** 3).sum()
    return I, L, F, k3 / 6


def section_B():
    print()
    print("=" * 76)
    print("B. Is L >= I a theorem?  No.  I - L = K'(0) + K'(1)  ~  K'''(1/2)/6")
    print("=" * 76)
    print("K(t) = ln E_{P_Y P_D} exp(t*lambda), lambda = ln P_YD/(P_Y P_D);  K(0)=K(1)=0,")
    print("I = K'(1), L = -K'(0).  K'''(1/2) = third cumulant of lambda under the")
    print("Chernoff midpoint law.  Negative skew (shadow rules outcomes OUT): L > I.")
    print("Positive skew (shadow rules rare outcomes IN): L < I.")
    print()
    print(f"{'case':<34} {'I':>8} {'L':>8} {'L/I':>6} {'I-L':>9} {'K3/6':>9}")
    cases = []
    for eps, p0 in [(0.01, 0.01), (0.01, 0.05), (0.05, 0.01), (0.05, 0.05), (0.2, 0.05), (0.2, 0.01)]:
        cases.append((f"alarm  eps={eps:<4} p0={p0:<4}", [1 - eps, eps], [[1 - p0, p0], [0.5, 0.5]]))
    for eps in [0.01, 0.05, 0.2]:
        cases.append((f"exclusion eps={eps:<4}", [1 - eps, eps], [[0.5, 0.5], [0.99, 0.01]]))
    for p in [0.1, 0.3]:
        cases.append((f"binary symmetric channel p={p}", [0.5, 0.5], [[1 - p, p], [p, 1 - p]]))
    for name, PD, P in cases:
        I, L, F, k3 = llr_cgf_stats(PD, P)
        print(f"{name:<34} {I:8.5f} {L:8.5f} {L/I:6.3f} {I-L:+9.5f} {k3:+9.5f}")
    print("Sign of K3/6 matches sign of I - L in every row; magnitude is leading order.")
    print()
    print("Gaussian (Y,D): lambda is quadratic; I - L = -r^4/2 - ... ; K3/6 by quadrature:")
    for r in [0.26, 0.58, 0.8]:
        I, L = gauss_IL(r)
        # grid quadrature over (y,d) ~ product N(0,1)^2
        Y = X[:, None]; D = X[None, :]; WW = W[:, None] * W[None, :]
        s2 = 1 - r * r
        lam = -0.5 * np.log(s2) - (Y - r * D) ** 2 / (2 * s2) + 0.5 * Y ** 2
        w = WW * np.exp(0.5 * lam); w /= w.sum()
        m = (w * lam).sum(); k3 = (w * (lam - m) ** 3).sum()
        print(f"   r={r:.2f}: I-L = {I-L:+.5f}   K3/6 = {k3/6:+.5f}")


# ---------------------------------------------------------------- C
def section_C():
    print()
    print("=" * 76)
    print("C. Alarm shadows reverse the asymmetry (eps = 0.01, p0 = 0.01)")
    print("=" * 76)
    eps, p0 = 0.01, 0.01
    PD = np.array([1 - eps, eps]); P = np.array([[1 - p0, p0], [0.5, 0.5]])
    PY = PD @ P
    I, L, F, _ = llr_cgf_stats(PD, P)
    ell = (PY * np.log(PY / P)).sum(1)
    Qs = PD * np.exp(-ell); Qs /= Qs.sum()
    print(f"I = {I:.5f}  L = {L:.5f}  F = {F:.5f}   L/I = {L/I:.3f}  F/I = {F/I:.3f}")
    print(f"Stealth policy Q*: alarm rings with prob {Qs[1]:.4f} (natural {eps})")
    J_sil = -np.log(1 - eps) + ell[0]
    print(f"Full silence (alarm never rings): J = {J_sil:.5f}  ({J_sil/I:.3f} x I)")
    print(f"Partial-scramble threshold f* = I/(I+L) = {I/(I+L):.3f}  (Part IX bound was <= 1/2)")
    print()
    b = np.log(1000)
    rng = np.random.default_rng(3)
    lnP = np.log(P); lnPY = np.log(PY); lnPD = np.log(PD); lnQ = np.log(Qs)
    runs, n = 400, 40_000

    def draw(Ddist, natural):
        d = (rng.random((runs, n)) < Ddist[1]).astype(int)
        if natural:
            y = (rng.random((runs, n)) < P[d, 1]).astype(int)
        else:
            y = (rng.random((runs, n)) < PY[1]).astype(int)
        return d, y

    # time to earn trust: CUSUM of +lambda under natural law (natural vs independence)
    d, y = draw(PD, True)
    trust = cusum_fast(lnP[d, y] - lnPY[y], b)
    # stealth seizure, full alarm
    d, y = draw(Qs, False)
    stealth = cusum_fast(lnPY[y] + lnQ[d] - lnP[d, y] - lnPD[d], b)
    # scramble (Q = P_D), Part IX alarm
    d, y = draw(PD, False)
    scramble = cusum_fast(lnPY[y] - lnP[d, y], b)
    print(f"b = ln 1000, {runs} runs each        mean events   theory")
    print(f"   earn trust (drift I)            {trust.mean():9.0f}   b/I = {b/I:7.0f}")
    print(f"   detect scramble (drift L)       {scramble.mean():9.0f}   b/L = {b/L:7.0f}")
    print(f"   detect stealth tilt (drift F)   {stealth.mean():9.0f}   b/F = {b/F:7.0f}")
    print("Omen-type shadows take longer to distrust than they took to trust.")
    print("(Delays include CUSUM overshoot; ordering is the point.)")


# ---------------------------------------------------------------- D
def section_D():
    print()
    print("=" * 76)
    print("D. Goodhart's haul: push the proxy, stay under the alarm (Gaussian)")
    print("=" * 76)
    print("Gamer draws D' ~ N(m, 1-r^2) (stealth shape, shifted).  Detection rate")
    print("   J(m) = (I+L)/2 + m^2 / (2(1-r^2))")
    print("Trusting side pays E[Y|D'] = r D' per event.  Haul = r m b / J(m),")
    print("maximised at m* = r, where J = I + L and haul* = b (1 - r^2).")
    print()
    b = np.log(1000)
    rng = np.random.default_rng(5)
    print(f"{'r':>5} {'m':>6} {'J(m)':>8} {'delay':>8} {'b/J':>8} {'haul (sim)':>11} "
          f"{'r m b/J':>9}")
    for r in [0.44, 0.8]:
        I, L = gauss_IL(r); s2 = 1 - r * r
        for m in [0.5 * r, r, 2 * r]:
            J = (I + L) / 2 + m * m / (2 * s2)
            runs, n = 300, int(8 * b / J) + 50
            y = rng.standard_normal((runs, n))
            d = m + np.sqrt(s2) * rng.standard_normal((runs, n))
            lpY = -0.5 * y ** 2
            lQ = -0.5 * np.log(s2) - (d - m) ** 2 / (2 * s2)
            lPD = -0.5 * d ** 2
            lPYgD = -0.5 * np.log(s2) - (y - r * d) ** 2 / (2 * s2)
            hit = cusum_fast(lpY + lQ - lPD - lPYgD, b)
            haul = np.array([(r * d[i, :hit[i]]).sum() for i in range(runs)]).mean()
            print(f"{r:5.2f} {m:6.3f} {J:8.4f} {hit.mean():8.1f} {b/J:8.1f} "
                  f"{haul:11.3f} {r*m*b/J:9.3f}")
        print(f"      bound b(1-r^2) = {b*(1-r*r):.3f}")
    print("Simulated hauls run above r m b/J by the CUSUM overshoot; the maximum")
    print("sits at m* = r.  A faithful proxy caps the haul near zero.")


# ---------------------------------------------------------------- E
def section_E():
    print()
    print("=" * 76)
    print("E. Binary logistic R3 world (Parts VIII-IX): F >= I throughout")
    print("=" * 76)
    print(f"{'kappa':>6} {'rho':>5} {'I':>9} {'L':>9} {'F':>9} {'F/I':>6} {'L/I':>6}")
    for kap in [1.2, 3.0, 8.0]:
        for rho in [0.26, 0.58, 0.8, 0.95]:
            s = np.sqrt(1 - rho ** 2)
            q = sig(kap * (rho * X[:, None] + s * X[None, :])) @ W
            pb = (W * q).sum()
            I = (W * kl_b(q, pb)).sum(); L = (W * kl_b(pb, q)).sum()
            F = -np.log((W * np.exp(-kl_b(pb, q))).sum())
            print(f"{kap:6.1f} {rho:5.2f} {I:9.5f} {L:9.5f} {F:9.5f} {F/I:6.3f} {L/I:6.3f}")
    print("Logistic selection sharpens symmetrically: an exclusion shadow.  The")
    print("white paper's world is in the safe class; Part IX's asymmetry holds there.")


# ---------------------------------------------------------------- F
def section_F():
    print()
    print("=" * 76)
    print("F. Survey: 20,000 random discrete joints (|D|,|Y| in 2..4, Dirichlet)")
    print("=" * 76)
    rng = np.random.default_rng(0)
    n = 20_000; agree = 0; LlessI = 0; FlessI = 0; F_only = 0; mism = []
    for _ in range(n):
        kd, ky = rng.integers(2, 5, 2)
        PD = rng.dirichlet(np.ones(kd) * rng.uniform(0.2, 3))
        P = rng.dirichlet(np.ones(ky) * rng.uniform(0.2, 3), size=kd)
        I, L, F, k3 = llr_cgf_stats(PD, P)
        ok = np.sign(I - L) == np.sign(k3)
        agree += ok; LlessI += L < I; FlessI += F < I; F_only += (F < I) and (L >= I)
        if not ok:
            mism.append(abs(I - L) / I)
    print(f"sign(I - L) = sign(K3):      {agree/n:.4f}")
    print(f"L < I (mirror asymmetry fails):  {LlessI/n:.4f}")
    print(f"F < I (stealth asymmetry fails): {FlessI/n:.4f}   of which L >= I: {F_only/n:.4f}")
    print(f"where the K3 sign misleads, median |I-L|/I = {np.median(mism):.4f}")


if __name__ == "__main__":
    import sys
    secs = {"A": section_A, "B": section_B, "C": section_C, "D": section_D, "E": section_E,
            "F": section_F}
    for k in (sys.argv[1:] or list("ABCDEF")):
        secs[k.upper()]()
