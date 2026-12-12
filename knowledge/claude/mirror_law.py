"""
mirror_law.py -- Part IX of the prediction field.

The R3 lab signature in closed form.  A forecaster that learns the natural
conditional P(Y | D) from a shadow D of an unreachable selection variable h:
  * gains I(Y;D)   nats per event in the wild   (mutual information)
  * loses L(Y;D)   nats per event in the lab    (lautum information,
                                                 Palomar & Verdu 2008)
when the lab sets D from its natural marginal, independently of h.
Under a reachable weight it gains I in both.  Swing = I + L = Jeffreys
divergence between P_YD and P_Y x P_D.

Sections
  A  Gaussian closed form            I = -1/2 ln(1-r^2), I + L = r^2/(1-r^2)
  B  binary outcome, exact quadrature (R3 vs reachable)
  C  partial reachability: the forecaster-transfer test can read zero
     while a channel is open; the pinned test cannot
  D  Goodhart push: lab D drawn off the natural marginal
  E  finite-sample check: fitted conditional-logit forecaster, 4 branches,
     Dirichlet Born weights (the Part VIII setting, simplified)
  F  the score is the alarm: CUSUM detection of a seized proxy

Run: python3 mirror_law.py            (all sections, about 3 minutes; F is slow)
     python3 mirror_law.py A B C      (selected sections, seconds)
"""
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.optimize import minimize, brentq

np.set_printoptions(precision=4, suppress=True)
X, W = hermegauss(80)
W = W / W.sum()                     # E[f(Z)], Z ~ N(0,1)  ->  sum W f(X)


def sig(z):
    return 1.0 / (1.0 + np.exp(-z))


def kl_b(p, q):
    """KL(Bern(p) || Bern(q)) in nats."""
    p = np.clip(p, 1e-15, 1 - 1e-15); q = np.clip(q, 1e-15, 1 - 1e-15)
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def xent_gain(p_true, q, base):
    """E_{y~p_true}[ln q(y) - ln base(y)] for Bernoulli."""
    q = np.clip(q, 1e-15, 1 - 1e-15); base = np.clip(base, 1e-15, 1 - 1e-15)
    return p_true * np.log(q / base) + (1 - p_true) * np.log((1 - q) / (1 - base))


# ---------------------------------------------------------------- A
def section_A():
    print("=" * 74)
    print("A. Gaussian closed form (Y, D jointly Gaussian, correlation r)")
    print("=" * 74)
    print(f"{'r':>5} {'I (wild gain)':>14} {'L (lab loss)':>13} {'L/I':>7} "
          f"{'I+L':>8} {'r2/(1-r2)':>10} {'MC lab loss':>12}")
    rng = np.random.default_rng(0)
    for r in [0.1, 0.26, 0.44, 0.58, 0.7, 0.8, 0.9]:
        I = -0.5 * np.log(1 - r * r)
        L = r * r / (1 - r * r) + 0.5 * np.log(1 - r * r)
        # Monte Carlo: forecaster N(rD, 1-r^2) scored on independent (Y, D')
        n = 2_000_000
        y = rng.standard_normal(n); d = rng.standard_normal(n)
        s2 = 1 - r * r
        lq = -0.5 * np.log(2 * np.pi * s2) - (y - r * d) ** 2 / (2 * s2)
        lb = -0.5 * np.log(2 * np.pi) - y ** 2 / 2
        mc = -(lq - lb).mean()
        print(f"{r:5.2f} {I:14.4f} {L:13.4f} {L/I:7.3f} {I+L:8.4f} "
              f"{r*r/(1-r*r):10.4f} {mc:12.4f}")
    print("Small r: I = r^2/2 + r^4/4 + ..., L = r^2/2 + 3r^4/4 + ...;  L - I = r^4/2 + ...")
    print()
    print("Goodhart push, Gaussian: lab draws D' ~ N(mu, 1).  Closed form")
    print("  loss(mu) = L + (mu^2/2)(I + L)")
    print(f"{'r':>5} {'mu':>4} {'closed form':>12} {'MC':>9}")
    for r in [0.44, 0.8]:
        I = -0.5 * np.log(1 - r * r); L = r * r / (1 - r * r) + 0.5 * np.log(1 - r * r)
        for mu in [1.0, 2.0, 3.0]:
            n = 2_000_000
            y = rng.standard_normal(n); d = mu + rng.standard_normal(n)
            s2 = 1 - r * r
            lq = -0.5 * np.log(2 * np.pi * s2) - (y - r * d) ** 2 / (2 * s2)
            lb = -0.5 * np.log(2 * np.pi) - y ** 2 / 2
            print(f"{r:5.2f} {mu:4.1f} {L + mu*mu/2*(I+L):12.4f} {-(lq-lb).mean():9.4f}")


# ---------------------------------------------------------------- B, C
def binary_world(rho, kappa, alpha, ell0=0.0):
    """
    Two branches, Born logit ell0.  Hidden h ~ N(0,1); shadow D = rho h + sqrt(1-rho^2) e.
    Selection drive z = alpha*D + (1-alpha)*h:  alpha=0 is R3, alpha=1 reads the records.
    Returns natural gain, lab gain (D' ~ N(0,1) independent of h), pinned shift, I, L.
    """
    s = np.sqrt(1 - rho ** 2)
    D = X[:, None]                                   # outer: D nodes
    H_given_D = rho * D + s * X[None, :]             # inner: h | D
    P1 = sig(ell0 + kappa * (alpha * D + (1 - alpha) * H_given_D))
    q = P1 @ W                                       # natural conditional q(D)
    pbar = (q * W).sum()                             # natural marginal
    I = (W * kl_b(q, pbar)).sum()                    # natural gain vs calibrated Born
    # lab: h independent of D'
    Pl = sig(ell0 + kappa * (alpha * D + (1 - alpha) * X[None, :]))
    plab = Pl @ W
    pbar_lab = (plab * W).sum()
    lab_gain = (W * xent_gain(plab, q, pbar_lab)).sum()
    L = (W * kl_b(pbar, q)).sum()                    # lautum information
    def p_pin(d):
        return (sig(ell0 + kappa * (alpha * d + (1 - alpha) * X)) * W).sum()
    shift = p_pin(+2.0) - p_pin(-2.0)
    return I, lab_gain, shift, L, pbar


def section_B():
    print()
    print("=" * 74)
    print("B. Binary outcome, Born 1/2, weight ratio e^{1.2 drive}  (exact quadrature)")
    print("=" * 74)
    kappa = 1.2
    print(f"{'rho':>5} | {'R3: wild':>9} {'lab':>9} {'-lab/wild':>9} {'L (lautum)':>10} "
          f"{'pin shift':>9} | {'reach: wild':>11} {'lab':>8} {'pin shift':>9}")
    for rho in [0.26, 0.44, 0.58, 0.8, 0.95]:
        I3, g3, sh3, L3, _ = binary_world(rho, kappa, 0.0)
        Ir, gr, shr, _, _ = binary_world(rho, kappa, 1.0)
        print(f"{rho:5.2f} | {I3:9.5f} {g3:9.5f} {-g3/I3:9.3f} {L3:10.5f} {sh3:9.4f} | "
              f"{Ir:11.5f} {gr:8.5f} {shr:9.4f}")
    print("R3 lab gain equals -L to quadrature precision; reachable lab gain equals +I.")
    print()
    print("Strong selection (does L/I stay near 1?)")
    print(f"{'kappa':>6} {'rho':>5} {'I':>9} {'L':>9} {'L/I':>7}")
    for kappa in [0.5, 1.2, 3.0, 8.0]:
        for rho in [0.44, 0.9]:
            I3, g3, _, L3, _ = binary_world(rho, kappa, 0.0)
            print(f"{kappa:6.1f} {rho:5.2f} {I3:9.5f} {L3:9.5f} {L3/I3:7.3f}")
    print("Skewed Born weights (ell0 = ln 4, Born 0.8)")
    for rho in [0.44, 0.9]:
        I3, g3, _, L3, pb = binary_world(rho, 3.0, 0.0, ell0=np.log(4))
        print(f"   rho {rho:.2f}, kappa 3: I {I3:.5f}  L {L3:.5f}  L/I {L3/I3:.3f}  (pbar {pb:.3f})")


def section_C():
    print()
    print("=" * 74)
    print("C. Partial reachability: drive = alpha*D + (1-alpha)*h   (rho 0.58, kappa 1.2)")
    print("=" * 74)
    rho, kappa = 0.58, 1.2
    print(f"{'alpha':>6} {'wild gain':>10} {'lab gain':>10} {'pin shift':>10}")
    for a in [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0]:
        I, g, sh, _, _ = binary_world(rho, kappa, a)
        print(f"{a:6.2f} {I:10.5f} {g:10.5f} {sh:10.4f}")
    f = lambda a: binary_world(rho, kappa, a)[1]
    a_star = brentq(f, 0.0, 1.0)
    I, g, sh, _, _ = binary_world(rho, kappa, a_star)
    print(f"Blind spot: alpha* = {a_star:.4f}; lab gain {g:.1e}; wild gain {I:.5f}; "
          f"pinned shift {sh:.4f}")
    for rho2 in [0.26, 0.44, 0.8]:
        a2 = brentq(lambda a: binary_world(rho2, kappa, a)[1], 0.0, 1.0)
        print(f"   rho {rho2:.2f}: alpha* = {a2:.4f}, pinned shift there "
              f"{binary_world(rho2, kappa, a2)[2]:.4f}")
    print("At alpha* the transferred forecaster ties Born in the lab, yet pinning")
    print("the records moves outcome odds: a channel the transfer test cannot see.")


# ---------------------------------------------------------------- D
def section_D():
    print()
    print("=" * 74)
    print("D. Goodhart push: R3 world, the lab draws D' ~ N(mu, 1)   (kappa 1.2)")
    print("=" * 74)
    kappa = 1.2
    print(f"{'rho':>5} {'mu':>5} {'lab loss':>9} {'loss / L':>9}")
    for rho in [0.44, 0.8]:
        _, _, _, L, pbar = binary_world(rho, kappa, 0.0)
        s = np.sqrt(1 - rho ** 2)
        for mu in [0.0, 1.0, 2.0, 3.0]:
            Dp = mu + X
            q = (sig(kappa * (rho * Dp[:, None] + s * X[None, :])) @ W)
            loss = (W * kl_b(pbar, q)).sum()
            print(f"{rho:5.2f} {mu:5.1f} {loss:9.5f} {loss/L:9.2f}")
    print("Pushing the proxy off its natural range multiplies the lab loss: the")
    print("general law is E_{D'~Q} KL(P_Y || P_{Y|D=D'}); lautum is the case Q = P_D.")


# ---------------------------------------------------------------- E
def softmax_rows(z):
    z = z - z.max(1, keepdims=True); e = np.exp(z); return e / e.sum(1, keepdims=True)


def section_E():
    print()
    print("=" * 74)
    print("E. Finite sample: 4 branches, Dirichlet(1.5) Born, weight e^{1.0 h_i},")
    print("   shadow D_i = rho h_i + noise, fitted conditional logit (30k train / 30k test)")
    print("=" * 74)
    K, n = 4, 30_000
    print(f"{'rho':>5} {'wild gain':>10} {'lab gain':>10} {'loss/gain':>10} {'seeds':>6}")

    def simulate(rng, rho, lab):
        c = rng.dirichlet(1.5 * np.ones(K), size=n)
        h = rng.standard_normal((n, K))
        if lab:
            hD = rng.standard_normal((n, K))         # Bob's independent draw
        else:
            hD = h
        D = rho * hD + np.sqrt(1 - rho ** 2) * rng.standard_normal((n, K))
        p = softmax_rows(np.log(c) + 1.0 * h)
        y = (p.cumsum(1) > rng.random((n, 1))).argmax(1)
        return c, D, y

    def nll(theta, c, D, y, feats):
        z = theta[0] * np.log(c)
        if feats:
            z = z + theta[1] * D + theta[2] * D ** 2
        lp = z - np.log(np.exp(z - z.max(1, keepdims=True)).sum(1, keepdims=True)) - z.max(1, keepdims=True)
        return -lp[np.arange(len(y)), y].mean()

    for rho in [0.26, 0.44, 0.58, 0.8]:
        wild, lab = [], []
        for seed in range(4):
            rng = np.random.default_rng(100 + seed)
            ctr, Dtr, ytr = simulate(rng, rho, False)
            th_b = minimize(lambda t: nll([t[0]], ctr, Dtr, ytr, False), [1.0]).x
            th_f = minimize(lambda t: nll(t, ctr, Dtr, ytr, True), [1.0, 0.5, 0.0]).x
            for lab_flag, store in [(False, wild), (True, lab)]:
                c, D, y = simulate(rng, rho, lab_flag)
                b = nll([th_b[0]], c, D, y, False)
                f = nll(th_f, c, D, y, True)
                store.append(b - f)
        w, l = np.mean(wild), np.mean(lab)
        print(f"{rho:5.2f} {w:10.4f} {l:10.4f} {-l/w:10.3f} {4:6d}")
    print("Part VIII sweep for comparison (two seeds, % NLL): +2.9/-3.2, +6.3/-5.4, +9.9/-10.2")


# ---------------------------------------------------------------- F
def section_F():
    print()
    print("=" * 74)
    print("F. The score is the alarm: CUSUM on the forecaster's own running score")
    print("   R3 binary world, kappa 1.2; proxy seized (D' independent of h) at event 0")
    print("=" * 74)
    kappa = 1.2
    rng = np.random.default_rng(7)
    print(f"{'rho':>5} {'L':>8} {'b':>6} {'delay':>8} {'b/L':>7} {'false-alarm run':>16}")
    for rho in [0.44, 0.58, 0.8]:
        s = np.sqrt(1 - rho ** 2)
        _, _, _, L, pbar = binary_world(rho, kappa, 0.0)
        qf = lambda d: sig(kappa * (rho * d[:, None] + s * X[None, :])) @ W

        def increments(n, seized):
            h = rng.standard_normal(n)
            src = rng.standard_normal(n) if seized else h
            d = rho * src + s * rng.standard_normal(n)
            y = rng.random(n) < sig(kappa * h)
            q = qf(d)
            # log [P_Y P_D / P_YD] = ln pbar(y) - ln q(y|d)
            return np.where(y, np.log(pbar / q), np.log((1 - pbar) / (1 - q)))

        def cusum(inc, b):
            S = 0.0
            for t, x in enumerate(inc):
                S = max(0.0, S + x)
                if S >= b:
                    return t + 1
            return None

        for b in [np.log(100), np.log(1000)]:
            delays = [cusum(increments(20000, True), b) for _ in range(300)]
            fa = []
            for _ in range(40):
                r = cusum(increments(400000, False), b)
                fa.append(r if r is not None else 400000)
            print(f"{rho:5.2f} {L:8.4f} {b:6.2f} {np.mean(delays):8.1f} {b/L:7.1f} "
                  f"{np.median(fa):16.0f}")
    print("Delay ~ b/L (Wald, plus overshoot); false alarms ~ e^b events or more.")
    print("No extra measurement: the forecaster's score against calibrated Born is")
    print("the log-likelihood ratio between 'natural' and 'seized'.")


if __name__ == "__main__":
    import sys
    secs = {"A": section_A, "B": section_B, "C": section_C, "D": section_D,
            "E": section_E, "F": section_F}
    for k in (sys.argv[1:] or list("ABCDEF")):
        secs[k.upper()]()
