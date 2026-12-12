"""
flare_rarity.py -- Part XIII, Phase 0 diagnostic.

Why might the quiet rebuild fall short of Part X's reversal?  Candidate: the
flare boosts the LOWEST-BORN branch, and with four branches that branch is not
very rare.  Part X's strongest omen ruled in an outcome of prior 0.01.

Ideal-reader toy, exact.  Per event, with p0 = Born weight of the lowest
branch at the event (taken from the simulator):
  D in {silent, ring}.  A hidden boost occurs w.p. eps; the flag rings w.p.
  0.9 given a boost, and falsely w.p. fr (any of the 4 branches; a false flag
  on the lowest branch is what matters, w.p. fr) otherwise.
  Y in {lowest branch, other}.  P(low | boost) = p0 e^b / (p0 e^b + 1 - p0),
  P(low | no boost) = p0.
I, L and F are computed per event (conditional on c = p0) and averaged, as the
rebuild estimators do.  The h-bias of R3 is ignored: in a quiet world it is
unreadable and only blurs p0.
"""
import numpy as np
from controls import simulate, PARAMS


def stats(p0, eps, b, det=0.9, fr=0.002):
    p0 = np.asarray(p0, float)[:, None]
    pb = p0 * np.exp(b) / (p0 * np.exp(b) + 1 - p0)
    # joint over (boost, D) then P(Y=low | D)
    pr_ring_boost = det
    pr_ring_none = fr
    PD_ring = eps * pr_ring_boost + (1 - eps) * pr_ring_none
    n = p0.shape[0]
    PD = np.c_[np.full(n, 1 - PD_ring), np.full(n, PD_ring)]                 # (n,2): silent, ring
    post_boost_ring = eps * pr_ring_boost / PD_ring
    post_boost_sil = eps * (1 - pr_ring_boost) / (1 - PD_ring)
    q_ring = post_boost_ring * pb + (1 - post_boost_ring) * p0
    q_sil = post_boost_sil * pb + (1 - post_boost_sil) * p0
    Q = np.concatenate([q_sil, q_ring], 1)                                   # P(Y=low | D)
    PY = (PD * Q).sum(1, keepdims=True)
    kl = lambda a, c: a * np.log(a / c) + (1 - a) * np.log((1 - a) / (1 - c))
    I = (PD * kl(Q, PY)).sum(1)
    ell = kl(PY, Q)
    L = (PD * ell).sum(1)
    F = -np.log((PD * np.exp(-ell)).sum(1))
    return I.mean(), L.mean(), F.mean()


if __name__ == "__main__":
    P = dict(PARAMS); P["template_spread"] = 0.0
    d = simulate("r3", 801, n=12000, P=P)
    ids = np.where(d["ev"] >= 0)[0]
    low = d["born"][ids, d["ev"][ids]].min(1)
    print(f"Lowest-Born weight at the event: mean {low.mean():.4f}, median {np.median(low):.4f}, "
          f"quartiles {np.quantile(low, .25):.4f} / {np.quantile(low, .75):.4f}")
    print()
    print("Ideal reader of the rebuild's flare (eps 0.03, boost 3.5), conditional on p0, averaged:")
    for eps, b in [(0.01, 3.5), (0.03, 3.5), (0.03, 2.5), (0.08, 3.5)]:
        I, L, F = stats(low, eps, b)
        print(f"  eps {eps:.2f} boost {b:.1f}:  I {I:.5f}  L {L:.5f}  F {F:.5f}   L/I {L/I:.3f}  F/I {F/I:.3f}")
    print()
    print("Same flare, but the ruled-in outcome forced rare (fixed p0), eps 0.03, boost 3.5:")
    for p0 in [0.3, 0.15, 0.1, 0.05, 0.02, 0.01, 0.005]:
        I, L, F = stats([p0], 0.03, 3.5)
        print(f"  p0 {p0:5.3f}:  I {I:.5f}  L {L:.5f}  F {F:.5f}   L/I {L/I:.3f}  F/I {F/I:.3f}")
    print()
    print("Same, without false flags (fr = 0):")
    for p0 in [0.15, 0.05, 0.01]:
        I, L, F = stats([p0], 0.03, 3.5, fr=0.0)
        print(f"  p0 {p0:5.3f}:  I {I:.5f}  L {L:.5f}  F {F:.5f}   L/I {L/I:.3f}  F/I {F/I:.3f}")
