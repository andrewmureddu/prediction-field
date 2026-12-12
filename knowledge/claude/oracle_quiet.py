"""
oracle_quiet.py -- Part XIII, Phase 0: the exact Bayes reader of a quiet world.

In the quiet rebuild (template_spread = 0) the records Di, Ri carry nothing
about h, so the only readable shadow is the flare.  The best possible reader
then needs, per event (Born vector pb at the event):

  q*(y | f, c) = sum_s P(s | f) * E_h[ softmax(ln pb + bias*z(h) + boost*s*e_low) ]_y

where s is the hidden spike, f = flag on the lowest-Born branch, z(h) is the
row z-score of four standard normals (R3's unreachable weight), and e_low is
the lowest-Born branch.  Flags on other branches are false flags and carry no
information.  E_h is done by Monte Carlo with common draws.

From q*, I, L and F are exact per event (two record values), then averaged
over events, with no forecaster in the loop.  This fixes the WORLD's class,
which the fitted forecasters of quiet_world.py only approximate (§57: "the
cumulant is the forecaster's, not the world's").
"""
import numpy as np
from controls import simulate, PARAMS, zscore_rows, B

DET, FR = 0.9, 0.002
MC = 4000


def oracle(eps, boost, seed=801, n=12000, spread=0.0, mc=MC):
    P = dict(PARAMS); P["template_spread"] = spread
    d = simulate("r3", seed, n=n, P=P)
    ids = np.where(d["ev"] >= 0)[0]
    pb = d["born"][ids, d["ev"][ids]]
    low = pb.argmin(1)
    rng = np.random.default_rng(seed + 7)
    z = zscore_rows(rng.normal(size=(mc, B)))                  # common draws of R3's weight
    lpb = np.log(pb)
    elow = (np.arange(B)[None, :] == low[:, None])
    # E_h softmax with and without the spike, chunked
    Q0 = np.zeros_like(pb); Q1 = np.zeros_like(pb)
    for a in range(0, len(pb), 500):
        sl = slice(a, a + 500)
        base = lpb[sl, None, :] + P["bias"] * z[None, :, :]
        for s, Q in [(0, Q0), (1, Q1)]:
            sc = base + boost * s * elow[sl, None, :]
            sc = sc - sc.max(-1, keepdims=True)
            p = np.exp(sc); p /= p.sum(-1, keepdims=True)
            Q[sl] = p.mean(1)
    # record law: f = 1 if the lowest-Born branch is flagged
    pf1_s1 = DET + (1 - DET) * FR
    pf1_s0 = FR
    PF1 = eps * pf1_s1 + (1 - eps) * pf1_s0
    post1 = eps * pf1_s1 / PF1                                  # P(spike | f = 1)
    post0 = eps * (1 - pf1_s1) / (1 - PF1)                      # P(spike | f = 0)
    q1 = post1 * Q1 + (1 - post1) * Q0
    q0 = post0 * Q1 + (1 - post0) * Q0
    PY = PF1 * q1 + (1 - PF1) * q0
    kl = lambda a, b: (a * np.log(a / b)).sum(-1)
    I = PF1 * kl(q1, PY) + (1 - PF1) * kl(q0, PY)
    ell1, ell0 = kl(PY, q1), kl(PY, q0)
    L = PF1 * ell1 + (1 - PF1) * ell0
    F = -np.log(PF1 * np.exp(-ell1) + (1 - PF1) * np.exp(-ell0))
    # midpoint third cumulant of lambda = ln q(y|f)/PY(y) under the Chernoff midpoint
    lam = np.stack([np.log(q0 / PY), np.log(q1 / PY)], 1)       # (n,2,B)
    wf = np.stack([np.full(len(pb), 1 - PF1), np.full(len(pb), PF1)], 1)
    wprod = wf[..., None] * PY[:, None, :] / len(pb)
    wt = wprod * np.exp(0.5 * lam); wt /= wt.sum()
    m = (wt * lam).sum(); k3 = (wt * (lam - m) ** 3).sum()
    return I.mean(), L.mean(), F.mean(), k3 / 6, low


if __name__ == "__main__":
    print("Exact Bayes reader of the quiet rebuild (spread 0, flare only); 12,000 trajectories,")
    print(f"h integrated by Monte Carlo ({MC} common draws).  Seeds 801 and 1801 shown to bound MC + sample noise.")
    print(f"{'eps':>5} {'boost':>5} {'seed':>5} {'I':>9} {'L':>9} {'F':>9} {'L/I':>7} {'F/I':>7} {'K3/6':>10}")
    for eps, boost in [(0.01, 3.5), (0.03, 3.5), (0.03, 2.5), (0.08, 3.5), (0.3, 2.5)]:
        for seed in [801, 1801]:
            I, L, F, k3, _ = oracle(eps, boost, seed=seed)
            print(f"{eps:5.2f} {boost:5.1f} {seed:5d} {I:9.5f} {L:9.5f} {F:9.5f} {L/I:7.3f} {F/I:7.3f} {k3:+10.5f}",
                  flush=True)
    print()
    print("Same reader with R3's hidden bias switched off (bias 0): the flare alone, no unreadable noise.")
    PARAMS_ = dict(PARAMS)
    for eps, boost in [(0.01, 3.5), (0.03, 3.5)]:
        PARAMS["bias"] = 0.0
        I, L, F, k3, _ = oracle(eps, boost)
        PARAMS["bias"] = PARAMS_["bias"]
        print(f"{eps:5.2f} {boost:5.1f} {801:5d} {I:9.5f} {L:9.5f} {F:9.5f} {L/I:7.3f} {F/I:7.3f} {k3:+10.5f}")
    print()
    print("P4 (registered): spread 0, eps 0.01-0.03, boost 3.5 -> L/I < 0.7 and F/I <= 0.6.  Kill: F/I >= 0.9.")
