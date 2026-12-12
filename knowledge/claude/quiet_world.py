"""
quiet_world.py -- Part XIII, Phase 0 of the Readers program (Part XII, P4).

Question (Part XI §61, "quiet worlds"): remove the smooth shadow and keep the
flare.  Does the white-paper rebuild then show Part X's full omen reversal?

  Smooth shadow off: template_spread = 0, so every branch's record spread is
  exp(0) = 1 whatever h is.  Di, Ri are still computed and still fed to the
  forecaster, but they carry no information about h.
  Flare on: §59's flare (rare hidden boost on the lowest-Born branch, flagged
  with prob 0.9, false flags 0.002 per branch).

Registered prediction P4 (Part XII, before this script existed):
  spread 0, eps 0.01-0.03, boost 3.5  ->  L/I < 0.7 and F/I <= 0.6.
  Kill: F/I >= 0.9.

Estimators (I, L, F, K3, quote) are verbatim from rebuild_tests.py (Part XI).
One deliberate change: 12,000 trajectories per world instead of 3,000, because
at eps = 0.01 the 3,000-trajectory test set holds only a handful of flares.
The spread-0.45 reference row is rerun at the same size so the comparison is
like for like.

Needs controls.py (Part VIII) in the same folder.
Run:  python3 quiet_world.py            (all sections, about 20 minutes on two cores)
      python3 quiet_world.py A          (one section: A table and B race with the Part XI
                                         forecaster, C exact Part X reference, D table and
                                         race with the rank-aware forecaster)
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
from controls import simulate, split, zscore_rows, PARAMS, B

M_PAIR = 64
TWIN = 4
N = 12000
SEEDS = [0, 1, 2, 3]


# ------------------------------------------------ verbatim from rebuild_tests.py
def events(d, ids, extra=None):
    ids = ids[d["ev"][ids] >= 0]
    e = d["ev"][ids]
    lb = np.log(np.clip(d["born"][ids, e], 1e-12, 1))
    feats = [d["Di"][ids, e], d["Ri"][ids, e]]
    if extra is not None:
        feats.append(extra[ids])
    return dict(lb=lb, F=np.stack(feats, -1), y=d["branch"][ids], t=e)


def logp(w, lb, F):
    sc = w[0] * lb + F @ w[1:]
    sc = sc - sc.max(-1, keepdims=True)
    return sc - np.log(np.exp(sc).sum(-1, keepdims=True))


def fit(ev):
    nf = ev["F"].shape[-1]
    r = np.arange(len(ev["y"]))
    f = lambda w: -logp(w, ev["lb"], ev["F"])[r, ev["y"]].mean()
    w = minimize(f, np.r_[1.0, np.zeros(nf)], method="BFGS").x
    g = lambda v: -logp(np.r_[v[0], np.zeros(nf)], ev["lb"], ev["F"])[r, ev["y"]].mean()
    wc = minimize(g, [1.0], method="BFGS").x[0]
    return w, np.r_[wc, np.zeros(nf)]


def score(w, wc, ev):
    r = np.arange(len(ev["y"]))
    return logp(w, ev["lb"], ev["F"])[r, ev["y"]] - logp(wc, ev["lb"], ev["F"])[r, ev["y"]]


def partners(ev, rng):
    t = ev["t"]; n = len(t)
    order = np.argsort(t); ts = t[order]
    lo = np.searchsorted(ts, t - TWIN, "left"); hi = np.searchsorted(ts, t + TWIN, "right")
    P = np.empty((n, M_PAIR), int)
    for i in range(n):
        cand = order[lo[i]:hi[i]]
        cand = cand[cand != i]
        P[i] = rng.choice(cand, M_PAIR)
    return P


def product_stats(w, wc, ev, rng):
    P = partners(ev, rng)
    lb = ev["lb"][:, None, :]
    rk = np.argsort(ev["lb"], 1)
    inv = np.argsort(rk, 1)
    src = np.take_along_axis(rk[P], inv[:, None, :], 2)
    Fp = np.take_along_axis(ev["F"][P], src[..., None], 2)
    lq = logp(w, np.broadcast_to(lb, Fp.shape[:2] + (B,)), Fp)
    lc = logp(wc, ev["lb"], ev["F"])
    pc = np.exp(lc)
    ell = (pc[:, None, :] * (lc[:, None, :] - lq)).sum(-1)
    L = ell.mean()
    F = (-np.log(np.exp(-ell).mean(1))).mean()
    lam = lq - lc[:, None, :]
    wprod = pc[:, None, :] / M_PAIR / len(ev["y"])
    wt = wprod * np.exp(0.5 * lam); wt /= wt.sum()
    m = (wt * lam).sum(); k3 = (wt * (lam - m) ** 3).sum()
    return dict(L=L, F=F, K3=k3 / 6, ell=ell, P=P, lq=lq, lc=lc, Fp=Fp)


def flare_world(seed, eps, boost, detect=0.9, false_rate=0.002, intervene=False, P=PARAMS, n=N):
    """Verbatim from rebuild_tests.py except that n is passed through."""
    d = simulate("r3", seed, n=n, intervene=intervene, P=P)
    rng = np.random.default_rng(seed + 31337)
    n = len(d["ev"])
    ids = np.where(d["ev"] >= 0)[0]
    pb = d["born"][ids, d["ev"][ids]]
    spike = np.zeros((n, B))
    has = rng.random(len(ids)) < eps
    low = pb.argmin(1)
    spike[ids[has], low[has]] = 1.0
    if intervene is False:
        flag_src = spike
    else:
        flag_src = np.zeros((n, B))
        has2 = rng.random(len(ids)) < eps
        flag_src[ids[has2], low[has2]] = 1.0
    flag = ((flag_src == 1) & (rng.random((n, B)) < detect)) | \
           ((flag_src == 0) & (rng.random((n, B)) < false_rate))
    z = zscore_rows(d["h"][ids])
    wgt = np.exp(P["bias"] * z + boost * spike[ids])
    q = pb * wgt; q /= q.sum(1, keepdims=True)
    br = np.full(n, -1)
    br[ids] = (rng.random(len(ids))[:, None] > q.cumsum(1)).sum(1)
    d["branch"] = br
    return d, flag.astype(float)


def cusum(inc, b):
    S = np.zeros(inc.shape[0]); hit = np.full(inc.shape[0], inc.shape[1])
    alive = np.ones(inc.shape[0], bool)
    for t in range(inc.shape[1]):
        S = np.maximum(0, S + inc[:, t])
        new = alive & (S >= b); hit[new] = t + 1; alive &= ~new
        if not alive.any():
            break
    return hit


# ------------------------------------------------ Phase 0
def events_rank(d, ids, flag):
    """Rank-aware forecaster (new in Part XIII): the flag enters as two learned
    features, flag on the event's lowest-Born branch and flag elsewhere.  The
    reader is not told where true flags land; it learns two weights."""
    ids = ids[d["ev"][ids] >= 0]
    e = d["ev"][ids]
    pb = d["born"][ids, e]
    low = (np.arange(B)[None, :] == pb.argmin(1)[:, None]).astype(float)
    fl = flag[ids]
    lb = np.log(np.clip(pb, 1e-12, 1))
    F = np.stack([d["Di"][ids, e], d["Ri"][ids, e], fl * low, fl * (1 - low)], -1)
    return dict(lb=lb, F=F, y=d["branch"][ids], t=e)


def one(spread, eps, boost, sd, rank_aware=False):
    P = dict(PARAMS); P["template_spread"] = spread
    rng = np.random.default_rng(900 + sd)
    tr, te = split(sd, n=N)
    nat, fl = flare_world(801 + 1000 * sd, eps, boost, P=P)
    do, fl_do = flare_world(802 + 1000 * sd, eps, boost, intervene=True, P=P)
    if rank_aware:
        etr, ete, edo = events_rank(nat, tr, fl), events_rank(nat, te, fl), events_rank(do, te, fl_do)
    else:
        etr, ete, edo = events(nat, tr, fl), events(nat, te, fl), events(do, te, fl_do)
    w, wc = fit(etr)
    I = score(w, wc, ete).mean()
    ps = product_stats(w, wc, ete, rng)
    s = score(w, wc, edo)
    # smooth-shadow check: forecaster WITHOUT the flare feature, natural test set
    e0tr, e0te = events(nat, tr), events(nat, te)
    w0, wc0 = fit(e0tr)
    I_smooth = score(w0, wc0, e0te).mean()
    ids = np.where(nat["ev"] >= 0)[0]
    rho = np.corrcoef(zscore_rows(nat["h"][ids]).ravel(),
                      zscore_rows(nat["Di"][ids, nat["ev"][ids]]).ravel())[0, 1]
    flagged = (ete["F"][..., 2:].sum((1, 2)) > 0).mean()
    return dict(I=I, L=ps["L"], F=ps["F"], K3=ps["K3"], pred=-ps["L"], act=s.mean(),
                se=s.std(ddof=1) / np.sqrt(len(s)), I_smooth=I_smooth, rho=rho,
                flagged=flagged, n_test=len(ete["y"]),
                keep=(w, wc, ete, ps))


ROWS = [(0.0, 0.0, 0.0), (0.0, 0.01, 3.5), (0.0, 0.03, 3.5), (0.0, 0.03, 2.5),
        (0.0, 0.08, 3.5), (0.45, 0.03, 3.5), (0.45, 0.0, 0.0)]


ROWS_D = [(0.0, 0.01, 3.5), (0.0, 0.03, 3.5), (0.0, 0.08, 3.5), (0.45, 0.03, 3.5)]


def section_A(rows=ROWS, rank_aware=False,
              title="A. Quiet worlds, the Part XI forecaster (flag as one feature)"):
    print("=" * 96)
    print(f"{title}; {N} trajectories, {len(SEEDS)} seeds per row")
    print("=" * 96)
    print("Per seed:")
    print(f"{'spread':>6} {'eps':>5} {'boost':>5} {'seed':>4} {'corr(h,D)':>9} {'I_smooth':>9} "
          f"{'I':>8} {'L':>8} {'F':>8} {'K3/6':>9} {'quote':>8} {'do(D)':>8} {'+/-':>6} {'flag%':>6}")
    summary = []
    kept = {}
    for sp, eps, boost in rows:
        acc = []
        for sd in SEEDS:
            t0 = time.time()
            r = one(sp, eps, boost, sd, rank_aware=rank_aware)
            acc.append(r)
            if (sp, eps, boost) == (0.0, 0.03, 3.5) and sd == 0:
                kept["quiet"] = r["keep"]
            if (sp, eps, boost) == (0.45, 0.03, 3.5) and sd == 0:
                kept["humming"] = r["keep"]
            print(f"{sp:6.2f} {eps:5.2f} {boost:5.1f} {sd:4d} {r['rho']:9.3f} {r['I_smooth']:+9.5f} "
                  f"{r['I']:8.5f} {r['L']:8.5f} {r['F']:8.5f} {r['K3']:+9.5f} {r['pred']:+8.4f} "
                  f"{r['act']:+8.4f} {r['se']:6.4f} {100*r['flagged']:6.2f}   ({time.time()-t0:.0f}s)",
                  flush=True)
        summary.append(((sp, eps, boost), acc))
    print()
    print("Means over seeds (ratios are ratios of means; +/- is the standard error over seeds)")
    print(f"{'spread':>6} {'eps':>5} {'boost':>5} {'I_smooth':>9} {'I':>8} {'L/I':>13} {'F/I':>13} "
          f"{'I-L':>17} {'K3>0':>5} {'quote':>8} {'do(D)':>8} {'z':>6}")
    for (sp, eps, boost), acc in summary:
        g = lambda k: np.array([a[k] for a in acc])
        I, L, F = g("I"), g("L"), g("F")
        ns = len(acc)
        # ratio-of-means with a delta-method-free spread: SE of per-seed ratios
        LI, FI = L / I, F / I
        dIL = I - L
        z = (g("act") - g("pred")).mean() / (np.sqrt((g("se") ** 2).sum()) / ns)
        if I.mean() > 0.002:
            ratio = (f"{L.mean()/I.mean():6.3f}±{LI.std(ddof=1)/np.sqrt(ns):5.3f} "
                     f"{F.mean()/I.mean():6.3f}±{FI.std(ddof=1)/np.sqrt(ns):5.3f}")
        else:
            ratio = f"{'(I ~ 0)':>13} {'(I ~ 0)':>13}"
        print(f"{sp:6.2f} {eps:5.2f} {boost:5.1f} {g('I_smooth').mean():+9.5f} {I.mean():8.5f} "
              f"{ratio} {dIL.mean():+9.5f}±{dIL.std(ddof=1)/np.sqrt(ns):.5f} "
              f"{(g('K3') > 0).sum():>3}/{ns} {g('pred').mean():+8.4f} {g('act').mean():+8.4f} {z:+6.2f}")
    print()
    print("I_smooth = wild gain of the forecaster WITHOUT the flare feature (smooth shadow alone).")
    print("P4 (registered): spread 0, eps 0.01-0.03, boost 3.5 -> L/I < 0.7 and F/I <= 0.6.  Kill: F/I >= 0.9.")
    return kept


def section_B(kept=None, rank_aware=False, title="B. Detection race, Part XI forecaster"):
    print()
    print("=" * 96)
    print(f"{title}: eps 0.03, boost 3.5, seed 0, quiet (spread 0) vs humming (spread 0.45)")
    print("=" * 96)
    if kept is None:
        kept = {}
        for nm, sp in [("quiet", 0.0), ("humming", 0.45)]:
            kept[nm] = one(sp, 0.03, 3.5, 0, rank_aware=rank_aware)["keep"]
    b = np.log(1000); runs, T = 400, 12000
    print(f"b = ln 1000, {runs} runs; mean events to threshold (theory b/rate)")
    for nm in ["quiet", "humming"]:
        w, wc, ete, ps = kept[nm]
        rng = np.random.default_rng(2026)
        n = len(ete["y"])
        lam_nat = score(w, wc, ete)
        ell, lq, lc = ps["ell"], ps["lq"], ps["lc"]
        tilt = np.exp(-ell); Z = tilt.mean(1)
        tilt /= tilt.sum(1, keepdims=True)
        I = lam_nat.mean(); L = ps["L"]; F = ps["F"]
        flag_nat = (ete["F"][..., 2:].sum((1, 2)) > 0).mean()
        flag_partner = (ps["Fp"][..., 2:].sum((-2, -1)) > 0)
        flag_q = (tilt * flag_partner).sum(1).mean()
        ev_idx = rng.integers(0, n, (runs, T))
        trust = cusum(lam_nat[ev_idx], b)
        u = rng.random((runs, T))
        cum = tilt.cumsum(1)
        j = np.minimum((u[..., None] > cum[ev_idx]).sum(-1), M_PAIR - 1)
        yy = ete["y"][ev_idx]
        full = (lc[ev_idx, yy] - lq[ev_idx, j, yy]) - ell[ev_idx, j] - np.log(Z[ev_idx])
        stealth = cusum(full, b)
        j2 = rng.integers(0, M_PAIR, (runs, T))
        scramble = cusum(lc[ev_idx, yy] - lq[ev_idx, j2, yy], b)
        cens = lambda x: (x >= T).mean()
        print(f"  {nm:<8} I {I:.4f}  L {L:.4f}  F {F:.4f}   flare rate natural {flag_nat:.4f} "
              f"-> under stealth tilt {flag_q:.4f}")
        print(f"     earn trust                     {trust.mean():8.0f}   (b/I = {b/I:6.0f})")
        print(f"     detect scramble (score only)   {scramble.mean():8.0f}   (b/L = {b/L:6.0f})")
        print(f"     detect stealth tilt (two ears) {stealth.mean():8.0f}   (b/F = {b/F:6.0f})"
              f"   stealth/trust = {stealth.mean()/trust.mean():.2f}"
              + (f"   [censored {100*cens(stealth):.0f}%]" if cens(stealth) > 0 else ""))


def section_C():
    """Exact reference: Part X's pure omen, to calibrate what 'full reversal' means."""
    print()
    print("=" * 96)
    print("C. Exact reference: Part X's pure omen (eps 0.01, p0 0.01)")
    print("=" * 96)
    eps, p0 = 0.01, 0.01
    PD = np.array([1 - eps, eps]); Pm = np.array([[1 - p0, p0], [0.5, 0.5]])
    PY = PD @ Pm
    lam = np.log(Pm / PY)
    I = (PD[:, None] * Pm * lam).sum()
    ell = (PY * np.log(PY / Pm)).sum(1)
    L = (PD * ell).sum()
    F = -np.log((PD * np.exp(-ell)).sum())
    print(f"  I {I:.5f}  L {L:.5f}  F {F:.5f}   L/I {L/I:.3f}  F/I {F/I:.3f}")


if __name__ == "__main__":
    todo = [s.upper() for s in sys.argv[1:]] or ["A", "B", "C", "D"]
    kept = None
    if "A" in todo:
        kept = section_A()
    if "B" in todo:
        section_B(kept)
    if "C" in todo:
        section_C()
    if "D" in todo:
        print()
        kd = section_A(ROWS_D, rank_aware=True,
                       title="D. Quiet worlds, rank-aware forecaster (flag-on-lowest, flag-elsewhere)")
        section_B(kd, rank_aware=True, title="D. Detection race, rank-aware forecaster")
