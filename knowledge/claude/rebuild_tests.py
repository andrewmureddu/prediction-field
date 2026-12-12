"""
rebuild_tests.py -- Part XI of the prediction field.

Takes Parts IX-X (mirror law, stealth law, omens) back to the white-paper
rebuild of Part VIII (controls.py).

  A  Quoted in advance.  From NATURAL data alone, estimate the wild gain I and
     the lautum information L of the fitted destination forecaster (L by
     pairing each event's outcome with time-matched records from other events).
     Theorem 6 predicts the do(D) score: -L under R3, +I under a reachable
     weight.  Then run do(D) and compare.
  B  Which class is the rebuild's shadow in?  I, L, stealth rate F and the
     midpoint third cumulant, all from natural data.
  D  Exact quadrature: curvature, scale and Born-skew shadows.  Which smooth
     worlds are omens?  (None tested.)
  C  A flare fragment.  A rare record that flags a hidden boost to the
     lowest-Born branch (an omen by construction).  Does it move the rebuild
     into the omen class, and does stealth seizure then outlast trust?

Requires controls.py (Part VIII) in the same folder.
Run: python3 rebuild_tests.py          (all, about 7 minutes)
     python3 rebuild_tests.py A        (one section)
"""
import sys
import numpy as np
from scipy.optimize import minimize
from controls import simulate, split, zscore_rows, PARAMS, B

M_PAIR = 64          # shuffled partners per event
TWIN = 4             # time window (steps) for matched partners


# ---------------------------------------------------------------- forecaster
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
    """per-event score ln q(y|d) - ln p_cal(y)"""
    r = np.arange(len(ev["y"]))
    return logp(w, ev["lb"], ev["F"])[r, ev["y"]] - logp(wc, ev["lb"], ev["F"])[r, ev["y"]]


def partners(ev, rng):
    """For each event, M_PAIR other events within TWIN steps (records only)."""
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
    """From natural data: lautum L, stealth F, the per-pair lambda for K3,
    and the per-pair ell for the stealth tilt."""
    P = partners(ev, rng)
    lb = ev["lb"][:, None, :]                       # event's own Born
    # Rank-aligned pairing: the partner's record for its Born-rank-k branch goes to
    # this event's Born-rank-k branch.  This draws records from P(d | c) when
    # records depend on Born only through rank (the flare), and is harmless when
    # they are exchangeable across branches and independent of Born (Di, Ri).
    rk = np.argsort(ev["lb"], 1)                    # branch index by Born rank
    inv = np.argsort(rk, 1)                         # rank of each branch
    src = np.take_along_axis(rk[P], inv[:, None, :], 2)   # partner branch for each own branch
    Fp = np.take_along_axis(ev["F"][P], src[..., None], 2)  # (n, M, B, nf)
    lq = logp(w, np.broadcast_to(lb, Fp.shape[:2] + (B,)), Fp)   # (n, M, B)
    lc = logp(wc, ev["lb"], ev["F"])                # (n, B) calibrated Born
    pc = np.exp(lc)
    ell = (pc[:, None, :] * (lc[:, None, :] - lq)).sum(-1)      # KL(P_Y || q(.|d')) (n,M)
    L = ell.mean()
    F = (-np.log(np.exp(-ell).mean(1))).mean()
    # lambda under the product law: y ~ p_cal, d' ~ partner
    lam = lq - lc[:, None, :]                       # (n,M,B)
    wprod = pc[:, None, :] / M_PAIR / len(ev["y"])
    wt = wprod * np.exp(0.5 * lam); wt /= wt.sum()
    m = (wt * lam).sum(); k3 = (wt * (lam - m) ** 3).sum()
    return dict(L=L, F=F, K3=k3 / 6, ell=ell, P=P, lq=lq, lc=lc, Fp=Fp)


# ---------------------------------------------------------------- A, B
def section_AB():
    print("=" * 78)
    print("A/B. Quoted in advance: predict the do(D) score from natural data alone")
    print("=" * 78)
    print("Prediction (Theorem 6): R3 -> lab score = -L_hat;  reachable -> lab score = +I_hat")
    print(f"{'world':<10} {'spread':>6} {'seed':>4} {'I_hat':>8} {'L_hat':>8} {'F_hat':>8} "
          f"{'K3/6':>9} {'pred':>8} {'do(D) actual':>12} {'+/-':>7}")
    rows = {}
    for world, wkey in [("r3", "r3"), ("candidate", "reach")]:
        for sp in [0.45, 0.9, 1.5]:
            P = dict(PARAMS); P["template_spread"] = sp
            for sd in (range(8) if world == "r3" else range(3)):
                rng = np.random.default_rng(400 + sd)
                tr, te = split(sd)
                nat = simulate(world, 701 + 1000 * sd, P=P)
                do = simulate(world, 702 + 1000 * sd, intervene=True, P=P)
                etr, ete, edo = events(nat, tr), events(nat, te), events(do, te)
                w, wc = fit(etr)
                I = score(w, wc, ete).mean()
                ps = product_stats(w, wc, ete, rng)
                pred = -ps["L"] if world == "r3" else I
                s = score(w, wc, edo)
                act, se = s.mean(), s.std(ddof=1) / np.sqrt(len(s))
                rows.setdefault((wkey, sp), []).append((I, ps["L"], ps["F"], ps["K3"], pred, act, se))
                print(f"{wkey:<10} {sp:6.2f} {sd:4d} {I:8.4f} {ps['L']:8.4f} {ps['F']:8.4f} "
                      f"{ps['K3']:+9.5f} {pred:+8.4f} {act:+12.4f} {se:7.4f}")
    print()
    print("Means over seeds (R3: 8, reachable: 3; nats per event)")
    print(f"{'world':<10} {'spread':>6} {'I_hat':>8} {'L_hat':>8} {'L/I':>6} {'F/I':>6} "
          f"{'predicted':>10} {'actual':>8} {'actual-pred':>12} {'z':>6}")
    for (wkey, sp), v in rows.items():
        v = np.array(v); m = v.mean(0)
        diff = v[:, 5] - v[:, 4]
        z = diff.mean() / (np.sqrt((v[:, 6] ** 2).sum()) / len(v))
        dIL = v[:, 0] - v[:, 1]
        print(f"{wkey:<10} {sp:6.2f} {m[0]:8.4f} {m[1]:8.4f} {m[1]/m[0]:6.3f} {m[2]/m[0]:6.3f} "
              f"{m[4]:+10.4f} {m[5]:+8.4f} {diff.mean():+12.4f} {z:+6.2f}"
              f"   I-L {dIL.mean():+.4f} +/- {dIL.std(ddof=1)/np.sqrt(len(v)):.4f}"
              f"   K3>0 in {(v[:, 3] > 0).sum()}/{len(v)}")
    print("Wrong-hypothesis check: under R3 the reachable prediction (+I) misses by ~I+L;")
    print("under the reachable weight the R3 prediction (-L) misses by the same swing.")


# ---------------------------------------------------------------- C
def flare_world(seed, eps, boost, detect=0.9, false_rate=0.002, intervene=False, P=PARAMS):
    """R3 world plus a flare: with prob eps per trajectory the lowest-Born branch at
    the event gets a hidden selection boost; a flare fragment flags it (prob detect),
    with false flags at false_rate per branch.  Destination is redrawn here (R3
    destinations depend only on Born-at-event and the hidden variables, so a
    post-hoc redraw is the same generator).  Under intervention Bob sets the flare
    flags from their natural marginal, independently of the hidden boost."""
    d = simulate("r3", seed, intervene=intervene, P=P)
    rng = np.random.default_rng(seed + 31337)
    n = len(d["ev"])
    ids = np.where(d["ev"] >= 0)[0]
    pb = d["born"][ids, d["ev"][ids]]
    spike = np.zeros((n, B))
    has = rng.random(len(ids)) < eps
    low = pb.argmin(1)
    spike[ids[has], low[has]] = 1.0
    # natural flag: records the spike; do(D): Bob draws flags from the marginal
    if intervene is False:
        flag_src = spike
    else:
        flag_src = np.zeros((n, B))
        has2 = rng.random(len(ids)) < eps
        # Bob's own spikes on the lowest-Born branch, independent of the hidden one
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


def section_C():
    print()
    print("=" * 78)
    print("C. A flare fragment: an omen in the rebuild")
    print("=" * 78)
    print("eps = P(flare) per trajectory; boost = hidden log-weight added to the")
    print("lowest-Born branch; the flare fragment flags it with prob 0.9.")
    print(f"{'eps':>5} {'boost':>5} {'I_hat':>8} {'L_hat':>8} {'F_hat':>8} {'L/I':>6} {'F/I':>6} "
          f"{'K3/6':>9} {'pred':>8} {'do(D)':>8} {'+/-':>6}")
    keep = None
    for eps, boost in [(0.0, 0.0), (0.03, 2.5), (0.03, 3.5), (0.08, 2.5), (0.3, 2.5)]:
        acc = []
        for sd in [0, 1, 2]:
            rng = np.random.default_rng(900 + sd)
            tr, te = split(sd)
            nat, fl = flare_world(801 + 1000 * sd, eps, boost)
            do, fl_do = flare_world(802 + 1000 * sd, eps, boost, intervene=True)
            etr, ete, edo = events(nat, tr, fl), events(nat, te, fl), events(do, te, fl_do)
            w, wc = fit(etr)
            I = score(w, wc, ete).mean()
            ps = product_stats(w, wc, ete, rng)
            s = score(w, wc, edo)
            acc.append((I, ps["L"], ps["F"], ps["K3"], -ps["L"], s.mean(), s.std(ddof=1) / np.sqrt(len(s))))
            if (eps, boost) == (0.03, 3.5) and sd == 0:
                keep = (w, wc, ete, ps)
        a = np.array(acc); m = a.mean(0)
        se = np.sqrt((a[:, 6] ** 2).sum()) / len(a)
        print(f"{eps:5.2f} {boost:5.1f} {m[0]:8.4f} {m[1]:8.4f} {m[2]:8.4f} {m[1]/m[0]:6.3f} "
              f"{m[2]/m[0]:6.3f} {m[3]:+9.5f} {m[4]:+8.4f} {m[5]:+8.4f} {se:6.4f}")
    print("(pred = -L_hat from natural data; do(D) = actual lab score; 3 seeds each)")

    # detection race on the eps=0.03, boost=3.5 world, seed 0, by resampling
    w, wc, ete, ps = keep
    rng = np.random.default_rng(2026)
    n = len(ete["y"]); r = np.arange(n)
    lam_nat = score(w, wc, ete)                         # natural increments (trust)
    ell, Pp, lq, lc = ps["ell"], ps["P"], ps["lq"], ps["lc"]
    tilt = np.exp(-ell); Z = tilt.mean(1)
    tilt /= tilt.sum(1, keepdims=True)
    I = lam_nat.mean(); L = ps["L"]; F = ps["F"]
    flagfrac_nat = (ete["F"][..., 2].sum(1) > 0).mean()
    # expected flag frequency under the stealth tilt
    flag_partner = (ps["Fp"][..., 2].sum(-1) > 0)
    flagfrac_q = (tilt * flag_partner).sum(1).mean()
    print()
    print(f"Detection race (eps 0.03, boost 3.5, seed 0): I {I:.4f}  L {L:.4f}  F {F:.4f}")
    print(f"   flare rate: natural {flagfrac_nat:.4f}, under the stealth tilt {flagfrac_q:.4f}")
    b = np.log(1000); runs, T = 400, 8000
    ev_idx = rng.integers(0, n, (runs, T))
    trust = cusum(lam_nat[ev_idx], b)
    # stealth seizure: event (c, y) natural; record drawn from the tilted partner pool
    u = rng.random((runs, T))
    cum = tilt.cumsum(1)
    j = (u[..., None] > cum[ev_idx]).sum(-1)
    j = np.minimum(j, M_PAIR - 1)
    yy = ete["y"][ev_idx]
    lqy = lq[ev_idx, j, yy]; lcy = lc[ev_idx, yy]
    full = (lcy - lqy) - ell[ev_idx, j] - np.log(Z[ev_idx])
    stealth = cusum(full, b)
    # uniform scramble with the score-only alarm (Part IX)
    j2 = rng.integers(0, M_PAIR, (runs, T))
    scramble = cusum(lc[ev_idx, yy] - lq[ev_idx, j2, yy], b)
    print(f"   b = ln 1000, {runs} runs        mean events   theory")
    print(f"   earn trust                      {trust.mean():9.0f}   b/I = {b/I:6.0f}")
    print(f"   detect scramble (score only)    {scramble.mean():9.0f}   b/L = {b/L:6.0f}")
    print(f"   detect stealth tilt (two ears)  {stealth.mean():9.0f}   b/F = {b/F:6.0f}")


# ---------------------------------------------------------------- D
def section_D():
    """Exact quadrature: which smooth worlds are omens?  Binary outcome,
    P(Y=1|h) = sigmoid(ell0 + kappa h), h ~ N(0,1), record d | h as given."""
    print()
    print("=" * 78)
    print("D. Exact worlds: does any smooth latent make an omen?")
    print("=" * 78)
    sg = lambda z: 1 / (1 + np.exp(-z))
    kl = lambda a, b: a * np.log(a / b) + (1 - a) * np.log((1 - a) / (1 - b))
    H = np.linspace(-6, 6, 601); Wh = np.exp(-H ** 2 / 2); Wh /= Wh.sum()

    def stats(pdh, d, kap=1.2, ell0=0.0):
        dd = d[1] - d[0]; p1h = sg(ell0 + kap * H)
        pd = (Wh[:, None] * pdh).sum(0) * dd; pj1 = (Wh[:, None] * p1h[:, None] * pdh).sum(0) * dd
        m = pd > 1e-14; w = pd[m] / pd[m].sum(); PY1 = pj1.sum() / pd.sum()
        q = np.clip(pj1[m] / pd[m], 1e-12, 1 - 1e-12)
        I = (w * kl(q, PY1)).sum(); ell = kl(PY1, q); L = (w * ell).sum()
        F = -np.log((w * np.exp(-ell)).sum())
        return I, L, F

    def location(g, rho, d):
        gh = g(H); mu = (Wh * gh).sum(); sd = np.sqrt((Wh * (gh - mu) ** 2).sum()); gh = (gh - mu) / sd
        tau = np.sqrt(1 / rho ** 2 - 1)
        return np.exp(-(d[None, :] - gh[:, None]) ** 2 / (2 * tau * tau)) / np.sqrt(2 * np.pi) / tau

    dl = np.linspace(-14, 14, 7000)
    print(f"{'world':<44}{'I':>9}{'L':>9}{'L/I':>7}{'F/I':>7}")
    rows = []
    for nm, g in [("linear h", lambda h: h), ("convex e^{0.9h}", lambda h: np.exp(0.9 * h)),
                  ("convex e^{1.5h}", lambda h: np.exp(1.5 * h)), ("concave tanh h", np.tanh)]:
        for rho in [0.44, 0.9]:
            rows.append((f"location {nm}, rho {rho}", location(g, rho, dl), dl, 1.2, 0.0))
    ds = np.linspace(0, 40, 8000)
    for a in [0.45, 1.5]:
        S = np.sqrt(np.exp(a * H)[:, None] ** 2 + 0.3 ** 2)
        rows.append((f"scale |e^({a}h) eps| + noise", 2 * np.exp(-ds[None, :] ** 2 / (2 * S ** 2)) /
                     (np.sqrt(2 * np.pi) * S), ds, 1.2, 0.0))
    for ell0 in [-3.0, -5.0]:
        rows.append((f"Born skew ell0={ell0}, kappa 3, rho 0.7", location(lambda h: h, 0.7, dl), dl, 3.0, ell0))
    for nm, pdh, d, kap, ell0 in rows:
        I, L, F = stats(pdh, d, kap, ell0)
        print(f"{nm:<44}{I:9.5f}{L:9.5f}{L/I:7.3f}{F/I:7.3f}")
    print("Every smooth Gaussian-latent world tested is exclusion-class (L > I, F > I).")


if __name__ == "__main__":
    secs = {"A": section_AB, "B": section_AB, "C": section_C, "D": section_D}
    todo = [s.upper() for s in sys.argv[1:]] or ["A", "C", "D"]
    done = set()
    for k in todo:
        f = secs[k]
        if f not in done:
            f(); done.add(f)
