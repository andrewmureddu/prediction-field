"""
Prediction field, Part VII follow-up: the white paper's controls, run.

Rebuilds the October white paper's two-world exhibit from its Appendix A, fills
the parameters the paper leaves unspecified (listed in PARAMS below), and runs
the three controls of section 38:

  1. history permutation   -- reassign (time, branch) events across histories
  2. matched hazard        -- a world whose time-dependent marginal hazard equals
                              the candidate's but ignores access; plus a flexible
                              clock baseline for the candidate itself
  3. do(D)                 -- an intervention on access (Bob re-sets which branch
                              records spread), for the paper's reachable weight
                              and for the R3 restatement (weight on an
                              unreachable variable h that only correlates with D)

Advance predictions (prediction-field.md, section 38):
  permutation kills the gain; matched hazard shrinks the timing gain;
  do(D) kills the destination gain under R3 (and, for a reachable weight, the
  gain survives the intervention -- which is Theorem 5's channel).
"""
import sys
import numpy as np
from scipy.optimize import minimize
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score, log_loss

# ---------------------------------------------------------------- parameters
# Stated in Appendix A
B, NF = 4, 8                       # branches, fragments
DT, T = 0.025, 5.0
NSTEP = int(round(T / DT))         # 200
NTRAJ = 3000
LAMBDA_CONTROL = 0.34
HORIZON = 0.25                     # timing target: event within next 0.25
HSTEPS = int(round(HORIZON / DT))  # 10
TRAIN_FRAC = 0.70
RED_THRESH = 0.55
# NOT stated in the paper: our choices (calibrated to its reported numbers)
PARAMS = dict(
    dirichlet_alpha=1.5,           # initial |c|^2 ~ Dirichlet(alpha)
    template_spread=0.45,          # branch spread sigma_i = exp(spread * h_i)
    template_jitter=0.30,          # per-fragment Gaussian template perturbation
    rate_logmean=np.log(0.55),     # recording rate k_f ~ lognormal
    rate_logsd=0.6,
    mod_depth=0.5,                 # sinusoidal modulation of recording rate
    thresh_mean=0.80, thresh_sd=0.06, thresh_lo=0.62, thresh_hi=0.95,
    hazard_max=1.0,                # logistic hazard ceiling
    hazard_slope=10.0,             # logistic slope
    growth_coef=0.3,               # weight on positive d(Dmean)/dt
    hazard_clip=2.5,
    hazard_floor=0.22,             # lower clip of the candidate hazard
    bias=1.0,                      # destination: weight = exp(bias * z_i)
)


def hamiltonian():
    Hm = np.zeros((B, B))
    for i in range(B - 1):
        Hm[i, i + 1] = Hm[i + 1, i] = -1.0
    Hm[0, B - 1] = Hm[B - 1, 0] = -0.35
    Hm += np.diag([0.10, -0.07, 0.04, -0.02])
    return Hm


def zscore_rows(x):
    s = x.std(axis=1, keepdims=True)
    return (x - x.mean(axis=1, keepdims=True)) / np.where(s > 0, s, 1)


def simulate(world, seed, n=NTRAJ, intervene=False, hazard_profile=None, P=PARAMS):
    """world in {'control', 'candidate', 'r3', 'matched'}.
    intervene=True: do(D) -- record spreads follow Bob's own h', not the natural h.
    hazard_profile: per-step discrete hazard for the 'matched' world."""
    rng = np.random.default_rng(seed)
    E, V = np.linalg.eigh(hamiltonian())
    p0 = rng.dirichlet([P["dirichlet_alpha"]] * B, size=n)
    c0 = np.sqrt(p0) * np.exp(2j * np.pi * rng.random((n, B)))
    a0 = c0 @ V.conj()                                  # eigenbasis amplitudes
    h = rng.normal(size=(n, B))                         # latent selection variable
    h_rec = rng.normal(size=(n, B)) if intervene is not False else h  # what shapes the records
    if intervene is not True and intervene is not False:
        h_rec[:, 0] = float(intervene)                  # Bob pins branch 0's record spread
    sig = np.exp(P["template_spread"] * h_rec)
    base = sig * rng.normal(size=(n, B))
    xi = base[:, None, :] + P["template_jitter"] * rng.normal(size=(n, NF, B))
    d2 = (xi[:, :, :, None] - xi[:, :, None, :]) ** 2   # (n,NF,B,B)
    k = np.exp(P["rate_logmean"] + P["rate_logsd"] * rng.normal(size=(n, NF)))
    om = rng.uniform(1.0, 3.0, size=(n, NF))
    ph = rng.uniform(0, 2 * np.pi, size=(n, NF))
    w_hidden = rng.dirichlet(np.ones(NF), size=n)       # hidden fragment weights
    thr = np.clip(rng.normal(P["thresh_mean"], P["thresh_sd"], n), P["thresh_lo"], P["thresh_hi"])
    offd = ~np.eye(B, dtype=bool)

    keys = ["K", "Rmean", "Rmax", "Dmean", "Dstd", "ent", "pmax", "A"]
    out = {kk: np.zeros((n, NSTEP + 1)) for kk in keys}
    out["Di"] = np.zeros((n, NSTEP + 1, B)); out["Ri"] = np.zeros((n, NSTEP + 1, B))
    out["born"] = np.zeros((n, NSTEP + 1, B)); out["Dw"] = np.zeros((n, NSTEP + 1, B))
    for s in range(NSTEP + 1):
        t = s * DT
        ct = (a0 * np.exp(-1j * E * t)) @ V.T
        pb = np.abs(ct) ** 2; pb /= pb.sum(1, keepdims=True)
        sf = k * (t - P["mod_depth"] / om * (np.cos(om * t + ph) - np.cos(ph)))
        O = np.exp(-sf[:, :, None, None] * d2)            # (n,NF,B,B)
        G = O.prod(axis=1)
        Dfi = 1 - (O.sum(axis=3) - 1) / (B - 1)           # (n,NF,B)
        Di = Dfi.mean(axis=1); Ri = (Dfi > RED_THRESH).mean(axis=1)
        out["K"][:, s] = G[:, offd].mean(1)
        out["Rmean"][:, s] = Ri.mean(1); out["Rmax"][:, s] = Ri.max(1)
        out["Dmean"][:, s] = Di.mean(1); out["Dstd"][:, s] = Dfi.reshape(n, -1).std(1)
        out["ent"][:, s] = -(pb * np.log(np.clip(pb, 1e-300, 1))).sum(1) / np.log(B)
        out["pmax"][:, s] = pb.max(1)
        out["A"][:, s] = np.sort(Di, 1)[:, -2:].mean(1) * (1 - out["K"][:, s])
        out["Di"][:, s] = Di; out["Ri"][:, s] = Ri; out["born"][:, s] = pb
        out["Dw"][:, s] = (w_hidden[:, :, None] * Dfi).sum(1)

    # hazard per step (step s covers (t_{s-1}, t_s])
    if world == "control":
        haz = np.full((n, NSTEP + 1), 1 - np.exp(-LAMBDA_CONTROL * DT))
    elif world == "matched":
        haz = np.tile(hazard_profile, (n, 1))
    else:
        dD = np.diff(out["Dmean"], axis=1, prepend=out["Dmean"][:, :1]) / DT
        lam = P["hazard_max"] / (1 + np.exp(-P["hazard_slope"] * (out["A"] - thr[:, None])))
        lam = np.clip(lam + P["growth_coef"] * np.maximum(dD, 0), P["hazard_floor"], P["hazard_clip"])
        haz = 1 - np.exp(-lam * DT)
    haz[:, 0] = 0
    fire = rng.random((n, NSTEP + 1)) < haz
    ev = np.where(fire.any(1), fire.argmax(1), -1)      # collapse step, -1 = none

    # destination
    branch = np.full(n, -1)
    idx = np.where(ev >= 0)[0]
    pb = out["born"][idx, ev[idx]]
    if world == "candidate":
        z = zscore_rows(out["Dw"][idx, ev[idx]])         # record-derived: reachable
        wgt = np.exp(P["bias"] * z)
    elif world == "r3":
        z = zscore_rows(h[idx])                           # unreachable
        wgt = np.exp(P["bias"] * z)
    else:
        wgt = np.ones_like(pb)
    q = pb * wgt; q /= q.sum(1, keepdims=True)
    cum = q.cumsum(1)
    branch[idx] = (rng.random(len(idx))[:, None] > cum).sum(1)
    out["ev"], out["branch"], out["h"] = ev, branch, h
    return out


# ---------------------------------------------------------------- forecasters
def timing_rows(d, ids, clock="linear"):
    """Pre-collapse slices: step j with j < ev (or ev=-1), and j + HSTEPS <= NSTEP
    unless the event falls inside the window. Label: event within next 0.25."""
    X0, X1, Y = [], [], []
    for i in ids:
        e = d["ev"][i]
        last = (e - 1) if e >= 0 else NSTEP - HSTEPS
        js = np.arange(1, last + 1)
        if len(js) == 0:
            continue
        y = ((e >= 0) & (e - js <= HSTEPS)).astype(int)
        t = js * DT
        base = [t, d["ent"][i, js], d["pmax"][i, js]]
        if clock == "flexible":
            base += [np.exp(-((t - mu) / 0.25) ** 2) for mu in np.arange(0.25, 5.0, 0.25)]
        acc = []
        for kk in ["K", "Rmean", "Rmax", "Dmean", "Dstd"]:
            v = d[kk][i]
            acc += [v[js], (v[js] - v[js - 1]) / DT]
        K, Rm, Rx, Dm = (d[kk][i, js] for kk in ["K", "Rmean", "Rmax", "Dmean"])
        acc += [K * Rm, Dm * (1 - K), Rx * (1 - K)]
        X0.append(np.c_[tuple(base)]); X1.append(np.c_[tuple(base + acc)]); Y.append(y)
    return np.vstack(X0), np.vstack(X1), np.concatenate(Y)


def fit_timing(Xtr, ytr, Xte, yte):
    sc = StandardScaler().fit(Xtr)
    m = LogisticRegression(max_iter=2000, C=1.0).fit(sc.transform(Xtr), ytr)
    p = m.predict_proba(sc.transform(Xte))[:, 1]
    return dict(ll=log_loss(yte, p), auc=roc_auc_score(yte, p), pr=average_precision_score(yte, p))


def timing_eval(dtr, tr, dte, te, clock="linear"):
    a0, a1, ya = timing_rows(dtr, tr, clock)
    b0, b1, yb = timing_rows(dte, te, clock)
    return fit_timing(a0, ya, b0, yb), fit_timing(a1, ya, b1, yb), yb.mean()


def dest_feats(d, ids):
    ids = ids[d["ev"][ids] >= 0]
    e = d["ev"][ids]
    lb = np.log(np.clip(d["born"][ids, e], 1e-12, 1))
    return lb, d["Di"][ids, e], d["Ri"][ids, e], d["branch"][ids]


def dest_eval(dtr, tr, dte, te):
    lb, Di, Ri, y = dest_feats(dtr, tr)
    def nll(w, lb, Di, Ri, y):
        sc = w[0] * lb + w[1] * Di + w[2] * Ri
        sc -= sc.max(1, keepdims=True)
        lp = sc - np.log(np.exp(sc).sum(1, keepdims=True))
        return -lp[np.arange(len(y)), y].mean()
    w = minimize(nll, np.array([1.0, 0, 0]), args=(lb, Di, Ri, y), method="BFGS").x
    # calibrated Born: refit the Born exponent alone (equals Born when Born is right)
    wc = minimize(lambda v: nll(np.array([v[0], 0, 0]), lb, Di, Ri, y), np.array([1.0]),
                  method="BFGS").x[0]
    lb, Di, Ri, y = dest_feats(dte, te)
    r = np.arange(len(y))
    nb = -lb[r, y].mean(); accb = (lb.argmax(1) == y).mean()
    nc = nll(np.array([wc, 0, 0]), lb, Di, Ri, y)
    sc = w[0] * lb + w[1] * Di + w[2] * Ri
    na = nll(w, lb, Di, Ri, y); acca = (sc.argmax(1) == y).mean()
    return dict(nll=nb, acc=accb, nll_cal=nc), dict(nll=na, acc=acca), len(y)


def pinned_shift(world, seed, pin=2.0):
    """Section 9 literally: Bob pins branch 0's record spread high (+pin) or low
    (-pin); Born weights are untouched. Report P(branch 0) - Born_0 at the event,
    averaged over collapses, in each arm."""
    res = []
    for v in (+pin, -pin):
        d = simulate(world, seed, intervene=v)
        ids = np.where(d["ev"] >= 0)[0]
        x = (d["branch"][ids] == 0) - d["born"][ids, d["ev"][ids], 0]
        res.append((x.mean(), x.std(ddof=1) / np.sqrt(len(x))))
    (a, sa), (b, sb) = res
    return a, b, a - b, np.hypot(sa, sb)


def split(seed, n=NTRAJ):
    perm = np.random.default_rng(seed + 999).permutation(n)
    m = int(TRAIN_FRAC * n)
    return perm[:m], perm[m:]


def permute_events(d, seed):
    """History permutation: keep the multiset of (collapse step, branch) pairs,
    reassign them across trajectory histories."""
    p = np.random.default_rng(seed + 555).permutation(len(d["ev"]))
    d2 = dict(d); d2["ev"] = d["ev"][p]; d2["branch"] = d["branch"][p]
    return d2


def marginal_hazard(d):
    ev = d["ev"]; n = len(ev)
    hz = np.zeros(NSTEP + 1)
    for s in range(1, NSTEP + 1):
        risk = ((ev >= s) | (ev < 0)).sum()
        hz[s] = ((ev == s).sum() / risk) if risk else 0
    # light smoothing (5-step window) to avoid importing sampling noise
    ker = np.ones(5) / 5
    sm = np.convolve(np.pad(hz[1:], 2, mode="edge"), ker, mode="valid")
    hz[1:] = sm
    return hz


# ---------------------------------------------------------------- reporting
def tline(name, b, a, prev=None):
    s = (f"  {name:<34} AUC {b['auc']:.4f} -> {a['auc']:.4f} ({a['auc']-b['auc']:+.4f})"
         f"   PR {100*(a['pr']/b['pr']-1):+6.1f}%   LL {100*(1-a['ll']/b['ll']):+5.2f}%")
    return s


def dline(name, b, a, nev):
    return (f"  {name:<34} NLL Born {b['nll']:.4f} | cal {b['nll_cal']:.4f} -> {a['nll']:.4f}"
            f" (vs cal {100*(1-a['nll']/b['nll_cal']):+5.1f}%)"
            f"   acc {100*b['acc']:.1f}% -> {100*a['acc']:.1f}% ({100*(a['acc']-b['acc']):+5.1f} pp)   n={nev}")


def run(seed):
    tr, te = split(seed)
    R = {}
    ctl = simulate("control", 11 + 1000 * seed)
    cand = simulate("candidate", 22 + 1000 * seed)
    R["frac"] = ((ctl["ev"] >= 0).mean(), (cand["ev"] >= 0).mean())
    R["t_ctl"] = timing_eval(ctl, tr, ctl, te)
    R["t_cand"] = timing_eval(cand, tr, cand, te)
    R["t_cand_flex"] = timing_eval(cand, tr, cand, te, clock="flexible")
    R["d_ctl"] = dest_eval(ctl, tr, ctl, te)
    R["d_cand"] = dest_eval(cand, tr, cand, te)
    # 1. permutation
    pc = permute_events(cand, seed)
    R["t_perm"] = timing_eval(pc, tr, pc, te)
    R["d_perm"] = dest_eval(pc, tr, pc, te)
    # 2. matched hazard
    mh = simulate("matched", 33 + 1000 * seed, hazard_profile=marginal_hazard(cand))
    R["frac_mh"] = (mh["ev"] >= 0).mean()
    R["t_mh"] = timing_eval(mh, tr, mh, te)
    R["t_mh_flex"] = timing_eval(mh, tr, mh, te, clock="flexible")
    # 3. do(D): train in the natural world, test in a world where Bob sets the records
    cand_do = simulate("candidate", 44 + 1000 * seed, intervene=True)
    r3 = simulate("r3", 55 + 1000 * seed)
    r3_do = simulate("r3", 66 + 1000 * seed, intervene=True)
    R["d_cand_do"] = dest_eval(cand, tr, cand_do, te)
    R["d_r3"] = dest_eval(r3, tr, r3, te)
    R["d_r3_do"] = dest_eval(r3, tr, r3_do, te)
    # shadow fidelity: corr(h_i, D_i) at collapse, natural vs intervened
    for key, d in [("rho_nat", r3), ("rho_do", r3_do)]:
        ids = np.where(d["ev"] >= 0)[0]
        R[key] = np.corrcoef(zscore_rows(d["h"][ids]).ravel(),
                             zscore_rows(d["Di"][ids, d["ev"][ids]]).ravel())[0, 1]
    # section 9 literally: pin branch 0's records high vs low, Born untouched
    R["pin_cand"] = pinned_shift("candidate", 77 + 1000 * seed)
    R["pin_r3"] = pinned_shift("r3", 88 + 1000 * seed)
    return R


def fidelity_sweep(spreads=(0.45, 0.9, 1.5), seeds=(0, 1)):
    """R3 only: how the natural forecasting gain scales with shadow fidelity,
    and whether do(D) still kills it."""
    print("\n=== R3 shadow-fidelity sweep (destination; gain vs calibrated Born) ===")
    for sp in spreads:
        P = dict(PARAMS); P["template_spread"] = sp
        rows = []
        for sd in seeds:
            tr, te = split(sd)
            nat = simulate("r3", 555 + 1000 * sd, P=P)
            do = simulate("r3", 666 + 1000 * sd, intervene=True, P=P)
            ids = np.where(nat["ev"] >= 0)[0]
            rho = np.corrcoef(zscore_rows(nat["h"][ids]).ravel(),
                              zscore_rows(nat["Di"][ids, nat["ev"][ids]]).ravel())[0, 1]
            bn, an, _ = dest_eval(nat, tr, nat, te)
            bd, ad, _ = dest_eval(nat, tr, do, te)
            rows.append((rho, 100 * (1 - an["nll"] / bn["nll_cal"]), 100 * (1 - ad["nll"] / bd["nll_cal"]),
                         100 * (an["acc"] - bn["acc"]), 100 * (ad["acc"] - bd["acc"])))
        m = np.mean(rows, 0)
        print(f"  spread {sp:4.2f}: corr(h,D) {m[0]:.3f}   natural NLL {m[1]:+5.1f}%  acc {m[3]:+5.1f} pp"
              f"   |  do(D) NLL {m[2]:+5.1f}%  acc {m[4]:+5.1f} pp")


if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[1:]] or [0]
    allR = []
    for sd in seeds:
        R = run(sd); allR.append(R)
        print(f"\n=== seed {sd} ===  collapse fractions: control {R['frac'][0]:.4f}, "
              f"candidate {R['frac'][1]:.4f}, matched {R['frac_mh']:.4f}")
        print("Timing (held-out; baseline -> with access)")
        print(tline("control", *R["t_ctl"][:2]))
        print(tline("candidate (paper's linear clock)", *R["t_cand"][:2]))
        print(tline("candidate, flexible clock", *R["t_cand_flex"][:2]))
        print(tline("1. history permutation", *R["t_perm"][:2]))
        print(tline("2. matched hazard (linear clock)", *R["t_mh"][:2]))
        print(tline("2. matched hazard, flexible clock", *R["t_mh_flex"][:2]))
        print("Destination (held-out collapse events; Born -> Born + access)")
        print(dline("control", *R["d_ctl"]))
        print(dline("candidate (reachable W)", *R["d_cand"]))
        print(dline("1. history permutation", *R["d_perm"]))
        print(dline("3. reachable W, Bob sets records", *R["d_cand_do"]))
        print(dline("3. R3 (unreachable h), natural", *R["d_r3"]))
        print(dline("3. R3, Bob sets records", *R["d_r3_do"]))
        print(f"  shadow fidelity corr(h, D): natural {R['rho_nat']:.3f}, do(D) {R['rho_do']:.3f}")
        print("Section 9 as written: Bob pins branch 0's records high vs low (Born fixed)")
        for nm, k in [("reachable W", "pin_cand"), ("R3", "pin_r3")]:
            a, b, dlt, se = R[k]
            print(f"  {nm:<12} P(0)-Born(0): high {a:+.4f}, low {b:+.4f}, shift {dlt:+.4f} +/- {se:.4f}"
                  f"  (z = {dlt/se:+.1f})")

    if len(allR) > 1:
        print(f"\n=== mean +/- sd over {len(allR)} seeds ===")
        def ms(f):
            v = np.array([f(R) for R in allR]); return f"{v.mean():+.4f} +/- {v.std(ddof=1):.4f}"
        for k in ["t_ctl", "t_cand", "t_cand_flex", "t_perm", "t_mh", "t_mh_flex"]:
            print(f"  timing AUC gain  {k:<14} {ms(lambda R: R[k][1]['auc'] - R[k][0]['auc'])}")
        for k in ["d_ctl", "d_cand", "d_perm", "d_cand_do", "d_r3", "d_r3_do"]:
            print(f"  dest NLL drop vs calibrated Born %  {k:<10} {ms(lambda R: 100*(1 - R[k][1]['nll']/R[k][0]['nll_cal']))}"
                  f"   acc gain pp {ms(lambda R: 100*(R[k][1]['acc'] - R[k][0]['acc']))}")
        for k in ["pin_cand", "pin_r3"]:
            print(f"  section-9 shift in P(branch 0)  {k:<9} {ms(lambda R: R[k][2])}")
    fidelity_sweep()
