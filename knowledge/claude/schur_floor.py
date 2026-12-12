"""
Part XVII: where does the floor live?  Split each published anomaly into the part spanned by anomalies published
before it (its damped Schur hedge, after Cotton 2024/2026) and the Schur residual, and ask which part survives
publication.  Registered predictions: predictions_xvii.md.
Data (Chen-Zimmermann, release 2025.10): data/PredictorPortsFull.csv, data/SignalDoc.csv
python3 schur_floor.py            (real data)
python3 schur_floor.py --synthetic (smoke test on simulated returns; says nothing about the world)
"""
import sys, numpy as np, pandas as pd
from scipy import stats
from sklearn.covariance import LedoitWolf

SYN = "--synthetic" in sys.argv
GAMMAS = [0.0, 0.25, 0.5, 0.75, 1.0]
B = 2000


def load():
    if SYN:
        return synthetic()
    ports = pd.read_csv("data/PredictorPortsFull.csv", usecols=["signalname", "port", "date", "ret"])
    ports = ports[ports.port == "LS"].copy()
    ports["date"] = pd.to_datetime(ports.date)
    doc = pd.read_csv("data/SignalDoc.csv")
    doc = doc[doc["Cat.Signal"] == "Predictor"].set_index("Acronym")
    return ports, doc


def synthetic(n=120, seed=1):
    """Factor world: each anomaly = loadings on 4 common factors (persistent premia) + its own alpha that
    halves at sample end and is gone after publication.  Built so the floor sits in the spanned part."""
    rng = np.random.default_rng(seed)
    dates = pd.date_range("1960-01-31", "2024-12-31", freq="ME")
    T = len(dates)
    F = rng.normal(0.25, 2.0, size=(T, 4))
    pub = rng.integers(1975, 2017, n)
    s1 = pub - rng.integers(2, 5, n)
    s0 = s1 - rng.integers(15, 30, n)
    yrs = dates.year.values
    rows, docrows = [], []
    for i in range(n):
        load_ = rng.normal(0.4, 0.4, 4)
        a = np.where(yrs <= s1[i], 0.4, np.where(yrs <= pub[i], 0.2, 0.0))
        r = F @ load_ + a + rng.normal(0, 2.0, T)
        name = f"S{i:03d}"
        rows.append(pd.DataFrame(dict(signalname=name, port="LS", date=dates, ret=r)))
        docrows.append(dict(Acronym=name, Year=pub[i], SampleStartYear=s0[i], SampleEndYear=s1[i],
                            GScholarCites202509=rng.integers(5, 3000), **{"Cat.Signal": "Predictor"}))
    return pd.concat(rows), pd.DataFrame(docrows).set_index("Acronym")


ports, doc = load()
W = ports.pivot_table(index="date", columns="signalname", values="ret")
yr = W.index.year

# ---- the Part XVI sample (identical filters) ----
keep = {}
for sig in W.columns:
    if sig not in doc.index: continue
    d = doc.loc[sig]
    pub, s0, s1 = int(d.Year), int(d.SampleStartYear), int(d.SampleEndYear)
    r = W[sig]
    IS, POST = r[(yr >= s0) & (yr <= s1)].dropna(), r[yr > pub].dropna()
    if len(IS) < 12 or IS.mean() <= 0 or len(POST) < 36: continue
    keep[sig] = dict(pub=pub, s0=s0, s1=s1, cites=float(d.GScholarCites202509))
print(f"Part XVI sample: {len(keep)} signals")


def decompose(sig, gamma, shrink=True):
    k = keep[sig]
    mIS, mPO = (yr >= k["s0"]) & (yr <= k["s1"]), yr > k["pub"]
    prior = [p for p, kp in keep.items() if kp["pub"] < k["pub"]]
    if not prior: return None
    sub = W.loc[mIS | mPO, [sig] + prior]
    ok = sub.loc[:, prior].notna().all()                  # complete over IS and POST months
    prior = list(ok[ok].index)
    sub = sub[[sig] + prior]
    isx = sub[mIS[mIS | mPO]].dropna(subset=[sig])
    pox = sub[mPO[mIS | mPO]].dropna(subset=[sig])
    if len(prior) < 5 or len(isx) < 12 or len(pox) < 36: return None
    X = isx.values
    S = LedoitWolf().fit(X).covariance_ if shrink else np.cov(X, rowvar=False)
    b, D = S[0, 1:], S[1:, 1:]
    beta = gamma * np.linalg.solve(D, b)                   # damped Schur hedge
    m = isx[sig].mean()
    hedge_is, hedge_po = isx[prior].values @ beta, pox[prior].values @ beta
    a_is = (isx[sig].values - hedge_is).mean() / m
    a_po = (pox[sig].values - hedge_po).mean() / m
    s_po = hedge_po.mean() / m
    avg_is, avg_po = isx[prior].mean(axis=1), pox[prior].mean(axis=1)
    dc = np.corrcoef(pox[sig], avg_po)[0, 1] - np.corrcoef(isx[sig], avg_is)[0, 1]
    return dict(sig=sig, nP=len(prior), a_is=a_is, s_is=1 - a_is, a_po=a_po, s_po=s_po, y=a_po + s_po,
                dc=dc, R=k["cites"] / (2025 - k["pub"]))


def retention(T, num, den):
    return T[num].mean() / T[den].mean()


def boot(T, f, seed=0):
    rng = np.random.default_rng(seed)
    v = np.array([f(T.iloc[rng.integers(0, len(T), len(T))]) for _ in range(B)])
    return np.percentile(v, [2.5, 97.5])


res = {g: pd.DataFrame([x for s in keep if (x := decompose(s, g)) is not None]) for g in GAMMAS}
T = res[1.0]
print(f"signals with |P| >= 5 and complete hedge data: {len(T)}   |P| median {T.nP.median():.0f} "
      f"(range {T.nP.min()}-{T.nP.max()})   total y on this subsample = {T.y.mean():.3f}")

print("\n" + "=" * 78 + "\nS1/S2 where the floor lives (gamma = 1, Ledoit-Wolf)\n" + "=" * 78)
print(f"  mean a_IS = {T.a_is.mean():+.3f}   mean s_IS = {T.s_is.mean():+.3f}   "
      f"mean a_POST = {T.a_po.mean():+.3f}   mean s_POST = {T.s_po.mean():+.3f}")
defined = T.a_is.mean() > 0.15 and T.s_is.mean() > 0.15
Ra, Rs = retention(T, "a_po", "a_is"), retention(T, "s_po", "s_is")
ciA = boot(T, lambda t: retention(t, "a_po", "a_is"))
ciS = boot(T, lambda t: retention(t, "s_po", "s_is"))
ciD = boot(T, lambda t: retention(t, "s_po", "s_is") - retention(t, "a_po", "a_is"))
print(f"  R_alpha (residual)  = {Ra:+.3f}  95% [{ciA[0]:+.3f}, {ciA[1]:+.3f}]")
print(f"  R_s     (spanned)   = {Rs:+.3f}  95% [{ciS[0]:+.3f}, {ciS[1]:+.3f}]")
print(f"  R_s - R_alpha       = {Rs - Ra:+.3f}  95% [{ciD[0]:+.3f}, {ciD[1]:+.3f}]")
if not defined:
    print("  VOID: mean a_IS or mean s_IS <= 0.15")
else:
    s1 = "KILLED" if Ra >= Rs else ("HOLDS" if ciD[0] > 0 else "DRAGS")
    s2 = "KILLED" if Ra > 0.38 else ("HOLDS" if -0.15 <= Ra <= 0.30 else "outside range, not killed")
    print(f"  S1: {s1}    S2: {s2}    one-eighth (reported): R_alpha {'<' if Ra < 0.119 else '>='} 0.119")

print("\n" + "=" * 78 + "\nS3 damping sweep (residual retention by gamma)\n" + "=" * 78)
Rg = {}
for g in GAMMAS:
    t = res[g]
    Rg[g] = retention(t, "a_po", "a_is")
    print(f"  gamma {g:.2f}: n = {len(t)}  mean a_IS = {t.a_is.mean():+.3f}  R = {Rg[g]:+.3f}")
mono = Rg[0.0] >= Rg[0.5] >= Rg[1.0]
print(f"  S3: {'KILLED' if Rg[1.0] > Rg[0.0] else ('HOLDS' if mono else 'DRAGS (not monotone, not killed)')}")

print("\n" + "=" * 78 + "\nS4 co-movement with the prior-published average, POST minus IS\n" + "=" * 78)
w = stats.wilcoxon(T.dc, alternative="greater")
print(f"  median dc = {T.dc.median():+.3f}   mean {T.dc.mean():+.3f}   Wilcoxon one-sided p = {w.pvalue:.4g}")
print(f"  S4: {'KILLED' if T.dc.median() <= 0 else ('HOLDS' if w.pvalue < 0.05 else 'DRAGS')}")

print("\n" + "=" * 78 + "\nDiagnostics (not registered)\n" + "=" * 78)
T["terc"] = pd.qcut(T.R, 3, labels=["low", "mid", "high"])
for lab, g in T.groupby("terc", observed=True):
    print(f"  attention {lab:4}: n = {len(g):3d}  R_alpha = {retention(g, 'a_po', 'a_is'):+.3f}  "
          f"R_s = {retention(g, 's_po', 's_is'):+.3f}")
U = pd.DataFrame([x for s in keep if (x := decompose(s, 1.0, shrink=False)) is not None])
print(f"  unshrunk covariance: R_alpha = {retention(U, 'a_po', 'a_is'):+.3f}  R_s = {retention(U, 's_po', 's_is'):+.3f}")
if not SYN:
    T.to_csv("schur_floor_table.csv", index=False)
