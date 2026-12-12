"""
Part XVI: measuring back-action in the world.  Does a published return anomaly decay with the attention it gets,
and in what functional form?
Registered predictions: predictions_xvi.md (sha256 1d415c72...).
Data (Chen-Zimmermann, openassetpricing.com, release 2025.10): data/PredictorPortsFull.csv, data/SignalDoc.csv.
python3 anomaly_decay.py   (seconds)
"""
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import least_squares

ports = pd.read_csv("data/PredictorPortsFull.csv", usecols=["signalname", "port", "date", "ret"])
ports = ports[ports.port == "LS"].copy()
ports["date"] = pd.to_datetime(ports.date)
ports["yr"] = ports.date.dt.year
doc = pd.read_csv("data/SignalDoc.csv")
doc = doc[doc["Cat.Signal"] == "Predictor"].set_index("Acronym")

rows = []
for sig, g in ports.groupby("signalname"):
    if sig not in doc.index: continue
    d = doc.loc[sig]
    pub, s0, s1, cites = int(d.Year), int(d.SampleStartYear), int(d.SampleEndYear), float(d.GScholarCites202509)
    IS = g[(g.yr >= s0) & (g.yr <= s1)].ret.dropna()
    OOS = g[(g.yr > s1) & (g.yr <= pub)].ret.dropna()
    POST = g[g.yr > pub]
    if len(IS) < 12 or IS.mean() <= 0 or POST.ret.dropna().size < 36: continue
    m = IS.mean()
    post = POST.ret.dropna()
    ev = POST.assign(k=POST.yr - pub).groupby("k").ret.mean() / m           # normalised return by event year
    rows.append(dict(sig=sig, pub=pub, cites=cites, R=cites / (2025 - pub), mIS=m,
                     tIS=m / (IS.std(ddof=1) / np.sqrt(len(IS))), nIS=len(IS),
                     y=post.mean() / m, se=post.std(ddof=1) / np.sqrt(len(post)) / m, nPOST=len(post),
                     o=OOS.mean() / m if len(OOS) >= 24 else np.nan,
                     early=ev[(ev.index >= 1) & (ev.index <= 5)].mean(),
                     late=ev[(ev.index >= 6) & (ev.index <= 15)].mean(),
                     nyears=int(ev.index.max())))
D = pd.DataFrame(rows)
print(f"signals kept: {len(D)} of {len(doc)} predictors   publication years {D.pub.min()}-{D.pub.max()}   "
      f"median R = {D.R.median():.1f} cites/yr (range {D.R.min():.2f}-{D.R.max():.0f})")

print("\n" + "=" * 78)
print("Y1 publication decay (McLean-Pontiff reproduction)")
print("=" * 78)
both = D.dropna(subset=["o"])
print(f"  mean y (POST/IS) = {D.y.mean():.3f}   median {D.y.median():.3f}   (s.e. {D.y.std() / np.sqrt(len(D)):.3f})")
print(f"  signals with OOS >= 24 months: {len(both)}   mean o (OOS/IS) = {both.o.mean():.3f}   mean y there = {both.y.mean():.3f}")
print(f"  decay: out-of-sample {1 - both.o.mean():.0%}, post-publication {1 - D.y.mean():.0%}   "
      f"(McLean-Pontiff: 26%, 58%)")

print("\n" + "=" * 78)
print("Y2 do more-watched anomalies decay more?")
print("=" * 78)
rho, p2 = stats.spearmanr(D.y, D.R)
print(f"  Spearman(y, R) = {rho:+.3f}   one-sided p = {p2 / 2 if rho < 0 else 1 - p2 / 2:.4f}")
X = np.column_stack([np.ones(len(D)), np.log(D.R), D.tIS, D.pub])
beta, *_ = np.linalg.lstsq(X, D.y, rcond=None)
res = D.y - X @ beta
XtX = np.linalg.inv(X.T @ X)
V = XtX @ (X.T * res.values ** 2) @ X @ XtX * len(D) / (len(D) - X.shape[1])   # HC1
se = np.sqrt(np.diag(V))
for name, b_, s_ in zip(["const", "log R", "t_IS", "pub year"], beta, se):
    print(f"  {name:8}: {b_:+.4f}  (robust s.e. {s_:.4f}, t = {b_ / s_:+.2f})")
pb = stats.t.cdf(beta[1] / se[1], len(D) - 4)
print(f"  one-sided p for log R < 0: {pb:.4f}")
for name, col in (("t_IS", D.tIS), ("pub year", D.pub), ("post months", D.nPOST)):
    print(f"  Spearman(log R, {name}) = {stats.spearmanr(np.log(D.R), col)[0]:+.3f}")

print("\n" + "=" * 78)
print("Y3 functional form: WLS of y on R~ = R/median(R)")
print("=" * 78)
Rt = (D.R / D.R.median()).values
yv = D.y.values
sev = np.maximum(D.se.values, np.quantile(D.se.values, 0.10))
w = 1 / sev ** 2
def fit(model, x0):
    r = least_squares(lambda th: np.sqrt(w) * (yv - model(th)), x0)
    rss = np.sum(w * (yv - model(r.x)) ** 2)
    return r.x, rss
n = len(yv)
models = {
    "M0 y = a": (lambda th: th[0] + 0 * Rt, [0.5]),
    "M1 y = a exp(-b R~)": (lambda th: th[0] * np.exp(-th[1] * Rt), [0.5, 0.1]),
    "M2 y = a (1+R~)^-b": (lambda th: th[0] * (1 + Rt) ** (-th[1]), [0.5, 0.1]),
}
aic = {}
for name, (mdl, x0) in models.items():
    th, rss = fit(mdl, x0)
    aic[name] = n * np.log(rss / n) + 2 * len(x0)          # Gaussian AIC on weighted residuals
    print(f"  {name:22}: params {np.round(th, 4)}   weighted RSS {rss:9.2f}   AIC {aic[name]:9.2f}")
k = list(aic)
print(f"  dAIC(M0 - M1) = {aic[k[0]] - aic[k[1]]:+.2f}   dAIC(M0 - M2) = {aic[k[0]] - aic[k[2]]:+.2f}   "
      f"dAIC(M2 - M1) = {aic[k[2]] - aic[k[1]]:+.2f}  (positive favours M1)")
# unweighted, for robustness
print("  unweighted (robustness, not registered):")
w_save = w.copy(); w = np.ones_like(w)
for name, (mdl, x0) in models.items():
    th, rss = fit(mdl, x0)
    print(f"    {name:22}: params {np.round(th, 4)}   AIC {n * np.log(rss / n) + 2 * len(x0):9.2f}")
w = w_save

print("\n" + "=" * 78)
print("Y4 does the decay deepen with years since publication?")
print("=" * 78)
E = D[D.nyears >= 15].dropna(subset=["early", "late"])
t, p = stats.ttest_rel(E.early, E.late)
print(f"  signals with >= 15 post years: {len(E)}   mean y years 1-5 = {E.early.mean():.3f}   "
      f"years 6-15 = {E.late.mean():.3f}   paired t = {t:+.2f}")

print("\n" + "=" * 78)
print("Y5 elasticity by attention tercile")
print("=" * 78)
D["terc"] = pd.qcut(D.R, 3, labels=["low", "mid", "high"])
T = D.groupby("terc", observed=True).agg(medR=("R", "median"), my=("y", "mean"), sey=("y", "sem"), n=("y", "size"))
print(T.round(3).to_string())
if (T.my > 0).all():
    eps = [-(np.log(T.my.iloc[i + 1]) - np.log(T.my.iloc[i])) / (np.log(T.medR.iloc[i + 1]) - np.log(T.medR.iloc[i]))
           for i in range(2)]
    print(f"  elasticity low->mid = {eps[0]:+.3f}   mid->high = {eps[1]:+.3f}")
else:
    print("  a tercile mean is <= 0: elasticity undefined (Y5 void)")

D.to_csv("anomaly_decay_table.csv", index=False)
