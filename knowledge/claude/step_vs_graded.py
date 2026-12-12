"""
Part XVI-b: step-and-floor vs a graded curve, in event time around publication.
Registered: predictions_xvi_b.md (sha256 226d247c...).   python3 step_vs_graded.py   (seconds)
"""
import numpy as np, pandas as pd
from scipy.optimize import least_squares

ports = pd.read_csv("data/PredictorPortsFull.csv", usecols=["signalname", "port", "date", "ret"])
ports = ports[ports.port == "LS"].dropna(subset=["ret"]).copy()
ports["yr"] = pd.to_datetime(ports.date).dt.year
doc = pd.read_csv("data/SignalDoc.csv")
doc = doc[doc["Cat.Signal"] == "Predictor"].set_index("Acronym")

obs = []
for sig, g in ports.groupby("signalname"):
    if sig not in doc.index: continue
    d = doc.loc[sig]; pub, s0, s1 = int(d.Year), int(d.SampleStartYear), int(d.SampleEndYear)
    IS = g[(g.yr >= s0) & (g.yr <= s1)].ret
    if len(IS) < 12 or IS.mean() <= 0 or (g.yr > pub).sum() < 36: continue
    m = IS.mean()
    ann = g[g.yr > s1].groupby("yr").ret.agg(["mean", "size"])
    for t, row in ann.iterrows():
        if row["size"] < 6 or t - pub > 10: continue
        obs.append(dict(sig=sig, s=t - s1, tau=t - pub, z=row["mean"] / m))
O = pd.DataFrame(obs)
print(f"signal-years: {len(O)}  signals: {O.sig.nunique()}  tau range {O.tau.min()}..{O.tau.max()}  s range {O.s.min()}..{O.s.max()}")

z, s, tau = O.z.values, O.s.values.astype(float), O.tau.values
n = len(z)
def aic(rss, k): return n * np.log(rss / n) + 2 * k
G = least_squares(lambda th: th[0] + (1 - th[0]) * np.exp(-th[1] * s) - z, [0.4, 0.3], bounds=([-5, 0], [5, 50]))
rssG = np.sum(G.fun ** 2)
pre = tau <= 0
a, b = z[pre].mean(), z[~pre].mean()
rssS = np.sum((z - np.where(pre, a, b)) ** 2)
print("\nB1 model comparison (OLS on all signal-years)")
print(f"  G graded  rho = {G.x[0]:.3f}  k = {G.x[1]:.3f}   AIC = {aic(rssG, 2):.2f}")
print(f"  S step    a (tau<=0) = {a:.3f}  b (tau>=1) = {b:.3f}   AIC = {aic(rssS, 2):.2f}")
print(f"  AIC(G) - AIC(S) = {aic(rssG, 2) - aic(rssS, 2):+.2f}   (> +4 favours the step)")

def clustered_diff(mask1, mask0):
    """Mean of z over mask1 minus mean over mask0; s.e. from a signal-level cluster bootstrap."""
    est = z[mask1].mean() - z[mask0].mean()
    sigs = O.sig.values; u = np.unique(sigs); idx = {k: np.where(sigs == k)[0] for k in u}
    rng = np.random.default_rng(16); bs = []
    for _ in range(2000):
        pick = np.concatenate([idx[k] for k in rng.choice(u, len(u))])
        m1, m0 = mask1[pick], mask0[pick]
        bs.append(z[pick][m1].mean() - z[pick][m0].mean())
    return est, np.std(bs)
print("\nB2 publication discontinuity")
d, se = clustered_diff(np.isin(tau, [1, 2]), np.isin(tau, [-1, 0]))
print(f"  mean z(tau=1,2) - mean z(tau=-1,0) = {d:+.3f}  (cluster-bootstrap s.e. {se:.3f}, t = {d / se:+.2f})")

print("\nB3 slope within the published period, tau 1..10")
P = O[(O.tau >= 1) & (O.tau <= 10)]
X = np.column_stack([np.ones(len(P)), P.tau.values]); yv = P.z.values
beta = np.linalg.lstsq(X, yv, rcond=None)[0]; e = yv - X @ beta
XtX = np.linalg.inv(X.T @ X); meat = np.zeros((2, 2))
for _, gi in P.assign(e=e).groupby("sig"):
    xi = np.column_stack([np.ones(len(gi)), gi.tau.values]); si = xi.T @ gi.e.values; meat += np.outer(si, si)
V = XtX @ meat @ XtX; sl, sse = beta[1], np.sqrt(V[1, 1])
print(f"  slope = {sl:+.4f} per year  (clustered s.e. {sse:.4f}, t = {sl / sse:+.2f})")

print("\nevent-time profile (mean z, signal-years, cluster-bootstrap-free s.e. = sd/sqrt(n))")
prof = O.groupby("tau").z.agg(["mean", "sem", "size"])
prof = prof[(prof.index >= -8)]
print(prof.round(3).to_string())
prof.reset_index().to_csv("event_profile.csv", index=False)
