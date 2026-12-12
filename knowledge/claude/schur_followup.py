"""
Part XVII-b: attention through neighbours (N1), the field filling up (N2), the referee novelty filter (N3),
plus unregistered diagnostics on Part XVII's results.
Registered: predictions_xvii_b.md (sha256 3071e3e5..., frozen 2026-10-12 03:06 UTC).
python3 schur_followup.py   (needs schur_floor.py and data/ alongside; about two minutes)
"""
import io, contextlib
import numpy as np, pandas as pd
from scipy import stats
from sklearn.covariance import LedoitWolf
src = open("schur_floor.py").read().split("res = {g:")[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)                                    # loads data, builds `keep`, W, yr, decompose(), retention(), boot()


def fit_sigma(sig, cols, months):
    sub = W.loc[months, [sig] + cols].dropna()
    if len(sub) < 12: return None
    S_ = LedoitWolf().fit(sub.values).covariance_
    b, D = S_[0, 1:], S_[1:, 1:]
    return float(b @ np.linalg.solve(D, b) / S_[0, 0]), S_


rows = []
for sig, k in keep.items():
    mIS = (yr >= k["s0"]) & (yr <= k["s1"]); mPO = yr > k["pub"]
    prior = [p for p, kp in keep.items() if kp["pub"] < k["pub"]]
    sub = W.loc[mIS | mPO, prior]
    prior = list(sub.columns[sub.notna().all()])             # same P_i rule as schur_floor.decompose
    if len(prior) < 5: continue
    out = fit_sigma(sig, prior, mIS)
    if out is None: continue
    sigma, S_ = out
    rho2 = (S_[0, 1:] / np.sqrt(S_[0, 0] * np.diag(S_)[1:])) ** 2
    Rj = np.array([keep[p]["cites"] / (2025 - keep[p]["pub"]) for p in prior])
    Rbar = float((rho2 * Rj).sum() / rho2.sum())
    R = k["cites"] / (2025 - k["pub"])
    rows.append(dict(sig=sig, pub=k["pub"], nP=len(prior), sigma=sigma, R=R, Rbar=Rbar, Reff=R + sigma * Rbar,
                     prior=prior, mIS=mIS))
F = pd.DataFrame(rows)
T = pd.read_csv("schur_floor_table.csv").set_index("sig")
F = F.join(T[["y", "a_is", "a_po", "s_is", "s_po"]], on="sig")
print(f"signals: {len(F)}   sigma (in-sample R^2 on prior-published): median {F.sigma.median():.3f}, "
      f"IQR {F.sigma.quantile(.25):.3f}-{F.sigma.quantile(.75):.3f}")

print("\n" + "=" * 78 + "\nN1 attention through neighbours\n" + "=" * 78)
rho, p2 = stats.spearmanr(F.y, F.Reff)
p1 = p2 / 2 if rho < 0 else 1 - p2 / 2
print(f"  Spearman(y, R_eff) = {rho:+.3f}   one-sided p = {p1:.3f}   (own attention, same subsample: "
      f"{stats.spearmanr(F.y, F.R)[0]:+.3f})")
print(f"  median R = {F.R.median():.1f}   median sigma*Rbar = {(F.sigma * F.Rbar).median():.1f}")
print(f"  N1: {'KILLED' if rho >= 0 else ('HOLDS' if p1 < 0.05 else 'DRAGS')}")

print("\n" + "=" * 78 + "\nN2 does the field fill up?\n" + "=" * 78)
rho2_, p2_ = stats.spearmanr(F.sigma, F.pub)
print(f"  Spearman(sigma, pub year) = {rho2_:+.3f}  (two-sided p = {p2_:.2g})   Spearman(|P|, pub) = "
      f"{stats.spearmanr(F.nP, F.pub)[0]:+.3f}")
print(f"  N2: {'KILLED' if rho2_ <= 0 else ('HOLDS' if p2_ / 2 < 0.05 else 'DRAGS')}")

print("\n" + "=" * 78 + "\nN3 referee novelty filter: prior-published vs size-matched later anomalies\n" + "=" * 78)
rng = np.random.default_rng(0)
diffs = []
for _, row in F.iterrows():
    k = keep[row.sig]
    fut = [p for p, kp in keep.items() if kp["pub"] > k["pub"]]
    sub = W.loc[row.mIS, fut]
    fut = list(sub.columns[sub.notna().all()])
    if len(fut) < row.nP: continue
    sf = []
    for _ in range(20):
        pick = list(rng.choice(fut, row.nP, replace=False))
        o = fit_sigma(row.sig, pick, row.mIS)
        if o is not None: sf.append(o[0])
    if sf: diffs.append(dict(sig=row.sig, pub=row.pub, nP=row.nP, sp=row.sigma, sf=np.mean(sf)))
Dd = pd.DataFrame(diffs)
d = (Dd.sp - Dd.sf).values
bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)]
lo, hi = np.percentile(bs, [2.5, 97.5])
print(f"  eligible signals: {len(Dd)} (publication years {Dd.pub.min()}-{Dd.pub.max()}, |P| median {Dd.nP.median():.0f})")
print(f"  mean sigma prior = {Dd.sp.mean():.3f}   mean sigma later (placebo) = {Dd.sf.mean():.3f}   "
      f"difference {d.mean():+.3f}  95% [{lo:+.3f}, {hi:+.3f}]   share with prior < later: {(d < 0).mean():.2f}")
print(f"  N3: {'HOLDS' if hi < 0 else ('KILLED' if lo > 0 else 'DRAGS')}")

print("\n" + "=" * 78 + "\nDiagnostics (not registered)\n" + "=" * 78)
# (a) the attention gradient in the residual seen in schur_floor's tercile diagnostic: is it more than noise?
T2 = pd.read_csv("schur_floor_table.csv")
T2["terc"] = pd.qcut(T2.R, 3, labels=["low", "mid", "high"])
def gap(t, num, den):
    lo_, hi_ = t[t.terc == "low"], t[t.terc == "high"]
    return hi_[num].mean() / hi_[den].mean() - lo_[num].mean() / lo_[den].mean()
for num, den, lab in (("a_po", "a_is", "residual"), ("s_po", "s_is", "spanned")):
    g0 = gap(T2, num, den)
    bsg = []
    for _ in range(2000):
        idx_ = rng.integers(0, len(T2), len(T2))
        bsg.append(gap(T2.iloc[idx_], num, den))
    print(f"  (a) {lab:8} retention, high minus low attention tercile: {g0:+.3f}  95% [{np.percentile(bsg, 2.5):+.3f}, "
          f"{np.percentile(bsg, 97.5):+.3f}]")
rr, pp = stats.spearmanr(T2.a_po - 0.425 * T2.a_is, T2.R)
print(f"      Spearman(residual shortfall a_POST - R_alpha*a_IS, R) = {rr:+.3f} (p = {pp:.3f})")
# (b) S4 with betas instead of correlations (McLean-Pontiff use betas)
bet = []
for _, row in F.iterrows():
    k = keep[row.sig]; mPO = yr > k["pub"]
    out = []
    for m in (row.mIS, mPO):
        sub = W.loc[m, [row.sig] + row.prior].dropna()
        avg = sub[row.prior].mean(axis=1)
        out.append(np.cov(sub[row.sig], avg)[0, 1] / avg.var(ddof=1))
    bet.append(out[1] - out[0])
bet = np.array(bet)
print(f"  (b) beta on the prior-published average, POST minus IS: median {np.median(bet):+.3f}, mean {bet.mean():+.3f}, "
      f"share positive {(bet > 0).mean():.2f}, Wilcoxon two-sided p = {stats.wilcoxon(bet).pvalue:.3g}")
# (c) how much of the floor-split uncertainty is the hedge's instability?
print(f"  (c) per-signal hedge share s_IS: median {T2.s_is.median():.3f}, IQR {T2.s_is.quantile(.25):.3f}-"
      f"{T2.s_is.quantile(.75):.3f}, share with |s_IS| > 1: {(T2.s_is.abs() > 1).mean():.2f}")
