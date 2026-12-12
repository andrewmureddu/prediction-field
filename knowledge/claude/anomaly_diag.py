"""
Part XVI diagnostics (not registered).  Run after anomaly_decay.py (reads anomaly_decay_table.csv).
(a) other attention measures; (b) by data category (trading-based signals are cheaper to exploit);
(c) the smallest attention slope the registered regression could have detected.
"""
import numpy as np, pandas as pd
from scipy import stats
D = pd.read_csv("anomaly_decay_table.csv")
doc = pd.read_csv("data/SignalDoc.csv").set_index("Acronym")
D["cat"] = D.sig.map(doc["Cat.Data"])
print("(a) attention measures vs y (Spearman, two-sided p)")
for name, col in (("total cites", D.cites), ("cites per year", D.R), ("years since pub", 2025 - D.pub)):
    r, p = stats.spearmanr(D.y, col); print(f"  {name:16}: rho = {r:+.3f}  p = {p:.3f}")
print("\n(b) y by data category")
print(D.groupby("cat").y.agg(["mean", "sem", "size"]).round(3).to_string())
print("\n(c) power: robust s.e. of the log R slope is 0.0587; a 2-sigma detectable slope is about 0.12 per e-fold of R.")
iqr = np.log(D.R.quantile(.75)) - np.log(D.R.quantile(.25))
print(f"  interquartile range of log R = {iqr:.2f}, so the regression could see a difference of about "
      f"{0.12 * iqr:.2f} in y between the 25th and 75th percentile of attention (mean y = {D.y.mean():.2f}).")
print("\n(d) the three-step dose: in-sample 1, working-paper era (OOS) %.3f +/- %.3f, published %.3f +/- %.3f"
      % (D.o.mean(), D.o.sem(), D.y.mean(), D.y.sem()))
