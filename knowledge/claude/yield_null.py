"""
Part XV, X1.4: the yield-curve omen against its own base rates.
Flag D_t: monthly mean of T10Y3M < 0.  Outcome Y_t: USREC = 1 in any of months t+1..t+12.  FRED, from 1982-01.
python3 yield_null.py   (needs data/T10Y3M.csv, data/USREC.csv from fred.stlouisfed.org/graph/fredgraph.csv?id=...)
"""
import csv, os, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "omen_region.py")).read().split("A = lambda")[0])
here = os.path.dirname(os.path.abspath(__file__))
def read(name):
    with open(os.path.join(here, "data", name + ".csv")) as fh:
        r = csv.reader(fh); next(r)
        return [(row[0][:7], float(row[1])) for row in r if row[1] not in ("", ".")]
yc = {}
for m, v in read("T10Y3M"):
    yc.setdefault(m, []).append(v)
yc = {m: np.mean(v) for m, v in yc.items()}
rec = dict(read("USREC"))
months = sorted(yc)
rec_months = sorted(rec)
D, Y = [], []
for m in months:
    if m not in rec: continue
    k = rec_months.index(m)
    nxt = rec_months[k + 1:k + 13]
    if len(nxt) < 12: continue
    D.append(yc[m] < 0); Y.append(any(rec[n] == 1 for n in nxt))
D, Y = np.array(D), np.array(Y)
p, q = Y.mean(), D.mean()
c = (D & Y).mean() - p * q
cmax = min(p, q) - p * q
print(f"months {len(D)} ({months[0]} .. last with 12-month lookahead)   p = P(recession within 12m) = {p:.4f}   "
      f"q = P(inverted) = {q:.4f}   c = {c:.4f} ({c / cmax:.1%} of max)")
for frac in (1.0, 0.5, 0.25):
    I, L, F = ILF(tables(p, q, frac * c))
    print(f"  association x{frac:4.2f}: L/I = {L / I:.3f}  F/I = {F / I:.3f}  stealth/trust I/F = {I / F:.3f}")
A_ = lambda t: 1 / t ** 2 - 1 / (1 - t) ** 2
print(f"  leading-order sign c(1-2p)(1-2q) = {c * (1 - 2 * p) * (1 - 2 * q):+.4f} -> "
      f"{'omen' if c * (1 - 2 * p) * (1 - 2 * q) > 0 else 'exclusion'} predicted by base rates alone")
