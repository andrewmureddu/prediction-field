"""Batch O diagnostics, UNREGISTERED (written after O1-O5 were scored)."""
import math, time
import ocore as o

T = time.time()
print("=== D1: Bell onset at n -> 0 (y = 1, r = 0.5) ===")
gh0 = o.gain("het", 1, 0.0)["G"]; gb0 = o.gain("bell", 1, 0.0)["G"]; gq0 = o.gain("q", 1, 0.0)["G"]
print(f"  n = 0 exactly: G_het={gh0:.6f} G_bell={gb0:.6f} G_q={gq0:.6f}")
for nb in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4):
    gb = o.gain("bell", 1, nb)["G"]; gq = o.gain("q", 1, nb)["G"]
    print(f"  n={nb:.0e}: G_bell={gb:.8f} (G_bell-G0)/sqrt(n)={(gb-gb0)/math.sqrt(nb):9.4f}   G_q={gq:.6f} (G_q-Gq0)/(n ln(1/n))={(gq-gq0)/(nb*math.log(1/nb)):9.3f}", flush=True)

def nx(y, r, lo, hi):
    F = lambda l: max(o.gain("pair", y, math.exp(l), r)["G"], o.gain("het", y, math.exp(l), r)["G"]) - o.gain("q", y, math.exp(l), r)["G"]
    flo, fhi = F(math.log(lo)), F(math.log(hi))
    if (flo > 0) == (fhi > 0): return None, flo, fhi
    return math.exp(o.bisect(F, math.log(lo), math.log(hi), 1e-4)), flo, fhi

print("=== D2: crossover n_x across y and r ===")
for (y, r) in ((0.5, 0.5), (0.25, 0.5), (0.1, 0.5), (1, 1.0), (1, 0.25)):
    t = time.time()
    v, flo, fhi = nx(y, r, 1e-7, 0.3)
    print(f"  y={y} r={r}: n_x = {v if v is None else f'{v:.5g}'}   (G_cl-G_q at 1e-7: {flo:+.4f}, at 0.3: {fhi:+.4f})  {time.time()-t:.0f}s", flush=True)
print(f"total {time.time()-T:.1f}s")
