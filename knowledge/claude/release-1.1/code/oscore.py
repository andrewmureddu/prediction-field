"""Batch O scoring: O0a-O0c, O1-O5. Prints every scored number."""
import math, time
import ocore as o

T0 = time.time()
def gains(y, nb, r=0.5, kinds=("q", "pair", "het", "bell")):
    out = {}
    for k in kinds:
        t = time.time(); out[k] = o.gain(k, y, nb, r); out[k]["t"] = time.time() - t
    return out

def show(tag, d):
    s = "  ".join(f"G_{k}={v['G']:.6f}(x={v['x']:.4g}" + (f",c={v['c']:.4f}" if v['c'] else "") + ")" for k, v in d.items())
    print(tag, s, flush=True)

pair_ge_bell = []
def track(d):
    if "pair" in d and "bell" in d: pair_ge_bell.append(d["pair"]["G"] - d["bell"]["G"])

print("=== O0a: N's values at (n=1, y=1), r=0.5 ===")
d = gains(1, 1.0, kinds=("bell", "q", "het", "pair")); show("(1,1)", d); track(d)
for k, ref in (("bell", 5.02490), ("q", 2.15592), ("het", 0.083)):
    print(f"  {k}: {d[k]['G']:.6f} vs N {ref}  rel {abs(d[k]['G']/ref-1):.2e}")
D11 = d

print("=== O0b: n = 1e-8, y = 1 ===")
d = gains(1, 1e-8, kinds=("q", "pair", "het", "bell")); show("(1e-8,1)", d); track(d)
print(f"  q {d['q']['G']:.6f} vs 0.881 rel {abs(d['q']['G']/0.881-1):.3e};  pair {d['pair']['G']:.6f}, het {d['het']['G']:.6f} vs 0.0334 rel {abs(d['pair']['G']/0.0334-1):.3e}, {abs(d['het']['G']/0.0334-1):.3e}")

print("=== O1: y = 1, r = 0.5, crossover scan ===")
NG = [1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1]
diff = {}
for nb in NG:
    d = gains(1, nb); show(f"n={nb:g}", d); track(d)
    gcl = max(d["pair"]["G"], d["het"]["G"])
    diff[nb] = gcl - d["q"]["G"]
    print(f"   G_cl={gcl:.6f}  G_cl-G_q={diff[nb]:+.6f}", flush=True)
    if nb == 0.1: D01 = d
signs = [diff[nb] > 0 for nb in NG]
nchg = sum(1 for i in range(len(NG) - 1) if signs[i] != signs[i + 1])
print("  sign changes on grid:", nchg, signs)
def F(lnb):
    nb = math.exp(lnb)
    return max(o.gain("pair", 1, nb)["G"], o.gain("het", 1, nb)["G"]) - o.gain("q", 1, nb)["G"]
if nchg >= 1:
    i = next(i for i in range(len(NG) - 1) if signs[i] != signs[i + 1])
    lx = o.bisect(F, math.log(NG[i]), math.log(NG[i + 1]), 1e-5)
    print(f"  n_x(y=1) = {math.exp(lx):.6g}", flush=True)
    dx = gains(1, math.exp(lx)); show("  at n_x", dx); track(dx)

print("=== O2: n = 1, y = 0.02, r = 0.5 ===")
d = gains(0.02, 1.0); show("(1,0.02)", d); track(d)
gcl = max(d["pair"]["G"], d["het"]["G"])
print(f"  G_cl/G_q = {gcl / d['q']['G'] if d['q']['G'] > 0 else float('inf'):.4f}")

print("=== O3: r = 1 ===")
for nb in (0.1, 1.0):
    d = gains(1, nb, r=1.0); show(f"r=1 (n={nb},1)", d); track(d)
    gcl = max(d["pair"]["G"], d["het"]["G"])
    print(f"  G_cl={gcl:.6f} G_q={d['q']['G']:.6f}  record wins: {gcl > d['q']['G']}")

print("=== O4: r = 0.25, (1,1) ===")
d = gains(1, 1.0, r=0.25); show("r=0.25 (1,1)", d); track(d)
gcl = max(d["pair"]["G"], d["het"]["G"])
print(f"  G_cl={gcl:.6f} G_q={d['q']['G']:.6f}  rel (G_q-G_cl)/G_cl = {(d['q']['G']-gcl)/gcl if gcl>0 else float('inf'):+.4f}")

print("=== O5: pair vs bell at y = 1 ===")
for tag, dd in (("(1,1)", D11), ("(0.1,1)", D01)):
    print(f"  {tag}: G_pair={dd['pair']['G']:.6f} c*={dd['pair']['c']:.5f} G_bell={dd['bell']['G']:.6f}  ratio-1 = {dd['pair']['G']/dd['bell']['G']-1:+.5f}")

print("=== O0c: min(G_pair - G_bell) over all points:", f"{min(pair_ge_bell):+.3e}", f"(n={len(pair_ge_bell)})")
print(f"total {time.time()-T0:.1f}s")
