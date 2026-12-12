"""Batch Q diagnostics (UNREGISTERED; written after Q1-Q5 were scored). Usage: python3 qdiag.py <section>
sections: d1 (hom vs pair vs bell vs q at n=1 across y), d2 (x vs p homodyne), d3 (n_q0 across more r),
          d4 (n_x(y) at r=0.5 with hom added), d5 (n_x(0.01) at r=1 with hom added)"""
import sys, math, time
import ocore as o
import qcore as q

t0 = time.time()
sec = sys.argv[1]
NGRID = [1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10, 20, 50, 100]

if sec == "d1":
    print("== D1: n = 1, r = 0.5: readouts across y ==")
    for y in (0.001, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25):
        h = q.gain_hom(y, 1.0, 0.5, rtol=1e-11)
        p = o.gain("pair", y, 1.0, 0.5); b = o.gain("bell", y, 1.0, 0.5); gq = o.gain("q", y, 1.0, 0.5)
        print(f"  y={y}: G_hom={h['G']:.5e} (G/y={h['G']/y:.3f}, c*={math.tan(h['th']):.3f}, x*={h['x']:.3f})  "
              f"G_pair={p['G']:.5e} (c*={p['c']:.3f})  G_bell={b['G']:.5e}  G_q={gq['G']:.5e}   ({time.time()-t0:.0f}s)", flush=True)

elif sec == "d2":
    print("== D2: x- vs p-homodyne ==")
    for (y, n) in ((0.005, 1.0), (1.0, 1.0), (0.25, 1.0)):
        hx = q.gain_hom(y, n, 0.5); hp = q.gain_hom(y, n, 0.5, block="p")
        print(f"  (n={n}, y={y}): x-hom {hx['G']:.8f} th={hx['th']:.5f}; p-hom {hp['G']:.8f} th={hp['th']:.5f}")

elif sec == "d3":
    print("== D3: n_q0(r) across r, against sinh^2 r ==")
    for r in (0.1, 0.25, 0.375, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0):
        s, roots = q.nq0(r, NGRID)
        sh = math.sinh(r) ** 2
        txt = ", ".join(f"{x:.6g}" for x in roots)
        print(f"  r={r}: roots=[{txt}]  sinh^2 r={sh:.4f}  ratio={roots[-1]/sh if roots else float('nan'):.4f}   ({time.time()-t0:.0f}s)", flush=True)

elif sec == "d4":
    print("== D4: n_x(y) at r = 0.5 with the single homodyne added to G_cl ==")
    for y in (1.0, 0.1, 0.01, 0.001):
        G = [1e-4, 1e-3, 0.003, 0.01, 0.02, 0.03, 0.05, 0.07, 0.0862]
        vals = [q.Fdiff(y, n, 0.5, with_hom=True) for n in G]
        ch = [i for i in range(len(G) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
        out = [q.nx(y, 0.5, G[i], G[i + 1], with_hom=True) for i in ch]
        print(f"  y={y}: diffs " + " ".join(f"{n:g}:{v:+.3e}" for n, v in zip(G, vals)))
        print(f"     crossovers (with hom) = {[f'{x:.5g}' for x in out]}   ({time.time()-t0:.0f}s)", flush=True)

elif sec == "d5":
    print("== D5: r = 1, y = 0.01, with hom ==")
    G = [0.003, 0.01, 0.02, 0.03, 0.05]
    vals = [q.Fdiff(0.01, n, 1.0, with_hom=True) for n in G]
    print("  diffs " + " ".join(f"{n:g}:{v:+.3e}" for n, v in zip(G, vals)))
    ch = [i for i in range(len(G) - 1) if (vals[i] > 0) != (vals[i + 1] > 0)]
    print(f"  crossovers = {[f'{q.nx(0.01, 1.0, G[i], G[i+1], with_hom=True):.5g}' for i in ch]}")
    for n in (0.01, 0.03):
        print(f"  n={n}: G_hom={q.gain_hom(0.01, n, 1.0)['G']:.5f}")

print(f"[{sec} done in {time.time()-t0:.1f}s]")
