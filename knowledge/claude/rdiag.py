"""Batch R diagnostics (UNREGISTERED; written after R1-R3 were scored). Usage: python3 rdiag.py <D1|D2|D3>"""
import sys, time, math
import ocore as o
import qcore as q
import rcore as R

sec = sys.argv[1]; T0 = time.time()
pr = lambda *a: print(*a, flush=True)
pr(f"=== rdiag {sec} (unregistered) start {time.strftime('%H:%M:%S', time.gmtime())} UTC ===")
lg = lambda a, b, n: [math.exp(math.log(a) + (math.log(b) - math.log(a)) * i / (n - 1)) for i in range(n)]

if sec == "D1":   # the small-r end
    rm = R.r_min()
    pr(f"r_min = {rm:.8f}")
    for r in (0.0500, 0.0505, 0.051, 0.0525, 0.055, 0.06, 0.07, 0.08, 0.1, 0.15):
        s, roots = q.nq0(r, lg(1e-9, 1.0, 37))
        N = math.sinh(r) ** 2
        if roots:
            e0 = o.eta_empty(roots[0], r)
            pr(f"r = {r:.4f}  (r/r_min = {r/rm:.4f})  sinh^2 r = {N:.6e}  roots = {[f'{x:.6e}' for x in roots]}  ratio = {roots[0]/N:.5f}  eta*_empty = {e0:.6f}  2h(N)/eps = {2*R.h(N)/o.EPS:.5f}")
        else:
            pr(f"r = {r:.4f}  no sign change; signs at ends {s[0]:+.3e} {s[-1]:+.3e}")

elif sec == "D2":  # the large-r end
    for r in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0):
        N = math.sinh(r) ** 2
        s, roots = q.nq0(r, lg(0.1 * N, 2.0 * N, 12))
        pr(f"r = {r}: N = {N:.4f}  roots = {roots}  ratio = {roots[0]/N if roots else float('nan'):.6f}  1/2 - ratio = {0.5 - roots[0]/N if roots else float('nan'):.6f}")

elif sec == "D3":  # weak-homodyne limit across n
    for nb in (0.05, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0):
        w = R.weak_limit(nb, 0.5)
        pr(f"nb = {nb}: lim G_hom/y = {w['lim']:.6f}  kappa* = {w['kappa']:.5f}  x* = {w['x']:.4f}  a = {w['a']:+.4e}")

pr(f"=== {sec} done in {time.time() - T0:.1f} s ===")

if sec == "D2b":  # slope route at large r (cross-check of the scan's eta*_empty(1+1e-6) offset)
    for r in (1.0, 2.0, 3.0, 4.0, 5.0):
        N = math.sinh(r) ** 2
        ns = R.nq0_slope(r, 0.3 * N, 0.7 * N)
        pr(f"r = {r}: n_q0 (slope zero) = {ns:.6f}  ratio = {ns / N:.6f}")
    pr(f"=== D2b done in {time.time() - T0:.1f} s ===")
