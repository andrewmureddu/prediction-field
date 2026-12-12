"""Batch Y scoring: the quantum region's edge across r under J records.
Predictions: claude/predictions_gauss_y.md (sha256 40037a3d48d6d312..., frozen 2026-12-02 03:49:32 UTC).
Uses ocore.py, qcore.py (byte-exact against release-1.1 hashes) and vcore.py (batch V), unchanged.
Usage: python3 yscore.py <section>   sections: y0a y0b1 y0b2 y0b3 y0c y0d y1 y2 y3 y4 y5
"""
import sys, time, math
import ocore as o, qcore as q, vcore as v

T0 = time.time()
def say(*a):
    print(*a, f"[{time.time() - T0:.0f}s]", flush=True)

sec = sys.argv[1]
print(f"######## {sec}  (start {time.strftime('%H:%M:%S', time.gmtime())} UTC)", flush=True)

if sec == "y0a":
    m, z, G, es = v.margin(0.01, 0.0335, 0.5)
    say(f"Y0a margin(0.01, 0.0335, r=0.5) = {m:+.6e}  (V: +1.7626e-04)  diff {m - 1.7626e-4:+.2e}  Gq = {G:.6e}")
    say("   ", v.fmt(z))
    say("Y0a", "PASS" if abs(m - 1.7626e-4) <= 2e-7 else "FAIL")

elif sec in ("y0b1", "y0b2", "y0b3"):
    y, r, lo, hi, ref = {"y0b1": (1.0, 1.0, 0.0018, 0.0024, 0.00207),
                         "y0b2": (1.0, 0.25, 0.006, 0.008, 0.00700),
                         "y0b3": (0.01, 1.0, 0.040, 0.053, 0.0466)}[sec]
    flo = q.Fdiff(y, lo, r); fhi = q.Fdiff(y, hi, r)
    say(f"  Fdiff(lo={lo}) = {flo:+.6e}  Fdiff(hi={hi}) = {fhi:+.6e}")
    n = q.nx(y, r, lo, hi)
    say(f"{sec.upper()} old-set n_x(y={y}, r={r}) = {n:.6f}  ref {ref}  rel {n / ref - 1:+.4%}  ",
        "PASS" if abs(n / ref - 1) <= 0.005 else "FAIL")

elif sec == "y0c":
    s, roots = q.nq0(0.25, [0.012, 0.016, 0.018, 0.020, 0.024])
    say(f"  signs {['%+.3e' % t for t in s]}")
    say(f"Y0c n_q0(0.25) roots = {roots}  ", "PASS" if len(roots) == 1 and abs(roots[0] - 0.0192) <= 2e-4 else "FAIL")

elif sec == "y0d":
    for r in (1.0, 0.25):
        e0 = o.eta_empty(0.0, r)
        st = o.State(e0, 1.0, 1.0, 0.0, r)
        ds = [v.d_J(st, k, k, 0.0, 1.0) for k in (0.0, 0.3, 0.7, 1.0)]
        sp = max(ds) - min(ds)
        say(f"Y0d r = {r}: delta(k = 0, 0.3, 0.7, 1) = {['%.15f' % d for d in ds]}  spread {sp:.2e}  ",
            "PASS" if sp <= 1e-12 else "FAIL", f"| k = 1.5: {v.d_J(st, 1.5, 1.5, 0.0, 1.0):.6f}")

elif sec in ("y1", "y2", "y3", "y4"):
    y, r, grid = {"y1": (1.0, 1.0, [0.0012, 0.0016, 0.0019, 0.0021, 0.0023]),
                  "y2": (0.01, 1.0, [0.036, 0.040, 0.044, 0.0475, 0.050]),
                  "y3": (1.0, 0.25, [0.0050, 0.0060, 0.0066, 0.0071, 0.0075]),
                  "y4": (0.01, 0.25, [0.006, 0.009, 0.012, 0.015, 0.018, 0.0195])}[sec]
    n, z = v.nx_J(y, grid, r, log=say)
    say(f"{sec.upper()} n_x^J(y = {y}; r = {r}) = {n}")
    if n is not None: say("   optimum at the root:", v.fmt(z))

elif sec == "y5":
    gb = o.gain("bell", 1.0, 1.0, 1.0)
    say(f"  G_bell(1, 1; r = 1) = {gb['G']:.8f}  x = {gb['x']}")
    gj = v.gain_J(1.0, 1.0, 1.0, log=lambda *a: None)
    say(f"  G_J(1, 1; r = 1) = {gj['G']:.8f}  d just below = {gj['d']:.10f}")
    say("   ", v.fmt(gj["z"]))
    for f, d in gj["above"]:
        say(f"   sup check eta*(1 + {f:g}): min delta = {d:.10f}  {'ok' if d > o.EPS else 'BELOW EPS'}")
    say(f"Y5 G_J/G_bell(1, 1; r = 1) = {gj['G'] / gb['G']:.6f}")

print(f"[{sec} done in {time.time() - T0:.1f}s]", flush=True)
