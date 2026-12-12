"""Batch V diagnostics (UNREGISTERED; written after V1-V4 were scored).
Usage: python3 vdiag.py [d1 nb | d2 | d3 y lo hi... ]"""
import math, sys, time
import ocore as o
import qcore as q
import vcore as V

R0 = 0.5
T0 = time.time()
def log(s): print(s, flush=True)

which = sys.argv[1]
log(f"vdiag.py {' '.join(sys.argv[1:])}  start {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
if which == "d1":       # G_J / G_bell at y = 1
    nb = float(sys.argv[2])
    gb = o.gain("bell", 1.0, nb, R0)
    gj = V.gain_J(1.0, nb, R0, lo=gb["es"] * (1 - 1e-7), log=lambda s: None)
    ok = all(d > o.EPS for f, d in gj["above"])
    log(f"D1 nb = {nb}: G_bell = {gb['G']:.8f}  G_J = {gj['G']:.8f}  ratio = {gj['G']/gb['G']:.6f}  sup-check {'ok' if ok else 'FAILED'}")
    log(f"   optimum: {V.fmt(gj['z'])}")
elif which == "d2":     # old record set (pair, het, hom) at y = 1e-4
    y = 1e-4
    for nb in (0.078, 0.080, 0.082, 0.084):
        log(f"   nb = {nb}: Fdiff(pair/het/hom) = {q.Fdiff(y, nb, R0, with_hom=True):+.6e}")
    nx = q.nx(y, R0, 0.078, 0.0862, with_hom=True)
    log(f"D2 n_x(1e-4) with pair, het, hom = {nx:.6f}")
elif which == "d3":     # n_x^J at further y
    y = float(sys.argv[2]); grid = [float(t) for t in sys.argv[3:]]
    nx, z = V.nx_J(y, grid, R0, log=lambda s: None)
    log(f"D3 n_x^J({y}) = {nx}   optimum {V.fmt(z)}")
log(f"done in {time.time()-T0:.1f} s")
