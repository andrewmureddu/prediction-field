"""Batch Q core: single-homodyne key readout, plus helpers for n_q0(r) and n_x(y; r).
Predictions: claude/predictions_gauss_q.md (sha256 6eb5fb778e47966c..., frozen 2026-11-24 07:50:31 UTC).
Imports ocore.py (batch O) unchanged.

hom: homodyne of x_F cos(th) - x_R sin(th), th in (-pi/2, pi/2]; rank-1 update of the X block of (Q, S').
homp: the same on the P block (diagnostic: should equal hom by the x <-> p pairing).
"""
import math
import numpy as np
import ocore as o

TG = [-math.pi / 2 + math.pi * (i + 1) / 49 for i in range(49)]  # (-pi/2, pi/2]


def d_hom_th(st, th, block="x"):
    v = np.array([math.cos(th), -math.sin(th)])
    if block == "x":
        cx = st.Cx @ v
        Xc = st.XA - np.outer(cx, cx) / (v @ st.XB @ v)
        return o.mi2(Xc.tolist(), st.PA.tolist())
    cp = st.Cp @ v
    Pc = st.PA - np.outer(cp, cp) / (v @ st.PB @ v)
    return o.mi2(st.XA.tolist(), Pc.tolist())


def d_hom(eta, x, y, nb, r, block="x"):
    if x <= 0: return o.I0(eta, nb, r), 0.0
    st = o.State(eta, x, y, nb, r)
    v, th = o.gridmin(lambda t: d_hom_th(st, t, block), TG, 1e-6)
    return v, th


def m_hom(eta, y, nb, r, block="x"):
    memo = {}
    def f(x):
        if x not in memo: memo[x] = d_hom(eta, x, y, nb, r, block)
        return memo[x][0]
    v, xm = o.gridmin(f, o.XG, 1e-7)
    th = memo[xm][1] if xm in memo else d_hom(eta, xm, y, nb, r, block)[1]
    return v, xm, th


def gain_hom(y, nb, r=0.5, rtol=1e-8, block="x"):
    e0 = o.eta_empty(nb, r)
    m0 = m_hom(e0, y, nb, r, block)
    if m0[0] >= o.EPS - 1e-13:
        return dict(G=0.0, e0=e0, es=e0, x=m0[1], th=m0[2], m0=m0[0])
    mf = lambda e: m_hom(e, y, nb, r, block)[0]
    a = e0; b = e0
    while True:
        b = b + (1 - b) / 3
        if mf(b) > o.EPS or b > 1 - 1e-9: break
        a = b
    es = o.bisect(lambda e: mf(e) - o.EPS, a, b, rtol * e0)
    mm = m_hom(es * (1 - 1e-9), y, nb, r, block)
    return dict(G=es / e0 - 1, e0=e0, es=es, x=mm[1], th=mm[2], m0=m0[0])


def qsign(nb, r, y=0.0):
    e0 = o.eta_empty(nb, r)
    return o.m_kind("q", e0 * (1 + 1e-6), y, nb, r)[0] - o.EPS


def nq0(r, grid):
    """scan qsign on a log grid, then bisect in ln n at each sign change. Returns (signs, roots)."""
    s = [qsign(n, r) for n in grid]
    roots = []
    for i in range(len(grid) - 1):
        if (s[i] < 0) != (s[i + 1] < 0):
            l = o.bisect(lambda t: qsign(math.exp(t), r), math.log(grid[i]), math.log(grid[i + 1]), 1e-6)
            roots.append(math.exp(l))
    return s, roots


def Gcl(y, nb, r):
    return max(o.gain("pair", y, nb, r)["G"], o.gain("het", y, nb, r)["G"])


def Gq(y, nb, r):
    return o.gain("q", y, nb, r)["G"]


def Fdiff(y, nb, r, with_hom=False):
    gc = Gcl(y, nb, r)
    if with_hom: gc = max(gc, gain_hom(y, nb, r)["G"])
    return gc - Gq(y, nb, r)


def nx(y, r, lo, hi, with_hom=False):
    F = lambda l: Fdiff(y, math.exp(l), r, with_hom)
    return math.exp(o.bisect(F, math.log(lo), math.log(hi), 1e-4))
