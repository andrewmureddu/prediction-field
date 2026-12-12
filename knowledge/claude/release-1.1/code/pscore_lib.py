"""Batch P scoring: the vacuum sliver's edges as y -> 0 (I model, r = 0.5).
Predictions: claude/predictions_gauss_p.md (sha256 c3918494a41eb3fe..., frozen 2026-11-24 03:50:22 UTC).
Uses ocore.py (batch O) unchanged."""
import math, time
import ocore as o

R = 0.5


def Gcl(y, nb):
    return max(o.gain("pair", y, nb, R)["G"], o.gain("het", y, nb, R)["G"])


def Gq(y, nb):
    return o.gain("q", y, nb, R)["G"]


def Fdiff(y, nb):
    return Gcl(y, nb) - Gq(y, nb)


def nx(y, lo, hi):
    F = lambda l: Fdiff(y, math.exp(l))
    return math.exp(o.bisect(F, math.log(lo), math.log(hi), 1e-4))


def qsign(nb, y=0.0):
    e0 = o.eta_empty(nb, R)
    return o.m_kind("q", e0 * (1 + 1e-6), y, nb, R)[0] - o.EPS


def hsign(nb):
    e0 = o.eta_empty(nb, R)
    return o.m_kind("het", e0 * (1 + 1e-6), 0.0, nb, R)[0] - o.EPS


