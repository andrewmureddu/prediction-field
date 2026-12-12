"""Verbatim build/delta/I0 from the project file claude/own_purifier.py (addendum I), for check J0b."""
import numpy as np
from gauss_core import tmsv, idx, bs, CMI, I

R0 = 0.5


def build(eta, x, y, nb, r=R0, order="last"):
    wF = x * (1 - eta); wFb = (1 - x) * (1 - eta)
    V = np.eye(14)
    V[:4, :4] = tmsv(np.cosh(2 * r))
    for e, rr in ((2, 4), (3, 5)):
        ii = idx([e, rr]); V[np.ix_(ii, ii)] = tmsv(2 * nb + 1)
    first, second, wfirst = ((3, 2, wFb) if order == "last" else (2, 3, wF))
    t1 = 1 - wfirst
    M = bs(7, 1, first, t1); V = M @ V @ M.T
    M = bs(7, 1, second, eta / t1 if t1 > 0 else 1.0); V = M @ V @ M.T
    M = bs(7, 4, 6, y); V = M @ V @ M.T
    return V


def delta(eta, x, y, nb, r=R0, order="last"): return CMI(build(eta, x, y, nb, r, order), [0], [1], [2, 4])
def I0(eta, nb, r=R0): return I(build(eta, 0.0, 0.0, nb, r), [0], [1])
