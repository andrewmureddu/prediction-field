"""
Addendum J independent spot-check. Imports none of this batch's code (nor gauss_core / copy_worth / own_purifier).
Different route: full interleaved (x, p) covariance of every mode, explicit symplectic beam splitters, symplectic
eigenvalues from the Hermitian matrix V^1/2 (i Omega) V^1/2, natural-log entropies converted at the end, bisection
thresholds and ternary-search minimisation.
"""
import time
import mpmath as mp

import sys
PART = sys.argv[1] if len(sys.argv) > 1 else "all"
T0 = time.time()
mp.mp.dps = 40
EPSB = mp.mpf("0.05") * mp.log(2)        # eps in nats


def sym_eigs(V):
    n = V.rows // 2
    Om = mp.zeros(2 * n)
    for k in range(n): Om[2 * k, 2 * k + 1] = 1; Om[2 * k + 1, 2 * k] = -1
    E, Q = mp.eigsy(V)
    Vh = Q * mp.diag([mp.sqrt(max(e, 0)) for e in E]) * Q.T
    Hm = Vh * (mp.j * Om) * Vh
    ev = mp.eighe(Hm, eigvals_only=True)
    pos = sorted(mp.re(e) for e in ev)[n:]
    return pos


def h(nu):
    a, b = (nu + 1) / 2, (nu - 1) / 2
    return a * mp.log(a) - (b * mp.log(b) if b > 0 else 0)


def Ssub(V, modes):
    ii = [2 * m + q for m in modes for q in (0, 1)]
    W = mp.matrix([[V[i, j] for j in ii] for i in ii])
    return mp.fsum(h(l) for l in sym_eigs(W))


def cmi(V, A, B, C): return Ssub(V, A + C) + Ssub(V, B + C) - Ssub(V, C) - Ssub(V, A + B + C)
def mi(V, A, B): return Ssub(V, A) + Ssub(V, B) - Ssub(V, A + B)


def bsm(n, i, j, tau):
    tau = min(max(tau, mp.mpf(0)), mp.mpf(1))
    M = mp.eye(2 * n); a, b = mp.sqrt(tau), mp.sqrt(1 - tau)
    for q in (0, 1):
        M[2 * i + q, 2 * i + q] = a; M[2 * j + q, 2 * j + q] = a
        M[2 * i + q, 2 * j + q] = b; M[2 * j + q, 2 * i + q] = -b
    return M


def two_mode(V, i, j, c):
    s = mp.sqrt(c * c - 1)
    for q, sg in ((0, 1), (1, -1)):
        V[2 * i + q, 2 * i + q] = c; V[2 * j + q, 2 * j + q] = c
        V[2 * i + q, 2 * j + q] = sg * s; V[2 * j + q, 2 * i + q] = sg * s


# ----------------------------------------------------------------- H model: Q S' F Fbar, noise on S'
def H_state(eta, x, nb, r):
    V = mp.eye(8); two_mode(V, 0, 1, mp.cosh(2 * r))
    wFb = (1 - x) * (1 - eta); t1 = 1 - wFb
    for (i, j, t) in ((1, 3, t1), (1, 2, eta / t1)):
        M = bsm(4, i, j, t); V = M * V * M.T
    nu = 2 * nb * (1 - eta)
    V[2, 2] += nu; V[3, 3] += nu
    return V


def ternary(fn, a, b, it=80):
    for _ in range(it):
        m1, m2 = a + (b - a) / 3, b - (b - a) / 3
        if fn(m1) < fn(m2): b = m2
        else: a = m1
    xm = (a + b) / 2
    return fn(xm), xm


def H_m(eta, nb, r, lo, hi):
    return ternary(lambda x: cmi(H_state(eta, x, nb, r), [0], [1], [2]), lo, hi)


def bisect(fn, a, b, it=70):
    fa = fn(a)
    for _ in range(it):
        m = (a + b) / 2; fm = fn(m)
        if (fm > 0) == (fa > 0): a, fa = m, fm
        else: b = m
    return (a + b) / 2


r = mp.mpf("0.5")
if PART in ("H", "all"):
  print("H model, r = 0.5")
  res = {}
  for nb in (mp.mpf(0), mp.mpf("1e-12"), mp.mpf("1e-10")):
      e0 = bisect(lambda e: mi(H_state(e, 0, nb, r), [0], [1]) - EPSB, mp.mpf("0.005"), mp.mpf("0.03"))
      ea = bisect(lambda e: H_m(e, nb, r, mp.mpf("0.45"), mp.mpf("0.55"))[0] - EPSB, mp.mpf("0.02"), mp.mpf("0.05"))
      G = ea / e0 - 1
      res[nb] = G
      print(f"  nbar {mp.nstr(nb, 2)}: eta*_empty {mp.nstr(e0, 14)}  eta*_any {mp.nstr(ea, 14)}  G {mp.nstr(G, 14)}   [{time.time() - T0:.0f}s]")
  D12, D10 = res[0] - res[mp.mpf("1e-12")], res[0] - res[mp.mpf("1e-10")]
  L12, L10 = mp.log(mp.mpf(10) ** 12), mp.log(mp.mpf(10) ** 10)
  A = (D12 / mp.mpf("1e-12") - D10 / mp.mpf("1e-10")) / (L12 - L10)
  print(f"  D(1e-12) {mp.nstr(D12, 10)}, D(1e-10) {mp.nstr(D10, 10)};  two-point A = {mp.nstr(A, 8)}  (onsets.py: fit 57.742 over 1e-12..1e-8)")

# ----------------------------------------------------------------- I model
def I_state(eta, x, y, nb, r):
    V = mp.eye(14); two_mode(V, 0, 1, mp.cosh(2 * r))
    two_mode(V, 2, 4, 2 * nb + 1); two_mode(V, 3, 5, 2 * nb + 1)
    t1 = 1 - (1 - x) * (1 - eta)
    for (i, j, t) in ((1, 3, t1), (1, 2, eta / t1), (4, 6, y)):
        M = bsm(7, i, j, t); V = M * V * M.T
    return V


if PART in ("I", "all"):
  print("I model, F last, nbar = 1, r = 0.5")
  nb = mp.mpf(1)
  e0 = bisect(lambda e: mi(I_state(e, 0, 0, nb, r), [0], [1]) - EPSB, mp.mpf("0.05"), mp.mpf("0.15"))
  i0 = mi(I_state(e0, 0, 0, nb, r), [0], [1])
  print(f"  eta*_empty {mp.nstr(e0, 12)}")
  for ys in ("0.002", "0.005"):
      y = mp.mpf(ys)
      f = lambda s: (cmi(I_state(e0, mp.e ** s, y, nb, r), [0], [1], [2, 4]) - i0)
      grid = [(f(mp.mpf(s)), s) for s in range(-60, 1, 3)]
      v, s0 = min(grid)
      v, sm = ternary(f, mp.mpf(s0 - 3), mp.mpf(s0 + 3), it=70)
      print(f"  y {ys}: gain {mp.nstr(-v / mp.log(2), 8)} bits  x* {mp.nstr(mp.e ** sm, 6)}   [{time.time() - T0:.0f}s]")

# ----------------------------------------------------------------- large nbar
if PART in ("big", "all"):
  print("H model, large nbar")
  for rr, nbv, lo, hi in (("0.5", 10000, "0.99", "0.99999"), ("0.25", 1000, "0.99", "0.9999")):
      rq = mp.mpf(rr); nbm = mp.mpf(nbv)
      e0 = bisect(lambda e: mi(H_state(e, 0, nbm, rq), [0], [1]) - EPSB, mp.mpf(lo), mp.mpf(hi))

      def mfun(e):
          vals = [(cmi(H_state(e, mp.mpf(k) / 40, nbm, rq), [0], [1], [2]), k) for k in range(1, 41)]
          v, k = min(vals)
          if k == 40: return v, mp.mpf(1)
          v, xm = ternary(lambda x: cmi(H_state(e, x, nbm, rq), [0], [1], [2]), mp.mpf(max(k - 1, 0)) / 40 + mp.mpf("1e-9"),
                          mp.mpf(k + 1) / 40, it=50)
          return v, xm
      ea = bisect(lambda e: mfun(e)[0] - EPSB, e0, mp.mpf(hi), it=60)
      v, xs = mfun(ea)
      print(f"  r {rr}, nbar {nbv}: eta*_empty {mp.nstr(e0, 12)}  eta*_any {mp.nstr(ea, 14)}  G {mp.nstr(ea / e0 - 1, 6)}  x* {mp.nstr(xs, 5)}   [{time.time() - T0:.0f}s]")
print(f"[total {time.time() - T0:.0f}s]")
