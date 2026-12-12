"""Batch AC diagnostics, part 2 (unregistered, after scoring).
D4: is the SC threshold exactly n + 1/2 = rho_c N' + 1/(4 t N') at every r?  (D1 found d3,SC = 0 to 1e-55)
D5: rational identification of d3 at eps = 2 (k = 1/2) and eps -> 0 limits.
"""
from fractions import Fraction
import mpmath as mp
import wcore as W, xcore as X, accore as A
mp.mp.dps = 80
print("== D4: SC threshold vs rho_c N' + 1/(4tN') - 1/2 at small and moderate r")
for eps in ("0.05", "1", "5"):
    t = 1 + mp.power(2, -mp.mpf(eps) / 2)
    for r in ("0.3", "0.6", "1", "2", "4"):
        Np = X.N_of(r) + mp.mpf(1) / 2
        guess = X.rho_c(eps) * Np + 1 / (4 * t * Np) - mp.mpf(1) / 2
        try:
            n = X.threshold("q", r, eps, model="SC", lo=max(guess * mp.mpf("0.5"), mp.mpf("1e-30")) if guess > 0 else mp.mpf("1e-12"), hi=abs(guess) * 2 + 1)
            print(f"  eps={eps} r={r}: n_SC = {mp.nstr(n, 20)}  formula = {mp.nstr(guess, 20)}  diff = {mp.nstr(n - guess, 3)}")
        except Exception as ex:
            print(f"  eps={eps} r={r}: {ex}  (formula {mp.nstr(guess, 12)})")
print("== D5: d3 rationals")
def d3(model, eps):
    v = {}
    for r in (7, 8):
        n = A.thr(model, r, eps); e, Np = A.e_resid(n, r, eps, model); v[r] = (Np, Np * e)
    (Na, a), (Nb, b) = v[7], v[8]
    return (Nb ** 2 * b - Na ** 2 * a) / (Nb ** 2 - Na ** 2)
for model in ("Q", "het"):
    for eps in ("2", "1e-10"):
        x = d3(model, eps)
        fr = Fraction(str(mp.nstr(x, 15))).limit_denominator(200000)
        print(f"  {model} eps={eps}: d3 = {mp.nstr(x, 16)}  ~ {fr}  ({mp.nstr(mp.mpf(fr.numerator)/fr.denominator - x, 3)})")
