# reconstruction of the unregistered step-size study (bisection tol 1e-9): exec the definitions of indep_l.py (before its first print), vary h
src = open("indep_l.py").read().split('print("== H model")')[0]
exec(src)
for h in (1e-6, 1e-7, 1e-8, 1e-9):
    nbc = bisect(lambda nb: Hslope(nb, 0.5, h=h), 0.05, 0.3, 1e-9)
    print(h, nbc, Hslope(0, 1.0, h=h))
