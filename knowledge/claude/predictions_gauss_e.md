# Registered predictions, addendum E: an exact closed form for the Gaussian screening defect

Written 2026-10-11 ~02:00 UTC (Oct 12), before any symbolic derivation. Known before writing: the numerical table in
§9 of gaussian-records-pfqm.md, i.e. G·δ_bal / [log2(e)(c − 1/c)] = 1 − κ(r)/G + … with measured (1 − ratio)·G of
about 0.668, 0.879, 1.92, 5.05, 13.6, 36.9 at r = 0.05, 0.5, 1, 1.5, 2, 2.5 (c = cosh 2r).

Model: QND records, Q–S two-mode squeezed (c = cosh 2r, s = sinh 2r), fragment F and complement F̄ each reduced to one
collective mode of strength G_F, G_F̄ (exact by C2).

E1. Exact form. After the gate the covariance has no x–p cross terms, so every symplectic eigenvalue is the square root
    of an eigenvalue of X·P for the relevant x- and p-blocks. δ(F) = S(QF) + S(SF) − S(F) − S(F̄) (purity) is then a
    finite expression in c, G_F, G_F̄ with square roots only. It matches the covariance code within 1e-11 bits on a
    grid of 200 random (r, G_F, G_F̄). KILL: any mismatch above 1e-9 (an algebra error).
E2. Single-mode pieces. ν_F = √(1 + c·G_F), and the two-mode blocks have det X·P = c(c + G_F) for QF and
    c(c + G_F̄) for SF.
E3. Leading term. Expanding at large G_F, G_F̄ gives log2(e)·(c − 1/c)/2 · (1/G_F + 1/G_F̄), confirming §9 analytically.
E4. The correction (conjecture from a 4-point mental fit to the known table, tested here by the exact series):
    at the balanced split, G·δ_bal = log2(e)(c − 1/c)·[1 − κ/G + O(1/G²)] with **κ = c/2 + 1/(6c)**.
    SNAP: the series gives any other κ(c).
