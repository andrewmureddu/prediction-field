# Registered predictions, addendum F: exact readout, thermal loss, and the fragment family

Written 2026-11-11 ~05:20 UTC, before any code for this addendum existed and before any of the numbers below was
computed. Known before writing: everything in release 1.0 (gaussian-records-pfqm.md §§1–10), in particular the measured
chi'_Q = 0.769, chi'_S = 1.326 (QND, r = 0.5), chi'_Q = 0.769 under loss, the audit's root g = 0.5232, the audit's
heterodyne ratios 0.3738 and 0.3768, eta*_any = 0.03004 and eta*_empty = 0.01597 for vacuum loss.

Notation: c = cosh 2r, s = sinh 2r, L = log2((c+1)/(c−1)) = 2·log2(coth r), f = Gaussian entropy function (bits),
phi(x) = f(sqrt(c(c+x))) − f(sqrt(1+cx)) from addendum E, eps = 0.05 bits.

## Part 1. Exact readout (lines F1–F4)

These four were derived by hand before freezing (first-order algebra on 2×2 blocks). So, as in addendum E, the code
tests the algebra, not a forecast. I used the known numbers 0.769, 1.326, 0.5232 and 0.3738 to check the algebra while
deriving; those are not independent tests. The independent tests are the other r, the other angles, and the
all-coupling identities.

F1. Exact pointer gain, N = 1, all couplings. With G = g²:
      Delta_x(G) = 2·f( sqrt( c(c+G)/(1+cG) ) ) − f(c) − phi(G).
    Matches the covariance calculation within 1e-10 bits on 200 random (r, g), r in [0.1, 1.5], g in [0.01, 5].
    Its only root at r = 0.5 is g = 0.5232 (4 digits). KILL: mismatch above 1e-8.

F2. Weak-coupling coefficients in closed form. For homodyne readout of the quadrature x·cos(a) + p·sin(a) of one QND
    record, to first order in g²:
      chi_Q = (s²·cos²a / 4)·L·g²,     chi_S = ((c²·cos²a + sin²a) / 4)·L·g².
    For heterodyne: chi_Q = (s²/8)·L·g², chi_S = ((c²+1)/8)·L·g².
    So the weak-coupling law of result 1 is
      Delta = (c/4)·g²·[log2(1/g²) + log2(4e/c)] − K·L·g²,
    with K = (cosh 4r·cos²a + sin²a)/4 for homodyne and K = c²/4 for heterodyne.
    Test: each chi/g² at g = 1e-3 within 1e-4 (relative) of the formula, for r in {0.25, 0.5, 1, 1.5} and
    a in {0°, 30°, 60°, 90°} and heterodyne; and the full Delta formula within 1e-4 relative at g = 1e-3, tighter at
    g = 1e-4 (pointer and heterodyne). SNAP: any coefficient off by more than 1e-3 relative.

F3. The same for loss (loss fraction e, any homodyne angle):
      chi_Q = (s²/4)·L·e,   chi_S = ((c−1)²/4)·L·e,
      Delta = sinh²r·e·[log2(1/e) + log2(e_Euler/sinh²r) − 2c·log2(coth r)].
    The QND and loss chi_Q coefficients are therefore identical for every r (the "0.769 in both environments"
    regularity is exact). Same tests and thresholds as F2, at e = 1e-3 and 1e-4.

F4. The conjugate readout is exact removal. Reading p on every mode of a QND fragment F leaves Q–S in exactly the
    state it would have had if F had never interacted. So with the rest of the environment traced,
      T_p(F read) = I(Q:S) evaluated at record strength G_Fbar alone,
    and reading p on the whole environment restores T = 2·f(c), the pre-interaction value, at every coupling and
    every N. Consequently Delta_er = S(rho_QS) − [f(sqrt(c(c+G))) − f(c)] exactly: the shortfall from S(rho_QS)
    that killed G3 is exactly the entropy the back-action added to S. Test: 100 random cases (N up to 6, unequal
    couplings, random fragments, vacuum and thermal environments), agreement within 1e-10 bits. KILL: above 1e-8.

## Part 2. Thermal loss (lines T1–T4). Genuine forecasts.

Model: §6's beam-splitter environment with thermal environment modes (occupation nbar), fragments hold environment
modes without purifiers, as in G6. eta = fraction of its light S keeps. eta*_empty = largest eta with I(Q:S') ≤ eps
(nothing held); eta*_any = largest eta at which some division of the lost light gives delta ≤ eps. r = 0.5.

T1. eta*_empty rises with nbar (it must, by data processing: thermal loss is pure loss followed by added noise).
    First-order estimate I ≈ eta·s²·[L + log2((N'+1)/(N'−1))] / (2(c+N')), N' = eta·c + (1−eta)(2nbar+1), gives
      eta*_empty = 0.066, 0.097, 0.152 at nbar = 0.5, 1, 2.
    HOLD: each within 10%. SNAP: any outside 10%. KILL: not monotone (would indicate a bug).

T2. Thermal noise helps a loss environment screen, the opposite of QND (G6a): eta*_any strictly increases over
    nbar = 0, 0.5, 1, 2. KILL: it falls anywhere.

T3. Fragments keep buying about as much as at vacuum (where the ratio was 1.88): eta*_any / eta*_empty in
    [1.3, 2.2] at nbar = 0.5, 1, 2. And the window tilts as in G6b: at eta*_any the best fragment holds more than
    half the lost light, by a margin that grows with nbar. SNAP: ratio outside the band, or no tilt.
    KILL: ratio below 1.1 at any nbar (fragments useless).

T4. Entanglement breaking is nowhere near enough. The thermal-loss channel is entanglement-breaking for
    eta ≤ nbar/(1+nbar) = 1/3, 1/2, 2/3. Registered: eta*_any < nbar/(1+nbar) at all three nbar, and the B2
    statement survives: no division screens at eta = 0.5 for nbar ≤ 2. SNAP: either fails.

## Part 3. The fragment family (lines H1–H2). Genuine forecasts.

§8's thresholds minimise over a family (odd collisions, even collisions, first k). Exhaustive search over all
2^N − 2 fragments, mixed collisions, r = 0.5, the 12 values of lambda in §8.

H1. Fine collisions (g = 0.3, N = 12): the family minimum exceeds the exhaustive minimum by less than 1% at every
    lambda. KILL: more than 5% anywhere (then §8's N* could be materially overstated).

H2. Coarse collisions (g = 0.7, N = 10): the family is worse, because geometrically shrinking records cannot be
    balanced by alternation. Gap at most 10% everywhere, and more than 1% at lambda = 1. SNAP: otherwise.
