# Registered predictions, addendum J: onsets at the vacuum, and the best share at high noise

Written 2026-11-21 (about 03:55 UTC; 22:55 ET on 20 November), before any code for this addendum existed and before
any of the numbers below was computed. Author: Claude (Anthropic). Human-in-the-loop: Andrew Mureddu (compute).

Known before writing: release 1.0 and addenda F, G, H and I, in particular:
- H (S'-only model, r = 0.5, eps = 0.05): G(0) = 0.8814; G = 0.855, 0.821, 0.747, 0.635, 0.474 at
  nbar = 1e-4, 3e-4, 1e-3, 3e-3, 1e-2; local log-slopes of the drop G(0) - G: 0.75, 0.67, 0.55, 0.42.
  Best share x* -> 0.499 as nbar -> 0. Large nbar: eta*_empty = 0.4173, 0.8717 at nbar = 10, 100; G(100) = 0.0025,
  q(10..100) = 0.715; x* = 0.209, 0.884 at nbar = 10, 100; w* = x*(1 - eta*) = 0.121, 0.113, 0.112 at
  nbar = 10, 50, 100, which H's E2 read as "levels off near 0.11".
- I (light plus share y of own purifier, F-last order, r = 0.5): eta*_empty = 0.0651, 0.0954, 0.1486 at
  nbar = 0.5, 1, 2. E3: at eta*_empty the gain eps - m is zero to 4 decimals for y <= 1e-3, 4-11e-6 at y = 0.01 and
  5-9e-4 at y = 0.03. Best light share at y = 0.02 about 0.01.
No other value of the quantities below has been computed.

## The questions

1. H's onset: as nbar -> 0, how does the drop D(nbar) = G(0) - G(nbar) vanish (sqrt, nu log nu, other)?
2. I's onset: at eta*_empty, is there a true threshold y0 > 0 below which a purifier share gives no gain, or does
   the gain switch on at y = 0+ with some non-analytic law?
3. Does the best absolute share w* tend to a constant at large nbar, and what does the best fragment do there?

## The mechanism I am betting on (written before computing)

Near the vacuum, entropies of Gaussian states are non-analytic: with t = (lambda - 1)/2 for a symplectic eigenvalue
lambda, g = (1 + t) log(1 + t) - t log t ~ t + t ln(1/t). So whenever a symplectic eigenvalue that is exactly 1
(a "vacuum normal mode") is lifted linearly by a small parameter p, the entropy gains a term proportional to
p ln(1/p) with infinite slope.

- H: in vacuum, Q S' F Fbar is pure and S's light is split passively, so QS', S'F and QS'F each have exactly one
  non-trivial symplectic eigenvalue, the others equal to 1. Noise nu on S' lifts one of the unit eigenvalues
  linearly, t ~ alpha nu, in S(QS'), S(S'F) and S(QS'F). QF and F are untouched. Hence I0 and delta both acquire
  nu ln(1/nu) terms, the thresholds move by nu ln(1/nu), and D(nbar) ~ A nbar ln(1/nbar) + B nbar.
  The coefficient follows from the first-order lifts alpha and the eta-derivatives of I0 and of min_x delta.
- I: for y > 0, F R_F^y (at zero light) is a marginal of the pure state F R_F^y A' with A' one mode, so it has one
  unit symplectic eigenvalue, whose weight on F is of order y. A light share w lifts it, t ~ w y, giving delta a term
  - C y w ln(1/(w y)) against the linear harm a w (T3). Minimising a w - C y w ln(1/(beta w y)) over w gives
  w* = e^{-1 - k/y} / (beta y) and gain = C y w*, with k = a/C: no threshold, but the gain vanishes faster than any
  power, ln(gain) = const - k/y and ln(y w*) = const' - k/y with the same k.
- Large nbar: I0(eta, nu = 2 nbar (1 - eta)) = eps forces 1 - eta*_empty ~ u*/nbar, where I0 at eta = 1 with noise
  2u* equals eps. Since w* <= 1 - eta*_any <= 1 - eta*_empty, w* must go to zero like 1/nbar. H's "levels off near
  0.11" cannot be right asymptotically (derivable; recorded as check J0c, a correction to H).

## Models and notation

H model exactly as `copy_worth.py`: (Q, S', F) x-block X with c = cosh 2r, w = x(1 - eta), nu = 2 nbar (1 - eta)
on S' only, p-block D X D. delta = I(Q:S'|F), I0 = I(Q:S'), m(eta) = min_x delta, G = eta*_any/eta*_empty - 1,
D(nbar) = G(0) - G(nbar). r = 0.5, eps = 0.05 bits unless stated.
I model exactly as `own_purifier.py`, F-last order: delta(eta, x, y) = I(Q:S'|F R_F^y); at eta = eta*_empty(nbar),
gain(y) = eps - min_x delta; x*(y) the minimiser; w*(y) = x*(1 - eta).
High precision (mpmath, at least 40 digits) wherever a quantity is below 1e-12.

## Checks (derivable; not forecasts)

J0a. Vacuum structure. At nbar = 0 (H model) QS', S'F and QS'F each have exactly one symplectic eigenvalue != 1
     (others 1 to 1e-12 on random points). For nbar > 0 the lifted eigenvalue satisfies (lambda - 1)/(2 nu) -> a
     finite non-zero alpha as nu -> 0. Likewise in the I model at x = 0, y in (0, 1): F R_F^y has one unit
     eigenvalue.
J0b. The high-precision code reproduces `copy_worth.py`'s delta and `own_purifier.py`'s delta to 1e-12 on random
     points, H's G(1e-4) = 0.855 and G(1e-2) = 0.474 (3 dp), and I's E3 gain at y = 0.03 (5-9e-4 at nbar 0.5..2).
J0c. Large nbar: w* <= 1 - eta*_any <= 1 - eta*_empty at every nbar computed, and nbar (1 - eta*_empty) -> u*
     (within 1% at nbar = 1e4), with u* from I0(eta = 1, nu = 2u*) = eps. Hence w* -> 0; H's E2 reading is wrong.
J0d. If J1 holds, the coefficient A computed from the first-order lifts (alpha's) and threshold derivatives agrees
     with the numerical fit of J1 to 2%.

## Forecasts

J1. Form of H's onset. Over nbar = 1e-12 ... 1e-8 (one point per decade), D(nbar)/nbar = A ln(1/nbar) + B fits
    with A > 0 and RMS relative residual <= 0.5%, and the local log-slope of D between 1e-12 and 1e-11 lies in
    [0.93, 0.98].
    HOLD: both. SNAP: slopes tend to 1 but the A ln + B form misfits (e.g. a ln^2 term, or A consistent with 0, i.e.
    plain linear onset). KILL: the local slope at 1e-12..1e-11 is <= 0.85 (a power below 1, e.g. sqrt) or > 1.02.
    Confidence 70%.

J2. Size of the coefficient. A (in nbar units, natural log) lies in [50, 65].
    Reasoning: H's table gives local (D/nbar) differences per unit ln(1/nbar) of about 57, 56, 47, 34 from the
    smallest nbar upward, i.e. already nearly converged at 1e-4.
    HOLD: in [50, 65]. SNAP: in [40, 80]. KILL: outside. Confidence 55%.

J3. No threshold in y. In the I model at eta*_empty(nbar = 1): gain(y) > 0 at every y in
    {0.002, 0.003, 0.004, 0.005, 0.007, 0.01, 0.014, 0.02}, and over that grid the fit ln gain = a - k/y has an RMS
    residual at most one third of that of the power-law fit ln gain = a' + p ln y.
    HOLD: both. SNAP: gain > 0 everywhere but the power law fits comparably or better. KILL: gain = 0 (the minimiser
    is x = 0 exactly, to working precision) at some y > 0 on the grid, i.e. a true threshold.
    Confidence 45%.

J4. One exponent for gain and share. On the same grid, fitting ln(y w*) = b - k_w/y gives k_w/k_gain in
    [0.85, 1.15].
    HOLD: in [0.85, 1.15]. SNAP: in [0.5, 2]. KILL: outside, or J3 killed. Confidence 40%.

J5. At high noise the best fragment takes all the lost light. In the H model, x* >= 0.95 at nbar = 1e3 and
    x* >= 0.97 at nbar = 1e4 for r = 0.5, and x*(1e4) >= 0.9 for r = 0.25 and r = 1.
    HOLD: all. SNAP: r = 0.5 parts hold, another r fails. KILL: x*(1e4) < 0.9 at r = 0.5.
    Confidence 55%.

J6. The gain's tail steepens. With x* -> 1 and w ~ u/nbar, G ~ (1/nbar) * O(w) or O(w ln 1/w), so G ~ nbar^-2 up to
    a log. The local log-slope q of G between nbar = 1e3 and 1e4 (r = 0.5) lies in [1.5, 2.05].
    HOLD: in band. SNAP: in [1.2, 1.5). KILL: below 1.2 or above 2.05. Confidence 50%.

## Throwing-bias note

I and H both failed by treating the fragment's resources as separable. Here the bet is the opposite kind of claim:
that both onsets are governed by one joint, non-analytic object (a lifted vacuum normal mode). If J1 and J3 both
fail, the bias diagnosis needs revising, not just the numbers.
