# Registered predictions, addendum I: light plus its own purifier

Written 2026-11-20 (about 07:55 UTC), before any code for this addendum existed and before any of the numbers below
was computed. Known before writing: release 1.0 and addenda F, G and H, in particular:
- F, D4: a fragment holding its light share and its own purifier (y = 1 below) screens up to eta*_any = 0.1732,
  0.3012, 0.4795 at nbar = 0.5, 1, 2 (best light shares 0.274, 0.313, 0.347), against eta*_empty = 0.0651, 0.0954,
  0.1486. The light alone (y = 0) gives no gain at all at these nbar (F, T3; G).
- F, D3 / G: delta at eta = 0.03, nbar = 0.5, light only: 0.0226, 0.0419, 0.2142 at x = 0, 0.5, 1; vacuum row 0.0866,
  0.0499, 0.0866.
- G, K0b: holding the purifier of the whole thermal environment is exactly as bad as holding all the lost light.
No other value of the model below has been computed.

## The question

D4 found that light plus purifier brings the records back; K0b found that a purifier on its own is a pure noise
key and hurts. How much of its own purifier does a light share need before it helps? And does the purifier alone,
for a single fragment, ever help?

## Model and notation

Modes Q, S (two-mode squeezed, c = cosh 2r), environment modes E_F and E_Fbar, each thermal (nbar) and purified by
R_F and R_Fbar (two-mode squeezed with cosh 2s = 2 nbar + 1), and one vacuum ancilla A.
D4's order ("F last"): S meets E_Fbar on a beam splitter of transmissivity t1 = 1 - w_Fbar, then E_F with t2 = eta/t1.
S' keeps eta of the light, F holds w_F = x(1 - eta), Fbar holds w_Fbar = (1 - x)(1 - eta). x is the light share.
The purifier share: R_F passes a vacuum beam splitter of transmissivity y with A; the fragment keeps the
transmitted port R_F^y, the reflected port A' goes to the rest of the world.
  delta(eta, x, y)  = I(Q:S' | F R_F^y)            (light plus a share y of own purifier)
  deltaR(eta, x, y) = I(Q:S' | R_F^y)              (purifier share alone; x fixes which thermal mode it purifies)
  I0(eta)           = I(Q:S')
  m(eta, y)         = min over x in [0, 1] of delta    (101-point grid plus bounded refinement)
  eta*_any(y)       = largest eta with m(eta, y) <= eps;   eta*_empty from I0 = eps.
  y_c(nbar)         = smallest y with m(1.01 eta*_empty, y) <= eps (purifier share at which a fragment first
                      extends screening by 1%).
"F first" order: E_F meets S first (t1' = 1 - w_F), then E_Fbar (t2' = eta/t1'). Same shares.
r = 0.5, eps = 0.05 bits unless stated.

## Checks (derivable; not forecasts)

I0a. y = 1 reproduces D4: eta*_any(1) = 0.1732, 0.3012, 0.4795 (4 dp) at nbar = 0.5, 1, 2, best shares to 0.005.
I0b. y = 0 reproduces the light-only results: at eta = 0.03, nbar = 0.5, delta = 0.0226, 0.0419, 0.2142 at
     x = 0, 0.5, 1; and eta*_any(0) / eta*_empty = 1.000 at nbar = 0.5, 1, 2.
I0c. nbar = 0: delta does not depend on y (R_F is in vacuum, uncorrelated), and the vacuum row 0.0866, 0.0499, 0.0866
     is reproduced.
I0d. Duality on the pure state Q S' F Fbar R_F R_Fbar A': I(Q:S'|F R_F^y) = I(Q:S'|Fbar R_Fbar A') to 1e-10 on
     random points.
I0e. x = 1, y = 1, purifier only: deltaR equals all the light (K0b): 0.2142 at eta = 0.03, nbar = 0.5.
I0f. Order only matters through purifiers: at y = 0, delta is the same in both orders to 1e-10 (thermal inputs of
     equal nbar are invariant under passive unitaries on the environment).

## Forecasts

Reasoning. Conditioning a thermal mode (variance a = 2 nbar + 1) on a share y of its purifier leaves, in the
Gaussian Schur sense, variance a - y(a^2 - 1)/(1 + y(a - 1)), which equals vacuum at exactly y = 1/2 for every nbar
and is "colder than vacuum" above it. H showed that a hundredth of a photon of excess noise on S' halves a copy's
value, so a fragment should be useless below y = 1/2. It must also do better than a vacuum fragment (whose best is
eta = 0.030, well below eta*_empty), so it needs to be clearly colder than vacuum: y_c above 1/2. In the F-last order
F's input mode carries w_F/(eta + w_F) of S''s noise, most of it, which is why D4's purifiers are so strong; in the
F-first order it carries only eta w_F/(1 - w_F), so own-purifier holding should be much weaker there.

I1. Critical purifier share. y_c(nbar) lies in [0.50, 0.85] at each nbar in {0.5, 1, 2}, and
    max - min of the three is at most 0.15.
    HOLD: both. SNAP: one part fails. KILL: some y_c < 0.35 or > 0.95, or no y <= 1 gives the 1% gain.
    Confidence 45%.

I2. More purifier never hurts the best fragment. m(eta, y) is non-increasing in y on y = 0, 0.05, ..., 1 for
    eta in {0.03, eta*_empty} at each nbar in {0.5, 1, 2} (six profiles).
    HOLD: no increase above 1e-9. SNAP: increases exist but the largest is under 10% of m(eta, 0) - m(eta, 1) in its
    profile. KILL: larger. Confidence 70%.

I3. A purifier share alone never helps. (a) deltaR >= I0 - 1e-9 at every point of the grid nbar in
    {0.1, 0.5, 1, 2}, eta in {0.03, 0.1, 0.3}, x and y each on 0, 0.05, ..., 1. (b) deltaR is non-decreasing in y
    at fixed x and in x at fixed y on that grid.
    HOLD: (a) and (b). SNAP: (a) holds, (b) fails. KILL: (a) fails. Confidence 75%.

I4. Order. With full own purifier (y = 1), the F-first order screens less far: eta*_any(F first) is below D4's
    F-last value at each of nbar = 0.5, 1, 2, by at least 5% relative.
    HOLD: below by >= 5% at all three. SNAP: below at some but not all, or by less than 5% somewhere.
    KILL: at or above D4's value at all three. Confidence 70%.
    (This contradicts F's note that D4's order gives lower bounds; it is registered as the opposite claim.)
