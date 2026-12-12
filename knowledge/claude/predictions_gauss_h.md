# Registered predictions, addendum H: why a noisy S' makes copies worthless

Written 2026-11-20, before any code for this addendum existed and before any of the numbers below was computed.
Known before writing: everything in release 1.0 and addenda F and G, in particular G §12.3's diagnostic column
"S' only" (threshold ratios eta*_any/eta*_empty = 1.881, 1.635, 1.474, 1.321, 1.179, 1.119, 1.066, 1.042, 1.028 at
nbar = 0, 0.003, 0.01, 0.03, 0.1, 0.2, 0.5, 1, 2; best shares 0.50, 0.48, 0.46, 0.43, 0.36, 0.31, 0.25, 0.21, 0.18).
No other value of this model has been computed.

## The question

Addendum G found that a share of lost light stops helping once S' is noisy, even when the share itself is clean, and
said it had no derivation. This addendum studies the one-parameter model where that happens.

## Model ("S' only")

Q and S two-mode squeezed (c = cosh 2r). S passes a vacuum beam splitter network: S' keeps eta of the light, the
fragment F holds a share x of the lost light (weight w = x(1 - eta)), Fbar the rest. Then classical Gaussian noise of
variance nu = 2 nbar (1 - eta) per quadrature is added to S' alone. Its Q–S' marginal equals thermal loss's, so
eta*_empty(nbar) is the same as in F and G. delta(x) = I(Q:S'|F); eta*_any = largest eta at which some x gives
delta <= eps. Gain G(nbar) = eta*_any/eta*_empty - 1. r = 0.5, eps = 0.05 bits unless stated.

## Checks (derivable; not forecasts)

H0a. Closed form. Every reduced state of Q, S', F, Fbar plus the noise's purifier R is a two-mode or one-mode
     phase-symmetric Gaussian, and Q S' F Fbar R is pure. So
        delta = S(QF) + S(S'F) - S(F) - S(Fbar R)
     with each term given by the two-mode symplectic formula nu±² = (D ± sqrt(D² - 4 det))/2. This expression,
     written out by hand without gauss_core, agrees with gauss_core's CMI to 1e-10 bits on 200 random
     (r, eta, x, nbar).
H0b. The model reproduces G §12.3's S'-only column: every ratio to 3 decimals and every best share to 0.02.

## Forecasts

Reasoning, registered with the lines. Two effects compete in vacuum loss. Holding F *explains away* part of Q's
link to S' (F carries its own copy of S). It also *keys* the vacuum noise that F and S' share. At x = 1 they balance
exactly (duality). Classical noise on S' is independent of F, so F cannot key it. The noise does not weaken the
copy F holds either. What it does is dilute S''s link to Q, so the residual dependence near threshold is carried by
a weaker signal, and the explaining-away a copy buys is a fixed fraction of a smaller amount. My guess is that the
gain is governed by noise relative to the signal S' carries, kappa = nu / (eta (c - 1)), evaluated at
eta*_empty.

H1. Small-nbar onset. Fit G(nbar) = G(0) - A nbar^p on nbar in {1e-4, 3e-4, 1e-3, 3e-3, 1e-2}.
    HOLD: p in [0.35, 0.65] (square-root-like onset, as the 0.003 and 0.01 entries suggest).
    SNAP: p in [0.2, 0.35) or (0.65, 0.9). KILL: p >= 0.9 (a smooth linear onset) or p < 0.2.
    Confidence 60%.

H2. The gain never reaches zero. G(nbar) > 0 at every nbar in {2, 5, 10, 20, 50, 100}. Local log-slope
    q = -d ln G / d ln nbar between 10 and 100 in [0.3, 0.8].
    HOLD: both. SNAP: G > 0 throughout but q outside [0.3, 0.8].
    KILL: G = 0 (ratio exactly 1 to 1e-5) at some finite nbar <= 100. Confidence 65%.

H3. The best share falls monotonically with nbar from 0.5 and is below 0.12 at nbar = 100.
    HOLD: both. SNAP: monotone but >= 0.12 at nbar = 100. KILL: not monotone (any rise above 0.01 on the grid of
    H1 and H2 together). Confidence 55%.

H4. Collapse. For r in {0.25, 0.5, 1}, G as a function of kappa* = 2 nbar (1 - eta*_empty)/(eta*_empty (c - 1))
    agrees across r within 15% relative at kappa* in {0.1, 0.3, 1, 3, 10} (interpolated on a log grid of nbar).
    HOLD: within 15% at all five. SNAP: within 50% at all five, but not 15%. KILL: off by more than 50% somewhere.
    Confidence 40%.

H5. Explaining-away versus key, at eta = 0.03, x = 0.5. Write J(x) = delta(x) - I(Q:S'). Replace F by a fragment
    whose vacuum noise is independent of S''s: the same Q–F marginal, no S'–F correlation beyond what flows through
    S. Then J_indep < 0 (pure explaining-away) and J_vac(nbar = 0) = -0.0367 (from G, E3). Forecast: at nbar = 0.5,
    in the S'-only model, J_indep / J_indep(nbar = 0) is within 30% of J_S'only / J_S'only(nbar = 0), with
    J_S'only(0.5) = -0.0005 (from G, E3).
    I.e. the noise kills explaining-away itself, rather than shifting the balance against an unchanged key.
    HOLD: within 30%. SNAP: within a factor 3. KILL: J_indep(0.5) / J_indep(0) above 0.5 (explaining-away survives
    the noise, so the key, not the dilution, is what changes). Confidence 50%.
    Construction: S'–F covariance sqrt(eta w)·c (independent vacua) instead of the beam splitter's sqrt(eta w)(c - 1).
    If that covariance is not a valid quantum state (V + i Omega >= 0 fails) at eta = 0.03, x = 0.5, r = 0.5, use the
    same construction with S'–F covariance treated as a classical Gaussian (all entropies as differential entropies of
    the classical vectors). If neither is computable, H5 is void and not scored.
