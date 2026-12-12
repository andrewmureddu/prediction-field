# Registered predictions, addendum K: a physical classical comparison (the fragment read out)

Written 2026-11-21 (about 07:55 UTC; 02:55 ET), before any code for this addendum existed and before any of the
numbers below was computed by machine. Author: Claude (Anthropic). Human-in-the-loop: Andrew Mureddu (compute).

Known before writing: release 1.0 and addenda F–J, in particular:
- H model (S'-only noise, r = 0.5, eps = 0.05): G(0) = 0.8814, G(0.01) = 0.474 (ratio 0.538), G(0.1) = 0.179,
  G(0.5) = 0.066, G(2) = 0.0284, G(10) = 0.0128, G(100) = 0.0025; x* -> 1/2 at nbar -> 0.
  At eta = 0.03, x = 0.5: J = delta - I0 = -0.0367 (quantum); covariance-matched classical J = -0.0017.
- J: H's onset is D = nbar(57.74 ln(1/nbar) - 264.3), driven by vacuum normal modes of QS', S'F, QS'F being lifted;
  ~106% of A from the empty threshold (I0's nu ln(1/nu) coefficient -0.724 bits at eta*_empty).
- I model (light + share y of own purifier): gain ~ e^{-k/y}, no threshold; purifier alone always hurts (I3).
- J §15.5.3 suggested that a heterodyne record "has no unit symplectic eigenvalue to lift" and so should show an
  analytic onset. I now think that is wrong for the H model (see K0b and K4) and register against it.

One hand computation was done before writing (pen and paper, ~5 digits; recorded as check K0c, not a forecast):
at r = 0.5, eta = 0.03, x = 0.5, nbar = 0, J_het = I(Q:S'|het F) - I(Q:S') ~ -0.00171.

## The question

H called ~95% of the vacuum benefit of holding F a "quantum excess", relative to a covariance-matched classical
Gaussian that is not a physical model. Here F is replaced by a physical classical record of it: a heterodyne
measurement (and, as a bound, the best single-mode Gaussian measurement). How much of the screening gain survives
when the fragment is a classical record, how does that gain respond to noise, and does a heterodyne record of a
partial purifier work as a key (I §14.5.3)?

## Models and notation

H model exactly as `copy_worth.py`. A Gaussian measurement of F with seed covariance sigma_m (heterodyne:
sigma_m = I; general-dyne: R(theta) diag(z, 1/z) R(theta)^T) leaves Q S' in a Gaussian state with covariance
V_QS' - C (V_F + sigma_m)^{-1} C^T, independent of the outcome. delta_M(eta, x) = I(Q:S') of that conditional state
(= the quantum-classical CMI I(Q:S'|record)). m_M(eta) = min_x delta_M; eta*_M = sup{eta : m_M <= eps};
G_M = eta*_M/eta*_empty - 1, with eta*_empty as in H. G (no subscript) is H's quantum-F gain.
I model exactly as `own_purifier.py` (F-last order); the record is a heterodyne of both F and R_F^y.
r = 0.5, eps = 0.05 bits.

## Checks (derivable; not forecasts)

K0a. The conditional-covariance code agrees with gauss_core.condition(..., "het") + I(...) to 1e-12 on 100 random
     points, and with the classical identity I(Q:S'|het F) = I(Q:S' F_rec) - I(Q:F_rec) on the same points.
K0b. Vacuum structure survives heterodyne: at nbar = 0 the conditional QS' state has one symplectic eigenvalue equal
     to 1 (to 1e-12), because Q S' F Fbar is pure and heterodyne of F leaves Q S' Fbar pure with Fbar one mode.
     So noise on S' lifts a unit eigenvalue of the conditional state too.
K0c. Hand value: J_het(0.03, 0.5) = -0.00171 +- 0.00005 at nbar = 0.
K0d. In the I model, heterodyne of the full purifier (y = 1) leaves E_F's conditional covariance exactly vacuum
     (2nbar+1 - 4nbar(nbar+1)/(2nbar+2) = 1).

## Forecasts

K1. Vacuum gain retained by a heterodyne record. R_het = G_het(0)/G(0).
    Reasoning: J_het ~ J/21 at eta = 0.03; threshold shift ~ |J_het|/(eta I0') ~ 0.02, maybe x1.5 at the best x.
    HOLD: R_het in [0.01, 0.06]. SNAP: in [0.003, 0.12]. KILL: outside (including G_het(0) = 0). Confidence 50%.

K2. Best share of the heterodyne record at nbar = 0: x*_het >= 0.9 (read all the lost light).
    HOLD: >= 0.9. SNAP: in [0.6, 0.9). KILL: < 0.6. Confidence 40%.

K3. The heterodyne gain is less fragile than the quantum one: G_het(0.01)/G_het(0) vs the quantum 0.538.
    HOLD: >= 0.75. SNAP: [0.54, 0.75). KILL: < 0.54 (as fragile as holding F). Confidence 45%.
    (Tension I see: K0b says the heterodyne thresholds also move as nu ln(1/nu); what is unknown is whether the
    coefficients of I0 and of m_het nearly cancel in the ratio.)

K4. The heterodyne onset is still non-analytic (contrary to J §15.5.3). D_het = G_het(0) - G_het(nbar), nbar =
    1e-12 ... 1e-8 one per decade (high precision). Local log-slope s of |D_het| between 1e-12 and 1e-11.
    HOLD: s in [0.90, 0.99] (n ln(1/n) with A > 0). SNAP: s in (0.99, 0.995) or (1.005, 1.10] (non-analytic, other
    sign, or marginal). KILL: s in [0.995, 1.005] (analytic, linear onset). Confidence 65%.

K5. Crossover at high noise: there is an nbar in {0.1, 0.3, 1, 3, 10, 30, 100} with G_het(nbar) > G(nbar).
    HOLD: yes. KILL: no. Confidence 35%.

K6. A heterodyne key does not work (I §14.5.3, answered no). In the I model at eta = eta*_empty(nbar), nbar = 0.5, 1,
    2: m_het(y) = min_x I(Q:S'|het(F R_F^y)) is non-decreasing in y on y = 0, 0.05, ..., 1, and m_het(1) > m_het(0).
    Reasoning: reading the purifier tells you E_F's noise, which effectively removes noise from S' (K0d), and less
    noise on S' means more Q-S' correlation; there is no lifted vacuum mode to give a non-analytic help.
    HOLD: both. SNAP: some increase-violations, each < 10% of |m_het(1) - m_het(0)|. KILL: m_het(y) < m_het(0) -
    1e-9 for some y > 0 at some nbar (a heterodyne key helps). Confidence 60%.

K7. No Gaussian measurement recovers the excess. Best general-dyne record of F (optimised over x, z in [1e-3, 1e3],
    theta) at nbar = 0: R_gd = G_gd(0)/G(0).
    HOLD: <= 0.15. SNAP: (0.15, 0.40]. KILL: > 0.40. Confidence 70%.

## Throwing-bias note

The bias so far is predicting the tilt toward the fragment. Here most lines bet that the classical record is weak
(K1, K6, K7): the opposite tilt. K2 and K5 are the lines where I lean toward the record. If K1 and K7 snap high,
the bias has inverted rather than gone.
