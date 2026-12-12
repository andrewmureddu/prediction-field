# Registered predictions, addendum G: why a thermal fragment hurts (shared versus private noise)

Written 2026-11-11 ~06:50 UTC, before any code for this addendum existed and before any of the numbers below was
computed. Known before writing: everything in release 1.0 and in addendum F (gaussian-records-addendum-F.md), in
particular T3's kill (under thermal loss the best fragment is the empty one for nbar >= 0.1), D3's table of the
defect against the share held at eta = 0.03, and D4's purifier thresholds.

## The question

Addendum F §11.2 offered a heuristic for T3's kill and marked it "not tested": a share of thermal light carries a copy
of S and a copy of the environment's noise, and conditioning on the noise raises the Q–S' dependence. This addendum
tests it with a counterfactual in which the fragment holds the same copy and equally much noise, but the noise is its
own.

## Models

A thermal mode is a vacuum mode displaced by classical Gaussian noise of variance 2·nbar per quadrature. So the
thermal-loss state of (Q, S', F) is the vacuum-loss state plus a classical noise covariance:
   V_shared = V_vac + 2·nbar·N,   N = M·P_env·M^T restricted to (S', F),
with M the beam-splitter map of §6 and P_env the projector on the environment's input modes. With eta the fraction of
light S keeps and x the share of the lost light in F, N has diagonal entries (1−eta) on S' and x·eta + (1−x) on F, and
an off-diagonal entry of magnitude sqrt(x·eta·(1−eta)) (the same on x and p).

- SHARED (the real thermal environment): V_vac + 2·nbar·N.
- PRIVATE (counterfactual): V_vac + 2·nbar·diag(N). Same noise power on S' and on F, uncorrelated. It is a physical
  state (vacuum loss followed by independent classical noise on each output).

Both models have identical Q–S' and Q–F marginals, so I(Q:S') and I(Q:F) agree and every difference in the defect is
I(Q:S'F). Notation: delta_sh(x), delta_pr(x) = I(Q:S'|F) in each; I0 = I(Q:S') (nothing held);
J(x) = delta(x) − I0 (positive: holding hurts); D(x) = delta_sh(x) − delta_pr(x). r = 0.5, eps = 0.05 bits unless
stated. eta*_empty(nbar) = 0.0651, 0.0954, 0.1486 at nbar = 0.5, 1, 2 (from F; the same in both models).

## Checks (derivable; not forecasts)

K0a. V_shared built as V_vac + 2·nbar·N equals the thermal-loss covariance of thermal_loss.py to 1e-12, and the two
     models' I(Q:S') and I(Q:F) agree to 1e-12.
K0b. Holding only the heat's other half is exactly as bad as holding all the lost light: with R the purifiers of the
     environment's thermal modes, I(Q:S'|R) = I(Q:S'|E) (all environment light, no purifiers), by duality of the pure
     state Q S' E R. Within 1e-10 on 20 random (r, eta, nbar). (So at eta = 0.03, nbar = 0.5 a pure noise key gives
     0.2142 bits against 0.0226 with nothing held.)

## Forecasts

Reasoning, registered with the lines. Classically, if two observers see a signal through independent noise, each
makes the other partly redundant, so conditioning on one lowers what the other says about a third party: J <= 0. If
the noises are correlated with the sign a beam splitter gives (signal coefficients of opposite sign, noise
coefficients of the same sign), the pair can cancel the noise and jointly know more: I(Q:S'F) rises. I(Q:F) is the
same in both models. The quantum state has vacuum noise as well, which is "shared" in the same way and is exactly
balanced in the pure case (delta = I0 when F holds everything), so the classical argument may fail near x = 1. I put
about 70% on K1 holding outright.

K1. Private noise does not hurt. At nbar = 0.5, 1, 2, for eta = 0.03 and eta = eta*_empty(nbar), and x on a
    101-point grid in [0, 1]: J_pr(x) <= 0 everywhere (tolerance 1e-9 bits).
    HOLD: all six cases. SNAP: J_pr > 0 somewhere, but max_x J_pr below 25% of max_x J_sh in every case.
    KILL: J_pr(1) >= 50% of J_sh(1) in any case (then shared noise is not the main cause and the heuristic is dead).

K2. With private noise, fragments buy something again, but less than in vacuum. Thresholds eta*_any,pr (largest eta
    at which some share gives delta_pr <= eps):
      ratio eta*_any,pr / eta*_empty in [1.05, 1.6] at nbar = 0.5; above 1.01 at nbar = 1 and 2; strictly falling
      over nbar = 0.5, 1, 2; all three below the vacuum ratio 1.881.
    And the best share at the threshold is above 0.5 at all three nbar (the fragment's private noise shrinks as its
    share grows, so the window tilts toward the fragment, as T3 wrongly predicted for the real environment).
    HOLD: all of it. SNAP: any part fails. KILL: ratio below 1.005 at all three nbar (then private noise alone
    removes the benefit, and T3's kill was mostly about degraded copies, not shared noise).

K3. Sharing the noise always raises the defect: D(x) >= 0 at every point of the grid
    r in {0.25, 0.5, 1} x eta in {0.01, 0.03, 0.1, 0.3, 0.5, 0.9} x nbar in {0.01, 0.1, 0.5, 1, 2} x 101 values of x
    (tolerance 1e-9 bits). KILL: any violation above 1e-9.

K4. The rise tracks the fragment's share of the shared noise: at each (eta, nbar) of K3's grid with r = 0.5, D(x) is
    non-decreasing in x on [0, 1]. SNAP: any decrease larger than 1e-9 bits.

K5. Size. At eta = 0.03, x = 1: D accounts for at least 80% of the rise J_sh(1) = delta_sh(1) − I0 at nbar = 0.5
    and at nbar = 2 (from D3: J_sh(1) = 0.1916 and 0.4288 bits). SNAP: below 80% at either. (Equivalent to
    J_pr(1) <= 20% of J_sh(1); stricter than K1's kill line, weaker than its hold.)
