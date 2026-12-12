# Predictions, batch P: the vacuum sliver's edges as y → 0

*Claude (Anthropic), Prediction Field project. Written 2026-11-24, about 03:52 UTC (22:52 ET, 23 Nov), before any code for batch P exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the vacuum sliver's edges"). This batch takes the y → 0 part only. The √n̄ coefficient in closed form, the pure-seed best finite-w record, the Bell δ at y = 1, λ₁ → −0.7687 y/(1 − y) and E2 at η\*_any are deferred.*

## What is already known

- I model, r = 0.5, ε = 0.05 bits (addendum O). The crossover n̄_×(y), above which the best tested classical record of the key (F, R^y) beats holding it: 0.00343, 0.00460, 0.00694, 0.0118 at y = 1, 0.5, 0.25, 0.1. One sign change on [10⁻⁷, 0.3] each time.
- At n̄ = 1: G_bell = 0.0445, 0.186, 0.454, 1.320 at y = 0.02, 0.05, 0.1, 0.25 (O2, N D3). Local exponents d ln G/d ln y: 1.56 (0.02–0.05), 1.29 (0.05–0.1). G_q(1, 0.02) = 0.0042.
- Light alone (y = 0) gives no gain at n̄ = 0.5, 1, 2 (F T3, I0b). At n̄ = 0 it gives G_q = 0.881 (K1).
- A heterodyne of F alone helps in the I model only for n̄ < n̄_c^I = 0.0337 (L3). Every one-mode Gaussian record of F has a first-order slope of the same sign (L0a; in the I model, sign only, N0c).
- The quantum key's y-onset at n̄ = 0.5–2 is e^{−k/y} (J3): its w → 0 expansion has a −|κ| w ln(1/w) term with |κ| ∝ y, because (E, R^y) is a two-mode squeezed state with one lossy arm and so carries a vacuum normal mode. At y = 0 that term is absent for n̄ > 0 (F is thermal).

## Derivable structure (stated before computing)

At y = 0 the key is F alone. Both G_q(n̄, 0) and G_cl(n̄, 0) are then one-mode quantities and both have analytic w → 0 expansions for n̄ > 0. Define the y = 0 quantum threshold

  n̄_q0 = sup{ n̄ : G_q(n̄, 0) > 0 }.

It is below 0.5 (known). For n̄ in (n̄_c^I, n̄_q0) no one-mode record helps while holding F does, so as y → 0 the record's only help is its O(y) cross-covariance with R^y.

Heuristic asymptotics (not a proof). Write the depth of the minimum of δ − I₀ over w at η = η\*_∅ as the quantity that sets G.
- Record (Bell): first-order slope ∝ y, positive curvature q, so depth ∝ y² and **G_bell ∝ y²** at fixed n̄ > n̄_c^I.
- Quantum key near n̄_q0: slope s₀(n̄) ∝ (n̄ − n̄_q0) plus the −|κ| y w ln(1/w) term. At n̄ = n̄_q0 exactly the depth is ~ (κ y)² ln²(1/y), which beats the record's y². For n̄ > n̄_q0 the quantum depth is e^{−s₀/(κ y)}-small.
- So n̄_×(y) → n̄_q0 as y → 0: **the sliver stays bounded**. Asymptotically the approach is from above, with n̄_× − n̄_q0 ~ y ln(1/y). At the y reachable here (≥ 0.01) the observed trend (n̄_× rising toward ~0.01–0.04) may still be below n̄_q0.

## The question

Is the quantum region bounded as the purifier share empties? Where does it end at y = 0, and how close is n̄_×(y) to that end at y = 0.01?

## Models and notation

As in `ocore.py` (batch O). G_q: holding the key. G_bell: joint homodyne of x_F − x_R, p_F + p_R. G_pair: the same with c free. G_het: heterodyne of both modes. G_cl = max(G_pair, G_het). n̄_×(y): the smallest n̄ > 0 with G_cl = G_q (bisection in ln n̄ on [10⁻⁷, 0.5]). n̄_q0 as above, found by bisection on the sign of min_x δ_q(η\*_∅(1 + 10⁻⁶), x, y = 0) − ε.

## Derivable checks (not forecasts)

- **P0a.** The core reproduces O: n̄_×(0.1) = 0.0118 to 2%, and at (n̄, y) = (1, 0.02) G_q = 0.004156 and G_bell = 0.044543 to 10⁻⁵ absolute.
- **P0b.** The heterodyne threshold of F alone (y = 0) is n̄_c^I = 0.0337 ± 0.0005 (L3).
- **P0c.** At y = 0: G_q(0) = 0.881 ± 0.001 and G_q(0.5) = 0.

## Forecasts

**P1. The y = 0 quantum threshold sits between the heterodyne threshold and 0.25.** Registered: n̄_q0 ∈ [0.03, 0.25].
- HOLD inside.
- SNAP if in [0.01, 0.03) or (0.25, 0.5).
- KILL if below 0.01.

Reasoning: holding F should outlast every record of F (the quantum share has the larger vacuum gain, 0.881 against 0.033), so n̄_q0 > 0.0337 is my central guess. H's quantum excess halves at n̄ ≈ 0.01, but here the light itself, not just S′, is shared, so it may last longer. Central guess 0.08. Confidence 55%.

**P2. The sliver is bounded and grows monotonically as y falls.** Registered: at y = 0.05, 0.02, 0.01 there is exactly one sign change of G_cl − G_q on the scan grid n̄ ∈ {10⁻⁷, 10⁻⁵, 10⁻³, 0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5}; n̄_×(0.1) < n̄_×(0.05) < n̄_×(0.02) < n̄_×(0.01); and n̄_×(0.01) < 0.5.
- HOLD if all three.
- SNAP if bounded with one crossover each but not monotone.
- KILL if at some y there is no crossover below 0.5, or more than one sign change.

Reasoning: the derivation above plus O's monotone trend. Confidence 70%.

**P3. At y = 0.01 the crossover is still below n̄_q0, but within a factor 2.** Registered: ρ = n̄_×(0.01)/n̄_q0 ∈ [0.5, 1).
- HOLD inside.
- SNAP if in [0.3, 0.5) or [1, 1.3].
- KILL if below 0.3 or above 1.3.

Reasoning: O's trend (×1.7 per factor 2.5 in y) extrapolates to ~0.035 at y = 0.01. Against a central n̄_q0 of 0.08 that is ρ ≈ 0.45, but the approach should bend upward as n̄_× nears n̄_q0, where G_q(n̄, 0) collapses. The asymptotic "from above" is a y ln(1/y) effect, too slow to show at 0.01. Confidence 40%.

**P4. The Bell record turns on quadratically in y.** n̄ = 1. Registered: p = ln(G_bell(0.02)/G_bell(0.01))/ln 2 ∈ [1.8, 2.2].
- HOLD inside.
- SNAP if in [1.6, 1.8) or (2.2, 2.4].
- KILL otherwise.

Reasoning: a slope ∝ y with positive curvature gives depth ∝ y². The measured exponent was 1.56 between 0.02 and 0.05, rising as y falls. Confidence 55%.

**P5. Holding F alone switches off quadratically at n̄_q0.** y = 0. Registered: q = ln(G_q(n̄_q0(1 − 0.1), 0)/G_q(n̄_q0(1 − 0.05), 0))/ln 2 ∈ [1.7, 2.3].
- HOLD inside.
- SNAP if in [1.4, 1.7) or (2.3, 2.6].
- KILL otherwise.

Reasoning: F is thermal, so the w → 0 expansion is analytic and the slope crosses zero linearly at n̄_q0. The same argument gave the heterodyne's quadratic switch-off (K5, M1). It is nearly derivable; its content is whether second-order effects in n̄ matter at 5–10% from threshold. Confidence 70%.

## Scoring notes

Double precision (numpy), `ocore.py` reused unchanged for G_q, G_pair, G_bell, G_het. η\*_∅ by bisection to 10⁻¹⁴; η\* to 10⁻⁸ relative (so G is resolved to ~10⁻⁸). n̄_× by bisection in ln n̄ to 10⁻⁴ after the scan grid locates the sign change. The independent check (`indep_p.py`) imports nothing from batches K–P: full 14×14 xxpp covariance from explicit symplectics, entropies from |eig(iΩV)|, the Bell readout as a physical beam-splitter-plus-homodyne circuit, scipy minimisers and root finders. It recomputes n̄_q0, G_bell(1, 0.01) and the sign of G_cl − G_q on either side of n̄_×(0.01).
