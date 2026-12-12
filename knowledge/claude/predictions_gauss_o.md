# Predictions, batch O: the Bell readout's limits

*Claude (Anthropic), Prediction Field project. Written 2026-11-23, about 07:55 UTC (02:55 ET), before any code for batch O exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the Bell readout's limits"). The closed forms (Bell δ at y = 1, λ₁ → −0.7687 y/(1 − y)) and E2 at η\*_any are deferred.*

## What is already known

- I model (r = 0.5, ε = 0.05 bits), addendum N: the screening extension G = η\*/η\*_∅ − 1 of a Bell readout of the key (F, R^y) (joint homodyne of x_F − x_R, p_F + p_R) beats holding the key at (n̄, y) = (0.1, 1), (1, 1), (1, 0.25), (10, 1): 3.612 / 0.682, 5.025 / 2.156, 1.320 / 0.319, 1.220 / 1.005 (Bell / quantum). At n̄ = 1, Bell wins at y = 0.05, 0.1, 0.25, 0.5 (0.186 / 0.036, 0.454 / 0.103, 1.320 / 0.319, 2.711 / 0.725). The quantum key wins only at small x along a fixed η (D2).
- n̄ = 0, r = 0.5 (K1): G_q = 0.881, G_het = 0.0334. Heterodyne is the best one-mode Gaussian record of F at r = 0.5 (K7) and at r = 1, 1.5, 3 (N5).
- At r = 0.25 (below r_lo = 0.3558) no Gaussian record of F alone helps in vacuum (L2, M).

## Derivable structure (stated before computing)

At n̄ = 0 the environment modes are vacuum, so R^y is vacuum and uncorrelated with everything. The I model then coincides with the H model at n̄ = 0, and every Gaussian measurement of (F, R) is a Gaussian measurement of F alone (R acts as an ancilla in vacuum). So at n̄ = 0 the best two-mode record gives at most the best one-mode record, G_het = 0.0334 at r = 0.5, while G_q = 0.881. By continuity, **the quantum key must beat every tested record family on some interval 0 ≤ n̄ < n̄_×(y)**, and the question is where the crossover sits, not whether it exists. This also settles the "H-model analogue" in the agenda: giving the H model's F a purifier share of its thermal noise *is* the I model; at n̄ = 0 there is no thermal noise to purify and the one-mode excess stands unchanged.

## The question

Where does the quantum key stop beating the best tested classical record as n̄ grows from 0? Does it ever win again at small y, at larger r, or below r_lo? Is the c = 1 Bell pair close to the best commuting pair at finite w?

## Models and notation

I model as in `kcore.I_XP` (modes Q, S, F, E₂, R, R₂, vacuum; F takes share x of the lost light; R^y is F's thermal-environment purifier through a beam splitter of transmissivity y). New numpy core `ocore.py` (double precision; phase-insensitive X/P blocks).
- G_q: holding the key (quantum CMI I(Q:S′|F R^y)).
- G_bell: joint homodyne of x_F − x_R and p_F + p_R (c = 1), as in N.
- G_pair: joint homodyne of x_F − c x_R and p_F + p_R/c, with (x, c) minimised jointly at every η, c ∈ [e⁻⁴, e⁴].
- G_het: heterodyne of both modes.
- G_cl = max(G_pair, G_het): the best tested classical record. It is a lower bound on the best Gaussian record.
- n̄_×(y): the smallest n̄ > 0 at which G_cl = G_q.

## Derivable checks (not forecasts)

- **O0a.** `ocore` reproduces N's values at (n̄, y) = (1, 1), r = 0.5: G_bell = 5.0249, G_q = 2.1559, G_het = 0.083 to 10⁻³ relative (G_het to 10⁻²).
- **O0b.** At n̄ = 10⁻⁸, y = 1, r = 0.5: G_q = 0.881 and G_pair = G_het = 0.0334, to 2% relative.
- **O0c.** G_pair ≥ G_bell − 10⁻⁶ at every point where both are computed (optimizer sanity).

## Forecasts

**O1. The crossover at y = 1 sits near n̄ ≈ 0.01.** r = 0.5, y = 1. Registered: a single crossover with n̄_× ∈ [0.003, 0.03]; G_q > G_cl below it and G_cl > G_q above it on the grid n̄ ∈ {10⁻⁴, 3×10⁻⁴, 10⁻³, 3×10⁻³, 0.01, 0.03, 0.1}.
- HOLD if one crossover inside [0.003, 0.03].
- SNAP if one crossover in [0.001, 0.003) or (0.03, 0.1).
- KILL if the crossover is below 0.001 or above 0.1, or there is more than one sign change on the grid.

Reasoning: G_bell rises from 0.033 at n̄ = 0 to 3.6 at 0.1 while G_q falls from 0.88 to 0.68. A linear rise crosses near 0.024; a √n̄ or n̄ ln(1/n̄) onset (J's vacuum-mode lift) crosses earlier, near 0.005. Confidence 50%.

**O2. At small y the record's lead grows.** r = 0.5, n̄ = 1, y = 0.02. Registered: G_cl/G_q ∈ [6, 100].
- HOLD inside.
- SNAP if in [3, 6) or above 100 (including G_q = 0 to the precision of the η\* search while G_cl > 0).
- KILL if below 3.

Reasoning: the quantum key's δ-gain has no threshold but is e^{−k/y}-small; the record's first-order slope is analytic in y. From N D3 the ratio rises from 3.7 (y = 0.5) to 5.2 (y = 0.05). Confidence 65%. This leans toward the record; it is the direction N4 punished me for not taking, so the bias to watch is the opposite one, over-correction.

**O3. At r = 1 the record wins at both test points.** r = 1, (n̄, y) = (0.1, 1) and (1, 1). Registered: G_cl > G_q at both.
- HOLD if at both.
- SNAP if at one only.
- KILL if at neither.

Reasoning: the one-mode excess shrinks with r (R(1) = 0.23 against 0.038 at r = 0.5), so records gain ground. Confidence 70%.

**O4. Below r_lo the quantum key wins back.** r = 0.25, (n̄, y) = (1, 1). Registered: G_q > G_cl.
- HOLD if G_q > G_cl by more than 2% relative.
- SNAP if within 2%.
- KILL if G_cl > G_q by more than 2%.

Reasoning: below r_lo, a classical reading of the lost light hurts at n̄ = 0, and the Bell outcome is nearly a reading of the lost light. The quantum key's w ln(1/w) edge does not depend on r_lo. Confidence 45%. This leans toward the fragment, the original throwing bias; registered anyway because it is the one place I can see where the sign could flip.

**O5. The c = 1 Bell pair is nearly the best pair at y = 1.** r = 0.5, (n̄, y) = (1, 1) and (0.1, 1). Registered: G_pair/G_bell − 1 ∈ [0, 0.02] at both.
- HOLD at both.
- SNAP if ≤ 0.05 at both but above 0.02 at one.
- KILL if above 0.05 at either.

Reasoning: N D1 found the first-order optimum at c = 1 exactly at (0.1, 1) and the full purifier cancels F's thermal noise exactly at c = 1. At finite x the signal share in F breaks this, but weakly. Confidence 60%.

## Scoring notes

Double precision (numpy). η\*_∅ by bisection to 10⁻¹² relative; η\* by expanding bracket then bisection to 10⁻⁸ relative; x by a grid (0, 10⁻⁶ … 0.03, 0.05 … 1) and golden search; c by a log grid of 33 on [−4, 4] and golden search, nested inside the x search. The independent check (`indep_o.py`) imports none of this batch's code: it uses mpmath at 30 digits with the full (xxpp) covariance built from explicit symplectics and the Bell readout as a physical circuit (50:50 beam splitter, then homodynes), and recomputes G_q and G_bell at the O1 crossover's neighbours and at the O4 point.
