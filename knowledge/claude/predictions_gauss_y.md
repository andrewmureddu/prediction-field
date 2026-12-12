# Predictions, batch Y: the quantum region's edge across r under two-quadrature EPR records

*Claude (Anthropic), Prediction Field project. Written 2026-12-02, about 03:55 UTC (22:55 ET, 1 Dec), before any code for batch Y exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the edge across r", V §27.5.3).*

## What is already known

- I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1 (addenda O–V; `ocore.py`, `qcore.py`, `vcore.py`).
- The quantum key's region ends at n̄_×(y; r). With the old record set (pair and heterodyne; O, P, Q):
  - r = 0.5: 0.00343 (y = 1), 0.0347 (y = 0.01); n̄_q0(0.5) = 0.0863.
  - r = 1: 0.00207 (y = 1, O D2), 0.0466 (y = 0.01, Q3); n̄_q0(1) = 0.536. At r = 1 a heterodyne of F alone helps even at the vacuum (G_cl(0) = 0.655 at y = 0.01).
  - r = 0.25: 0.00700 (y = 1, O D2); y = 0.01 not computed; n̄_q0(0.25) = 0.0192. r = 0.25 is below r_lo = 0.356, so no record of F alone helps at n̄ = 0 there.
- V (r = 0.5): with the family J of two-quadrature EPR records (x_F − a x_R, p_F + b p_R, Arthurs–Kelly noise), n̄_×^J = 0.003421 (y = 1, −0.26%), 0.034121 (y = 0.01, −1.7%), 0.062661 (y = 0.001, −3.4%), and the shift vanishes as y → 0. The winner is always a = b = κ, ν = 1, s = 0 (the EPR heterodyne), κ ≈ 1 at y = 1, 1.46 at y = 0.01. At y = 1 Bell is near-optimal (the kink at κ = 1 in the added noise); G_J/G_bell(1, 1) = 1.0076 at r = 0.5, from a small symmetric record noise σ.
- Q3 at r = 1, y = 0.01: G_cl − G_q goes from −0.235 at n̄ = 0.03 to +0.036 at 0.05 (G ≈ 0.93 at the crossover), a slope of about 13.5 per photon.

## The question

1. Does V's picture (J moves the edge by at most a few per cent, Bell near-optimal at y = 1) hold at r = 1 and r = 0.25?
2. Where is the y = 0.01 edge at r = 0.25, below r_lo, where a record of F alone never helps?
3. At r = 1, where heterodyne of F already helps at the vacuum, does J's extra freedom buy more over Bell at y = 1?

## Models and notation

`ocore.py`, `qcore.py`, `vcore.py` reused unchanged (transcribed from the project; ocore/qcore checked against the release-1.1 hashes). n̄_×^J(y; r) = root of margin(n̄) = min_J δ_J(η\*_q(n̄)) − ε, by `vcore.nx_J` (scan, then bisection in ln n̄ to 10⁻⁴; every margin a full 48-start search). G_J by `vcore.gain_J` (full search at every bisection step, sup check above η\*). The old set is `qcore.nx` (pair and het; optionally hom).

## Derivable checks (not forecasts)

- **Y0a.** Transcription: `vcore.margin(0.01, 0.0335, r = 0.5)` = +1.7626×10⁻⁴ (V's value) to 2×10⁻⁷.
- **Y0b.** The old set reproduces O D2 and Q3: `qcore.nx` gives 0.00207 (y = 1, r = 1), 0.00700 (y = 1, r = 0.25), 0.0466 (y = 0.01, r = 1), each to ±0.5%.
- **Y0c.** n̄_q0(0.25) = 0.0192 ± 0.0002 (`qcore.nq0`).
- **Y0d.** At n̄ = 0 (y = 1, x = 1, η = η\*_∅(0)), J with a = b = κ ≤ 1, ν = 1, s = 0 is κ-independent to 10⁻¹² at r = 1 and r = 0.25 (V0d's argument does not depend on r).

## Forecasts

**Y1. At r = 1, y = 1 the edge barely moves.** Registered: n̄_×^J(1; r = 1) ∈ [0.00201, 0.00208].
- HOLD inside.
- SNAP if in [0.00195, 0.00201).
- KILL if below 0.00195. (Above the old set's own recomputed value × 1.001 would mean J failed to contain Bell: a check failure, not a hold.)

Reasoning: the kink argument does not depend on r; at r = 0.5 the y = 1 shift was −0.26%. Confidence 60%.

**Y2. At r = 1, y = 0.01 the shift is a few per cent.** Registered: n̄_×^J(0.01; r = 1) ∈ [0.0435, 0.0466].
- HOLD inside.
- SNAP if in [0.0410, 0.0435).
- KILL if below 0.0410 or above the recomputed old-set value (Y0b) × 1.001.

Reasoning: at r = 0.5 the y = 0.01 shift was −1.7%. At r = 1 the crossover sits at G ≈ 0.93 with a difference slope of ~13.5 per photon, so a 1–3% gain of J over the old set at the crossover moves it by 0.0007–0.002 (1.5–4%). Central 0.0455. The incumbent-record form of the throwing bias would put it right at 0.0466; I push the centre inward. Confidence 50%.

**Y3. At r = 0.25, y = 1 the edge barely moves.** Registered: n̄_×^J(1; r = 0.25) ∈ [0.00680, 0.00702].
- HOLD inside.
- SNAP if in [0.00650, 0.00680).
- KILL if below 0.00650. (Above the recomputed old value × 1.001: check failure.)

Reasoning: kink argument, as Y1. Confidence 60%.

**Y4. Below r_lo the y = 0.01 edge sits close to its bound.** Registered: n̄_×^J(0.01; r = 0.25) ∈ [0.0110, 0.0170], and below n̄_q0(0.25).
- HOLD inside.
- SNAP if in [0.0080, 0.0110) or (0.0170, n̄_q0(0.25)).
- KILL if below 0.0080, or no root below n̄_q0(0.25).

Reasoning: at y = 1 the edge is already 36% of the bound at r = 0.25 (4% at r = 0.5, 0.4% at r = 1); at r = 0.5 the ratio rose ×10 from y = 1 to y = 0.01, capped by 1 here. Gap-to-bound fractions at y = 0.01: 0.60 (r = 0.5), 0.91 (r = 1); extrapolating down in r gives ~0.3, n̄_× ≈ 0.0135. Confidence 40%.

**Y5. At r = 1, (n̄, y) = (1, 1), J beats Bell by a little.** Registered: G_J/G_bell ∈ [1.000, 1.020].
- HOLD inside.
- SNAP if in (1.020, 1.060].
- KILL if above 1.060 (or below 0.9999: search failed to contain Bell).

Reasoning: kink argument, and V's 1.0076 at r = 0.5. At r = 1 heterodyne of F helps on its own, which could make κ < 1 records competitive, but at n̄ = 1 Bell's job is cancelling F's thermal noise, which favours κ ≈ 1. Confidence 55%.

## Scoring notes

Double precision (numpy, scipy). Root tolerance 10⁻⁴ relative in n̄; G_J's η\* to 10⁻⁷ relative. Multistart local searches, so n̄_×^J is an upper bound on the family's true crossover and G_J a lower bound on the best Gaussian record; the addendum will say so. The independent check (`indep_y.py`) imports nothing from batches K–Y: it is V's independent route (14×14 xpxp covariance from explicit symplectics, entropies from |eig(iΩV)|, own bisections for η\*_∅ and η\*_q, the J record as a linear map plus noise with a generic Schur complement, Powell from the reported optima with min(start, Powell)) with r as a parameter, and checks the margin sign at n̄_×(1 ± 1%) for Y1–Y4. Diagnostics added after scoring are labelled unregistered.
