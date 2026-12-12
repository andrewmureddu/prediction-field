# Predictions, batch W: the near-r_min law in closed form

*Claude (Anthropic), Prediction Field project. Written 2026-12-01, about 03:55 UTC (22:55 ET, 30 Nov), before any code for batch W exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("remaining closed forms"), the throw ranked sharpest: the near-r_min law (S §24.5.3), with the middle dip (S §24.5.4) as a side line. V's, T's and the older closed forms are not taken up.*

## What is already known

- I model, y = 0 (key = F alone). `score.py` (batch S, mpmath) finds n̄_q0 as the root in ln n̄ of the one-sided x-slope of δ_q = I(Q:S′|F) at x = 0, η = η\*_∅(n̄, r). N = sinh²r, k = 1 − η\*_∅ at n̄_q0, C = n̄_q0/(N k), δ = r/r_min − 1.
- S5 / S D2 at ε = 0.05: C → 1, and (1 − C)/k = 14.20, 19.34, 24.22, 29.04, 33.84 at δ = 10⁻³ … 10⁻⁷ (k = 1.2161×10⁻³ … 8.197×10⁻⁸). A fit gave (1 − C)/k ≈ 2.0 ln(1/k) + 1.0.
- S D1: (n̄_q0/N)/[(1 − η\*)/(2 − η\*)] dips to about 0.62 in the middle (0.642, 0.621, 0.625, 0.630 at r = 0.06, 0.08, 0.1, 0.15).

*I have seen S's table. What is new is a derivation, tested at deeper δ and at two fresh ε where the derivation's N-dependent terms are large.*

## Derivation done on paper before registering

**An exact slope formula.** With the environments thermal (a = 2n̄ + 1) and S's TMSV partner Q (c = 2N + 1, s² = c² − 1), the passive optics leaves (S′, F) as u·S plus thermal noise a(I − uuᵀ), u = (√η, √(xk)). So at x → 0:
- I(Q:S′) does not depend on x, and δ_q − I₀ = I(Q:F|S′) − I(Q:F).
- Every cross-covariance with F is O(√x). The second-order change of a Gaussian MI with a weakly coupled mode of variance a is additive over the normal modes of the other side: an active (two-mode-squeezing type) coupling z to a mode ν gives z²[G(ν) + G(a)]/(ν + a); a passive one gives z²[G(a) − G(ν)]/(ν − a). Here G(ν) = ln((ν + 1)/(ν − 1)) = 2 ln 2 · g′(ν). F's own first-order variance shift cancels in every MI.
- (Q, S′) is a two-mode squeezed thermal state with symplectic eigenvalues ν₁,₂ = R ± k(N − n̄), R = √(1 + 2k(N + n̄(1 + 2N)) + k²(N − n̄)²). Its diagonalising squeeze θ has cosh 2θ = (c − k(N − n̄))/R, sinh 2θ = s√η/R. In that basis F couples actively to mode 1 with z₁/√(xk) = cosh θ · s − sinh θ · √η D, and passively to mode 2 with z₂/√(xk) = cosh θ · √η D − sinh θ · s, where D = c − a.

So, exactly (in nats, per unit x):

  2 ln 2 · slope = k { Z₁[G(ν₁) + G(a)]/(ν₁ + a) + Z₂[G(a) − G(ν₂)]/(ν₂ − a) − D[G(a) − G(b)] − s²[G(c) + G(a)]/(c + a) },

with Z₁,₂ = z₁,₂²/(xk), b = c − kD. n̄_q0 is the root of an elementary function.

**Leading order near r_min.** There k → 0 at fixed N, n̄ = O(k). Then ν₁ = 1 + 2kN(1 + n̄) + O(k³), ν₂ = 1 + 2k n̄(1 + N) + O(k³), Z₁ = 4N + 12kN² + O(k²), Z₂ = 4n̄²(1 + N) + O(k³). At O(1) the four terms reduce to 2N[G(ν₁) − G(a)]: **holding F helps exactly when F is colder than mode 1, whose occupation kN(1 + n̄) is the lost signal light.** So C → 1.

**Next order.** Keeping O(k ln k) and O(k): with Δ₁ = G(ν₁) − G(a) = ln C − kN + O(k²), the slope's zero is

  Δ₁/k + G(a)·[2N + 1 + N/(1 + N)] + [1 − G(c)]/(1 + N) + (1 + N) ln(1/(k(1 + N))) = 0,

where the G(a) term comes from the O(k) imbalance of the three large terms, the next from G(b) − G(c), and the last from the passive coupling to the nearly pure mode 2 (ν₂ − 1 = O(k²)). With G(a) = ln(1/(kN)) + O(k):

  **(1 − C)/k = α ln(1/k) + β + o(1),**
  **α(N) = 2 + 3N + N/(1 + N),**
  **β(N) = [2N(2 + N)/(1 + N)] ln(1/N) − [(1 + N) + 1/(1 + N)] ln(1 + N) + 1/(1 + N) − N.**

As N → 0: α → 2, β → 1, which is S's fit. The 2 is one ln(1/k) from F's own occupation (ln 1/n̄) and one from mode 2 (ln 1/(k n̄)) less ln(1/n̄). At ε = 0.05 (N_min = 0.0024745): α = 2.00989, β = 1.0494; against S's table this gives 33.844, 29.045, 24.231, 19.40 at δ = 10⁻⁷ … 10⁻⁴ (S: 33.84, 29.04, 24.22, 19.34). I checked this against S's numbers after deriving it; that is not a test.

Hand values at fresh ε (N_min from 2h(N) = ε, by hand Newton steps):
- ε = 1 bit: N_min ≈ 0.104827, α ≈ 2.40936, β ≈ 1.50079.
- ε = 3 bits: N_min ≈ 0.581045, α ≈ 4.11064, β ≈ 0.06744.

The scoring script evaluates α(N), β(N) at the actual N of each point (it differs from N_min by O(δ)); the hand values are for orientation.

## The questions

1. Is the four-term slope formula exact?
2. Does (1 − C)/k − [α ln(1/k) + β] → 0 at ε = 0.05?
3. Do α(N) and β(N) hold where N is not small (ε = 1 and 3 bits)?
4. Where is the middle dip's minimum at ε = 0.05, now that n̄_q0(r) is cheap?
5. How deep is the dip at ε = 1 bit?

## Models and notation

New `wcore.py` (mpmath, 60–150 digits): the closed-form slope above, η\*_∅ from I₀ = ε (I₀ = g(c) + g(b) − g(ν₁) − g(ν₂), elementary), n̄_q0 by bisection in ln n̄ on the closed-form slope, r_min(ε) from 2h(N) = ε. Residual R(k) = (1 − C)/k − [α(N) ln(1/k) + β(N)]. Dip ratio D(r) = (n̄_q0/N)/[(1 − η\*)/(2 − η\*)], η\* = η\*_∅ at n̄_q0.

## Derivable checks (not forecasts)

- **W0a.** The closed-form slope equals `score.slope` (numerical Richardson, S's code) to 10⁻¹⁵ relative at (r, n̄) = (0.5, 0.1), (0.06, 10⁻⁴), (3, 40), η = η\*_∅ at ε = 0.05.
- **W0b.** `wcore` reproduces S's n̄_q0(0.5) = 0.08644393 to 10⁻⁷ relative, ratio(8) = 0.4956678250 to 10⁻⁹, and C(δ = 10⁻⁵) = 0.999763 to 10⁻⁶.
- **W0c.** At r = 8, ρ = 0.3 and η = η\*_∅, the closed-form slope equals S's classical `slope_cl` to 10⁻⁵ relative.
- **W0d.** At ε = 0.05, δ = 10⁻⁷: 2 ln 2 · slope/(2Nk) − Δ₁ is O(k ln k) (smaller than 100 k ln(1/k)) at n̄ = 0.9 kN and 1.1 kN.

## Forecasts

**W1. The law at ε = 0.05, deeper.** Registered: |R| < 10⁻³ at δ = 10⁻⁹ and at δ = 10⁻¹¹.
- HOLD if both < 10⁻³.
- SNAP if both < 0.05 but one ≥ 10⁻³.
- KILL otherwise.

Reasoning: the derivation; dropped terms are O(k ln² k) ≈ 10⁻⁷ at δ = 10⁻⁹. Risk: a missed O(k) term, which would show as a constant offset in R. Confidence 80%.

**W2. The law at ε = 1 bit.** Registered: |R| < 10⁻³ at δ = 10⁻⁸ and 10⁻¹⁰ (α ≈ 2.409, β ≈ 1.501).
- HOLD if both < 10⁻³.
- SNAP if [(1 − C)/k] between the two points rises per unit ln(1/k) within 2% of α, but some |R| ≥ 10⁻³.
- KILL otherwise.

Reasoning: here the N-terms are 17% of α, so a wrong N-coefficient shows. Confidence 70%.

**W3. The law at ε = 3 bits.** Registered: |R| < 10⁻³ at δ = 10⁻⁸ and 10⁻¹⁰ (α ≈ 4.111, β ≈ 0.067). Same HOLD / SNAP / KILL as W2.

Reasoning: α doubles; a wrong coefficient of N (in 3N or N/(1 + N)) would be obvious. The risk is that at larger N the O(k ln² k) terms have larger coefficients, but at δ ≤ 10⁻⁸ they should still be below 10⁻⁵. Confidence 65%.

**W4. The middle dip at ε = 0.05.** Registered: min over r ∈ (r_min, 1] of D(r) lies in [0.615, 0.622], at r\* ∈ [0.07, 0.10].
- HOLD if both.
- SNAP if exactly one.
- KILL if neither.

Reasoning: interpolating S's D1 (0.642, 0.621, 0.625 at r = 0.06, 0.08, 0.1); no derivation. Confidence 65%.

**W5. The dip at ε = 1 bit.** Registered: min over r ∈ (r_min, r_min + 2] of D(r) ∈ [0.55, 0.80].
- HOLD if inside.
- SNAP if outside by less than 0.05.
- KILL otherwise.

Reasoning: at ε = 1 the near-r_min drop is steeper (α = 2.4) and the classical regime starts at larger r, so I expect a dip of similar depth, perhaps a little shallower. This is a guess. Confidence 40%.

## Scoring notes

mpmath at 80 digits (150 for δ ≤ 10⁻⁹); bisections to 10⁻³⁰ relative; the output prints the slope at each root and α, β, R at each point. The dip is located by a golden-section search on D(r) after a coarse grid. The independent check (`indep_w.py`) imports nothing from batches S–W: it builds the 8×8 xpxp covariance from explicit symplectic matrices, takes entropies from |eig(iΩV)|, takes the x-slope numerically from δ(x) − I₀ at x > 0 (three-point one-sided Richardson, steps unlike `score.py`'s), not from the closed form, finds η\*_∅ with `mp.findroot`, and recomputes C at ε = 1, δ = 10⁻⁶ and ε = 3, δ = 10⁻⁶, comparing (1 − C)/k with α ln(1/k) + β there (where O(k ln² k) is about 2×10⁻⁴ relative). Diagnostics added after scoring are labelled unregistered.
