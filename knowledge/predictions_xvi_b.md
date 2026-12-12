# Part XVI-b registered prediction — step-and-floor vs a graded curve, in event time

Written 2026-10-11, after Part XVI's analysis (which saw y_i vs citations, and post-publication years 1–5 vs 6–15)
and before computing any year-by-year profile around publication. Same data and filters as predictions_xvi.md.

Observations: signal i, calendar year t, out of sample only (t > SampleEndYear), with t − Year ≤ 10.
z_it = mean LS return in year t / mean in-sample LS return of i (years with ≥ 6 months).
Clocks: s = t − SampleEndYear (years since the sample ended, s ≥ 1); τ = t − Year (years since publication).

Models, fitted by ordinary least squares on all z_it (equal weight per signal-year):
  G  graded:        z = ρ + (1 − ρ)·exp(−k·s)          (attention accrues from the sample's end; 2 params ρ, k)
  S  step-and-floor: z = a  if τ ≤ 0,  z = b  if τ ≥ 1  (a flat working-paper level, a flat published floor; 2 params)

B1. S beats G: AIC(G) − AIC(S) > 4.   KILL: AIC(S) − AIC(G) > 4.   Otherwise: drag (indistinguishable).
B2. The publication discontinuity: mean z over τ ∈ {1, 2} minus mean z over τ ∈ {−1, 0} is negative,
    with a signal-clustered t below −2.  KILL: the difference is ≥ 0.
B3. Within the published period, no further decline: the OLS slope of z on τ over τ ∈ [1, 10] has |t| < 2
    (signal-clustered).  KILL: slope negative with t < −2 (that would be a graded curve after publication).
