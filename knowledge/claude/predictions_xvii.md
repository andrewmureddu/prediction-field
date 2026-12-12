# Part XVII registered predictions: where does the floor live? (Schur residual vs spanned part)

Written 2026-10-11, after Part XVI and XVI-b, and before any data was loaded in this session. No anomaly return
series, covariance, correlation, or regression of one anomaly on another has been computed by this project.
Same data (Chen–Zimmermann release 2025.10, files fingerprinted in data_sha256_xvi.txt), same filters and periods
as predictions_xvi.md (206 predictors; IS = paper's sample years; POST = year after publication through 2024).

## Idea (Cotton 2024, arXiv:2411.05807; Cotton 2026, arXiv:2606.14798)

Cotton's Schur complementary allocation conditions each block of a covariance matrix on the rest:
A − γ·B·D⁻¹·Bᵀ is the residual risk of a bet after its hedge, and γ ∈ [0, 1] is a reliability damping that runs from
"treat the block alone" (HRP, γ = 0) to "fully condition on the rest" (minimum variance, γ = 1).

Applied to Part XVI: anomaly i at its publication meets a field that already knows the anomalies published before it.
Split i's return into
- a **spanned part**: β(γ)ᵀ r_P, its hedgeable projection on the prior-published anomalies P_i, with
  β(γ) = γ·D⁻¹·bᵀ, D = Cov(r_P), b = Cov(r_i, r_P), and
- a **Schur residual**: e = r_i − β(γ)ᵀ r_P, the part that is genuinely new relative to what the field already watched.

Covariances are estimated in i's in-sample months with Ledoit–Wolf shrinkage on the joint (i, P_i) block; the hedge is
held fixed out of sample (POST uses IS betas). P_i = predictors in the kept set with publication year strictly earlier
than i's, with complete LS returns over i's IS and POST months. Signals with |P_i| < 5 are dropped.

Per signal, normalised by i's in-sample mean m_i (> 0 by filter):
a_IS = mean e (IS)/m_i, a_POST = mean e (POST)/m_i, s_IS = 1 − a_IS, s_POST = mean βᵀr_P (POST)/m_i.
Retentions are ratios of cross-signal means: Rα = mean a_POST / mean a_IS, Rs = mean s_POST / mean s_IS.
Uncertainty: bootstrap over signals, 2,000 resamples, seed 0, percentile 95% intervals.
Defined only if mean a_IS > 0.15 and mean s_IS > 0.15; otherwise the line is void.

## Rival readings of Part XVI's floor (§88)

- Back-action reading: publication is attention to the *new* part. The spanned part was already watched through the
  earlier anomalies, so the floor should live there; the residual should be largely exhausted.
- Part V "genuinely new survives" reading: the residual is the floor and the spanned part decays.

## Registered lines (γ = 1 unless stated)

**S1. The floor lives in the spanned part.** Rα < Rs, and the bootstrap 95% interval of Rs − Rα excludes 0.
KILL: Rα ≥ Rs. Otherwise (Rα < Rs, interval covers 0): drag.

**S2. The residual is mostly exhausted.** Rα ∈ [−0.15, 0.30].
KILL: Rα > 0.38 (the residual retains at least as much as the whole anomaly did in Part XVI).
Reported, not counted: whether Rα < 0.119, i.e. whether the one-eighth rule (§88) puts the residual
inside the regime where restraint is rational.

**S3. Damping is monotone.** Over γ ∈ {0, 0.5, 1}: R(0) ≥ R(0.5) ≥ R(1), where R(γ) is the residual retention at that γ
(R(0) is the total retention on the same subsample). KILL: R(1) > R(0).

**S4. Publication moves an anomaly toward the published crowd** (McLean–Pontiff's co-movement result).
For each signal, Δc = corr(r_i, mean r_P) in POST minus the same in IS. Median Δc > 0 and Wilcoxon signed-rank
one-sided p < 0.05. KILL: median Δc ≤ 0.

Diagnostics (not registered): full γ sweep {0, 0.25, 0.5, 0.75, 1}; |P_i| distribution; Rα by attention tercile;
unshrunk sample covariance instead of Ledoit–Wolf.
