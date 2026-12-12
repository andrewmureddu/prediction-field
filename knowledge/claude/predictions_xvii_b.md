# Part XVII-b registered predictions: attention through neighbours, and the novelty filter

Written 2026-10-12 ~03:10 UTC. The data files were staged and fingerprinted (they match data_sha256_xvi.txt) but no
return, covariance or regression has been computed in this session. Known from Part XVI: y_i, citations, the null
Spearman(y, R) = +0.013. Part XVII's own lines (predictions_xvii.md, sha256 eb903440...) are still unrun.
Same sample, periods, P_i and Ledoit–Wolf in-sample covariance as predictions_xvii.md (γ = 1).

Definitions (per signal i with |P_i| ≥ 5):
- σ_i = in-sample R² of r_i on r_{P_i} (fraction of i's in-sample variance spanned by the prior-published anomalies).
- ρ_ij = in-sample correlation of i with j ∈ P_i.
- Neighbour attention R̄_i = Σ_j ρ_ij² R_j / Σ_j ρ_ij² over j ∈ P_i (R = citations per year, as in Part XVI).
- Effective attention R_eff,i = R_i + σ_i · R̄_i.

**N1. Attention leaks along the covariance (re-run of Part XVI's Y2).** Spearman(y_i, R_eff,i) < 0 with one-sided
p < 0.05. KILL: Spearman ≥ 0. Low confidence: Part XVI found no gradient with own attention, and I expect
σ_i to be small for most anomalies.

**N2. The field fills up.** Spearman(σ_i, publication year) > 0, p < 0.05 (later anomalies are more spanned by what
was already published). KILL: ≤ 0. Mechanical confound: |P_i| grows with publication year, so R² rises
even with no economic content. N3 controls for it.

**N3. Referees filter for novelty.** Size-matched placebo: for each i, draw |P_i| anomalies published strictly after i
(only where at least |P_i| exist with complete data over i's in-sample months), fit the same regression, and record
σ_i^future (mean over 20 random draws, seed 0). Prediction: mean(σ_i − σ_i^future) < 0, with a paired bootstrap 95%
interval excluding 0. That is, a new anomaly is less spanned by what was known when it was published than by an
equal number of anomalies found later. KILL: mean difference > 0 with interval excluding 0. Otherwise drag.
