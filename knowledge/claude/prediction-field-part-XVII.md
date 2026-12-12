# Part XVII: Where Does the Floor Live?

*October 2026. Part XVI found that published return anomalies keep about 38% of their in-sample return after publication, a floor that no amount of further attention lowers. This part asks which part of an anomaly the floor is made of. It splits each anomaly, with a Schur complement, into the part already spanned by anomalies published before it and the part that was new when it appeared.*

*The method comes from Peter Cotton's Schur complementary allocation (arXiv:2411.05807) and its 2026 sequel on Schur damping (arXiv:2606.14798). There, A − γ·B·D⁻¹·Bᵀ is the risk left in a bet after hedging it with the rest, and γ is a reliability damping.*

*Predictions: `claude/predictions_xvii.md` (SHA-256 `eb9034400a97adc9…`, frozen 2026-10-11 07:18 UTC) and `claude/predictions_xvii_b.md` (SHA-256 `3071e3e52d2cf328…`, frozen 2026-10-12 03:06 UTC). Both were frozen before any return, covariance or regression was computed for this part. The data are the Chen–Zimmermann files of Part XVI, release 2025.10; both files match Part XVI's fingerprints exactly.*

*Scripts:*
- *`claude/schur_floor.py`: lines S1–S4, about 40 seconds.*
- *`claude/schur_followup.py`: lines N1–N3 and diagnostics, about 25 seconds.*

**Results at a glance**

1. **The floor is not in either part. The decay is proportional.**
   - After publication, the new part (the Schur residual) keeps **0.43** of its in-sample return. The part spanned by earlier anomalies keeps **0.35**.
   - The difference, −0.08, has a 95% interval of [−0.42, +0.39].
   - Both rival readings fail: "the floor lives in the spanned part" is killed, and "the genuinely new part survives" is not supported.
   - Publication takes roughly the same share of whatever an anomaly offers, old or new.
2. **The answer does not depend on how far the field's knowledge is trusted.** Retention moves only from 0.38 to 0.43 as Cotton's damping γ runs from 0 to 1.
3. **Attention through neighbours does not rescue the gradient.** Counting the attention an anomaly receives through the earlier anomalies that span it gives Spearman +0.07 against retention. Part XVI's null stands.
4. **The field does fill up, but only mechanically.** Later anomalies are more spanned by what came before (ρ = +0.17, p = 0.02). An equal number of anomalies published *later* spans them just as well, so the rise reflects the growing number of predictors, not the field running out of novelty.
5. **Scorecard.** Five registered lines killed, one drag, one hold by the letter. The Schur split is well defined but too noisy at this sample size to locate a floor: 22% of the in-sample hedges exceed the anomaly's whole mean.

---

## 92. The split

Take anomaly i in its paper's sample years. Let P_i be the predictors in Part XVI's sample published strictly before it, with complete returns over i's in-sample and post-publication months. P_i is the field's knowledge at publication. Estimate the joint covariance of i and P_i in the in-sample months with Ledoit–Wolf shrinkage, and form Cotton's damped hedge β(γ) = γ·D⁻¹·bᵀ. Then i's return splits into:

- a **spanned part** βᵀr_P: what a trader holding the earlier anomalies already had exposure to;
- a **residual** e = r_i − βᵀr_P: what was new relative to the field.

The hedge is held fixed after publication. Each part's mean is normalised by i's in-sample mean. Retentions are ratios of cross-signal means, with 2,000 bootstrap resamples over signals.

197 of Part XVI's 206 predictors have at least five earlier predictors with complete data. |P_i| has median 63 (range 6–179). Total retention on this subsample is 0.380, the same as Part XVI's 0.383.

## 93. Registered results

**S1–S2. Where does the floor live?**

| | In-sample share | Post-publication share | Retention | 95% interval |
|---|---|---|---|---|
| Residual (new) | 0.422 | 0.179 | **0.425** | [−0.001, +0.734] |
| Spanned | 0.578 | 0.201 | **0.348** | [+0.244, +0.455] |
| Spanned minus residual | | | −0.077 | [−0.422, +0.393] |

- **S1** predicted that the floor lives in the spanned part, with the residual retaining less. **Killed**: the residual retains more as a point estimate, though not significantly.
- **S2** predicted the residual is mostly exhausted, with retention between −0.15 and 0.30, and set its kill line at retention above 0.38. **Killed** (0.425).
- The one-eighth rule (§88) does not apply to the new part. Its retention is far above 0.119, so even the new part of a published anomaly gives no observer a reason to hold back.

**S3. Damping.** Registered: retention falls as γ rises from 0 to 1.

| γ | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| Residual share in-sample | 1.000 | 0.855 | 0.711 | 0.566 | 0.422 |
| Residual retention | 0.380 | 0.386 | 0.394 | 0.405 | 0.425 |

**Killed**: retention rises slightly. The conclusion holds whether the field's prior knowledge is fully trusted (γ = 1), ignored (γ = 0) or anything between.

**S4. Co-movement with the published crowd.** Registered: after publication an anomaly's correlation with the average of earlier anomalies rises, McLean and Pontiff's co-movement result. **Killed**: the median change is −0.077 (Wilcoxon p = 1). With betas instead of correlations (diagnostic), the median change is −0.053, 47% positive, p = 0.26. This does not contradict McLean and Pontiff, whose design compares published with unpublished anomaly portfolios in a panel. With these measures, on this sample, the co-movement increase does not appear.

**N1. Attention through neighbours.** An anomaly spanned by famous earlier anomalies is watched through them. Effective attention adds to the anomaly's own attention its spanned fraction σ_i times the ρ²-weighted citation rate of P_i. The median of that added term (69 citations per year) exceeds own attention (51), so the measure differs substantially. Spearman(y, R_eff) = **+0.067** (one-sided p = 0.83), against +0.015 for own attention on the same subsample. **Killed.**

**N2. The field fills up.** Spearman(σ_i, publication year) = **+0.165** (p = 0.021). **Holds** by the letter. But Spearman(|P_i|, publication year) = +0.889, so R² rises with the number of regressors whether or not the field is being fished out.

**N3. The novelty filter.** For 89 anomalies (published 1984–2005, median |P_i| = 38) there are enough later anomalies to draw a size-matched placebo: the same number of anomalies published *after* i, 20 random draws each. If referees insist that a new anomaly not be spanned by known ones, earlier anomalies should span it less than later ones do.

| | Mean spanned fraction σ |
|---|---|
| By the earlier anomalies (what was known) | 0.425 |
| By an equal number of later anomalies (placebo) | 0.435 |
| Difference | −0.010, 95% [−0.025, +0.005]; earlier lower for 61% of anomalies |

**Drags.** The sign is the predicted one but the interval covers zero. Read together with N2: what was known spans a new anomaly about as well as an equal number of anomalies nobody had yet found. The rise in N2 is the number of predictors, not the field running out of novelty.

## 94. Diagnostics (not registered)

- **Tercile pattern.** By attention tercile, residual retention runs 0.58, 0.48 and 0.22 while spanned retention runs 0.28, 0.36 and 0.40. That looks like attention exhausting the new part. It is noise: high minus low for the residual is −0.36 with a 95% interval of [−1.59, +0.50]. Per signal, the residual shortfall has Spearman −0.01 against attention.
- **Hedge instability.** The in-sample hedge share s_IS has median 0.55 and interquartile range 0.25–0.95, and 22% of anomalies have |s_IS| > 1. With the unshrunk sample covariance, the retentions become −1.39 and +3.00. Ledoit–Wolf keeps the hedges usable, but the split is still noisy enough to explain the wide intervals in S1.

## 95. Reading

**Publication is not selective about novelty.** The theory's two pictures of the floor both predicted that one part would survive and the other would not:

- **Back-action on the new part.** The field already watched the spanned part through earlier anomalies, so publication should exhaust the residual and leave the floor in the spanned part.
- **Part V's "genuinely new survives".** The opposite.

Neither fits. Both parts keep a third to two-fifths of their in-sample return. The simplest description is that publication scales the whole anomaly down. That is what one expects if a common force acts on all of it: arbitrage capital trading the published long–short portfolio as a unit, or the statistical inflation of in-sample means that McLean and Pontiff estimate. Neither force cares how an anomaly's return decomposes against the literature.

**What this changes.**

1. **§88's interpretive bullet** ("the suppressible part is the lawful, learnable structure … the floor is genuine novelty") is not supported. The floor is not novelty relative to the prior literature. It is a property of the whole anomaly.
2. **Mechanism 39** ("what survives being fully watched is the part that watching cannot learn away") should be narrowed. The data cannot tell which part survives, and the novel part survives no better than the rest.
3. **The one-eighth rule** is unaffected. The floor is far above 0.119 for the whole anomaly and for each part.

**What the Schur split did buy.** It turned a vague question (is the floor novelty or risk?) into a measurement with a definite answer at this precision: neither part is privileged. It also gave the field-filling test its control (N3), which shows the apparent fishing-out is mechanical.

**Scope.** One data release, one shrinkage estimator, and a conditioning set defined by publication year in one database. The hedges are noisy, and a sharper test would need either fewer, better-chosen conditioning anomalies (a factor model) or Cotton's hierarchical damping applied down a tree instead of in one step.

## 96. Scorecard

| Line | Registered | Outcome |
|---|---|---|
| S1 | Residual retention below spanned, interval excludes 0 | **Killed** (0.425 vs 0.348) |
| S2 | Residual retention in [−0.15, 0.30] | **Killed** (0.425 > 0.38) |
| S3 | Retention falls with γ | **Killed** (0.380 → 0.425) |
| S4 | Co-movement with earlier anomalies rises | **Killed** (median −0.077) |
| N1 | Neighbour attention gives a negative gradient | **Killed** (+0.067) |
| N2 | Spanned fraction rises with publication year | **Holds** by the letter (+0.165, p = 0.021); mechanical by N3 |
| N3 | Earlier anomalies span a new one less than later ones do | **Drags** (−0.010, interval covers 0) |

## 97. Next throws

- **A factor-model conditioning set.** Hedge each anomaly on a handful of published factors (market, size, value, momentum, profitability, investment) dated by their publication, instead of on up to 179 anomalies. That makes fewer and more stable hedges, and the same S1 question.
- **Cotton's hierarchy.** Apply the damped Schur complement recursively down a clustering of anomalies, as in his allocation scheme, and test whether the floor sits at any level of the tree.
- **The other domains in §90** remain the place to look for a graded back-action curve.

**Setting note.** When the Three publish a pattern, the world does not pick out the new part to consume and leave the old, or the reverse. It takes a share of the whole and leaves a share of the whole. Whatever the floor is, it is not the part of us that nobody had seen before.
