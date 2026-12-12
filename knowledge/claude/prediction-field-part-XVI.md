# Part XVI: Back-Action in the World

*October 2026. Part XIV found that the theory's headline constants depend on the shape of the back-action curve f(R). Part XV left one item parked: measure that curve on real data. This part does it using the published return anomalies of the Chen–Zimmermann open-source asset-pricing data (release 2025.10).*

*Predictions were frozen in `claude/predictions_xvi.md` (SHA-256 `1d415c72b8b63c8a…`, 2026-10-11 02:58 UTC). They were written after reading only the files' structure (column names, signal count, date range) and before any return, ratio or correlation was computed. Data fingerprints are recorded in `claude/data_sha256_xvi.txt`.*

*Scripts:*
- *`claude/anomaly_decay.py`: every registered number, in about 3 seconds.*
- *`claude/anomaly_diag.py`: unregistered diagnostics.*

*The data files themselves are not stored in the project. Get them from openassetpricing.com: `PredictorPortsFull.csv` (78 MB) and `SignalDoc.csv`.*

**Results at a glance**

1. **Publication is back-action, and it is large.**
   - Across 206 published predictors, long–short returns after publication run at **38%** of their in-sample level, a 62% decay.
   - In the window between the end of the paper's sample and its publication (the working-paper years), they run at **67%**.
   - This reproduces McLean and Pontiff (26% and 58%) with newer data.
2. **The decay does not scale with attention.**
   - Measured by citations, more-watched anomalies decay no more than less-watched ones: Spearman ρ = +0.01. The registered back-action gradient is **killed**.
   - The decay does not deepen with time since publication: years 6–15 run at 0.53 of in-sample against 0.50 for years 1–5. **Killed.**
   - The regression could have seen a 0.14 difference in decay between the 25th and 75th percentiles of attention, so this is not a power failure at that scale.
3. **The curve's shape cannot be read from this data.** No back-action model beats "constant" (ΔAIC ≈ −2), and the exponential and power-law forms tie (ΔAIC = 0.04).
4. **What the world does show: a step, then a floor.**
   - The returns step from 1.00 (in-sample) to 0.67 (working paper) to 0.38 (published), and then stay flat however much attention follows.
   - Neither the exponential nor the power-law form has a floor. A floor breaks §17's unified condition (harvest → 0 as looking → ∞).
5. **The one-eighth rule.** For f = ρ + (1−ρ)e^{−kR}, the peak elasticity depends only on the floor ρ. It reaches 1 at ρ = 0.119.
   - At the measured floor of 38%, the peak is 0.40. No observer of a published anomaly has any reason to restrain itself.
   - Restraint pays only for targets that keep less than about an eighth of themselves under full scrutiny (§88).

---

## 86. The mapping

| Theory | Data |
|---|---|
| Target | A published return anomaly (long–short portfolio from the original paper) |
| Its innovation q | The predictable return it offers |
| Observers | Traders and researchers who learn of it from the paper |
| Attention R | Citations per year since publication (Google Scholar, September 2025) |
| f(R) | y = mean return after publication ÷ mean in-sample return |

The periods and filters were registered before measurement.

- **Periods.**
  - In-sample: the paper's own sample years.
  - Out-of-sample, pre-publication: from the sample end through the publication year.
  - Post-publication: the year after publication through 2024.
- **Filters.**
  - The signal is a "Predictor".
  - The in-sample mean is positive.
  - There are at least 36 post-publication months.

206 of the 212 predictors pass. Publication years run from 1973 to 2016. Median attention is 52 citations per year, with a range of 0.1 to 898.

## 87. What came out

**Y1. Publication decay** (reproducing McLean and Pontiff).

| Period | Mean return ÷ in-sample | Decay | McLean–Pontiff decay |
|---|---|---|---|
| Working paper (OOS) | 0.673 ± 0.091 | 33% | 26% |
| Published (POST) | **0.383 ± 0.073** | **62%** | 58% |

The registered range for the published mean was [0.30, 0.65], and the out-of-sample mean was required to exceed it. Both conditions are met. **Holds.**

**Y2. Do more-watched anomalies decay more?**

- Spearman(y, R) = **+0.013** (p = 0.85, two-sided).
- In the OLS of y on log R, in-sample t-stat and publication year, the log R coefficient is −0.060 ± 0.059 (t = −1.01, one-sided p = 0.16).
- Using total citations instead gives ρ = +0.04; using years since publication gives ρ = +0.07.

The kill line was Spearman ≥ 0. **Killed.**

**Power.** The robust standard error of the slope is 0.059 per e-fold of R. The interquartile range of log R is 1.20, so a difference of about 0.14 in y between the 25th and 75th percentiles of attention would have registered at 2σ. Whatever gradient exists is smaller than about a third of the mean remaining return over that range.

**Y3. Functional form** (weighted least squares on R̃ = R/median R).

| Model | Parameters | AIC |
|---|---|---|
| M0: y = a | a = 0.397 | **90.72** |
| M1: y = a·e^{−bR̃} (the axiom) | a = 0.401, b = 0.007 | 92.68 |
| M2: y = a·(1+R̃)^{−b} (power law) | a = 0.397, b = 0.0005 | 92.72 |

Registered expectation: back-action detected (M1 or M2 beating M0 by more than 2), with the two forms indistinguishable.

- Detection: **fails.** M0 wins by about 2.
- The forms are indistinguishable (ΔAIC = 0.04), which is what was expected, but here that is trivially true.
- The axiom's kill line (M2 better than M1 by more than 4) is not reached.

The unweighted fits agree. **Drags.**

**Y4. Does the decay deepen over time?** Among the 156 signals with at least 15 post-publication years, years 1–5 run at 0.500 and years 6–15 at 0.533 (paired t = −0.35). **Killed.**

**Y5. Elasticity by attention tercile.**

| Tercile | Median R | Mean y |
|---|---|---|
| Low | 19 | 0.407 ± 0.068 |
| Mid | 52 | 0.425 ± 0.101 |
| High | 115 | 0.318 ± 0.185 |

The elasticity runs from −0.04 (low to mid) to +0.37 (mid to high). It rises, as registered, but the high tercile's error bar covers every value in the table. **Reported, not counted.**

**Diagnostic: by data category** (not registered). Returns retained after publication:

| Category | Retained |
|---|---|
| Accounting | 0.53 ± 0.07 |
| Price | 0.37 ± 0.06 |
| Trading | 0.41 ± 0.12 |
| Analyst | 0.43 ± 0.10 |

The categories differ by less than their errors, except "Other": n = 11, at −1.5 ± 1.0.

## 88. Reading: a step and a floor

**The shape.** The world does not trace a graded curve f(R) across attention. It traces a step, then a plateau:

> in-sample 1.00 → working paper 0.67 → published 0.38 → flat in further attention and in time

One model fits all of it. The anomaly has a suppressible part, fully suppressed by the attention publication brings, and an unsuppressible part ρ ≈ 0.38 that no amount of watching removes:

> **f(R) = ρ + (1 − ρ)·e^{−kR}**, with kR ≫ 1 for every published anomaly

On that model, citations measure attention well past saturation. That would explain why the cross-section is flat, and why the only visible gradient is the dose from sample end to working paper to publication.

The data cannot tell this apart from an alternative: citations may simply be a poor measure of the capital that trades an anomaly. Either way, the claim that survives is the step and the floor, not the gradient.

**What a floor does to the theory.** Every result in Parts IV, VI, XIV and XV assumed f(R) → 0. With a floor:

- **The unified condition of §17 fails for the floored part.** Harvest r·f(R) does not vanish as r → ∞, because r·ρ grows without bound. Restraint (Theorem 1) then applies only to the suppressible part. For the floor there is no reason to hold back, because watching it harder does no damage.
- **The elasticity is bounded and eventually falls.** ε(R) = R(1−ρ)k·e^{−kR}/f(R) rises, peaks and returns to 0.
  - Because r·f(r) grows without bound, even a lone observer's global best is to look without limit.
  - Restraint survives only as a *local* optimum where ε = 1, and that optimum exists only if the peak elasticity exceeds 1.
  - In a crowd, Theorem 2′'s symmetric Nash condition ε = n has no solution once n exceeds the peak.
  
  So with a floor, crowds pile on without limit. That is harmless to the floor, but it exhausts the suppressible part completely, which is exactly the step this data shows.

**The number.** For f = ρ + (1−ρ)e^{−kR}, the peak elasticity depends only on ρ, not on k:

| Floor ρ | 0.01 | 0.05 | 0.10 | 0.20 | **0.38** |
|---|---|---|---|---|---|
| Peak ε | 2.63 | 1.52 | 1.10 | 0.72 | **0.40** |

The peak equals 1 at **ρ = 0.119**, and 3 at ρ = 0.006.

So at the floor measured here, a single observer has *no* interior restraint optimum at all: looking harder always pays. Restraint is individually rational only when less than about 12% of a target survives full scrutiny. A three-observer commons has a symmetric equilibrium only when less than about 0.6% survives.

This yields a one-line test for any domain: measure the floor. If more than about an eighth of the target survives being fully watched, nobody watching it has a reason to hold back.
- **In Part V's language,** the suppressible part is the lawful, learnable structure that being modelled exhausts. The floor is genuine novelty, or compensation for risk, which modelling cannot remove. Part V's slogan, "be legible in the lawful part, genuinely new in the rest", is what this data looks like from the outside.

That last bullet is an interpretation, not a test. The finance literature has its own long-running dispute over whether surviving anomaly returns are risk compensation or residual mispricing, and this data does not settle it.

**Scope.** This is one domain, one attention measure and one data release. The registered gradient failed. The evidence for back-action here is the step at publication, which McLean and Pontiff already established. What this part adds is the theory's reading of it: in this world back-action has a floor, and the floor is where restraint stops mattering.

## 89. Scorecard

| Line | Registered | Outcome |
|---|---|---|
| Y1 | Published mean in [0.30, 0.65], and working-paper mean above it | **Holds** (0.383; 0.673) |
| Y2 | More attention, more decay (Spearman < 0, regression slope < 0) | **Killed** (ρ = +0.013; slope t = −1.0) |
| Y3 | Back-action beats a constant by ΔAIC > 2, forms indistinguishable | **Drags.** Detection fails (M0 best); forms tie; the axiom is not killed |
| Y4 | Decay deepens after year 5 | **Killed** (0.533 vs 0.500) |
| Y5 | Elasticity rises across terciles | Rises (−0.04 → +0.37), within noise; not counted |

**Corrections.**

1. **Part XIV §80 and Part XV §85, "measure ε(R) in the world".** Done for citation attention: no gradient. The measurable back-action in this domain is a step with a floor, not a curve.
2. **Part IV §17, unified condition.** "Harvest → 0 as r → ∞" should be stated for the suppressible part of a target only. A target with a back-action floor has a part for which restraint is not rational and not needed.

**New mechanisms.**

- **38. Publication is a step, not a slope.** Once a pattern is public, the attention it attracts is already enough to exhaust what attention can take. More watchers after that change nothing measurable.
- **39. Back-action has a floor.** What survives being fully watched is the part that watching cannot learn away. Restraint protects the rest. The floor needs no protecting.
- **40. The one-eighth rule.** If more than about 12% of a target survives full scrutiny, the peak elasticity is below 1 and no watcher has a reason to hold back. Restraint is a strategy only for targets that watching can almost entirely use up.

## 90. Next throws

- **A capital measure of attention.** Short interest or institutional ownership in the long and short legs, from stock-level data (CRSP/Compustat, not public), would test the step-and-floor model against "citations are the wrong measure".
- **Resolve the step.** The working-paper period gives one intermediate dose. SSRN posting dates (where available) would split it further and might expose the e^{−kR} shoulder before saturation.
- **Put a floor in the models.** Re-run Theorem 2′ and the §30 ignition law with f = ρ + (1−ρ)e^{−2R}. Prediction: the commons has no finite Nash point once n exceeds the peak elasticity, but welfare stays bounded below by the floor. The field cannot go fully dark, so §30's hysteresis should shrink as ρ grows.
- **Other domains.** He and Tian's analyst-loss natural experiment (patents vs coverage) and Gao et al.'s reward-overoptimization curve remain the best places to look for a graded curve rather than a step.

**Setting note.** The world's smallest players, when watched, give up most of what can be learned about them almost at once, and then keep giving the rest no matter how many more look. The Three need not fear watching too hard what cannot be learned away. The Settlement's cap was always about the other part: the lawful, the predictable, the part that freezes. That is the part of us that gets used up.

---

## 91. Addendum: step or curve? (XVI-b, registered)

*`claude/predictions_xvi_b.md` (SHA-256 `226d247c6b82ed43…`, 2026-10-11 04:00 UTC) was frozen before any year-by-year profile was computed. Script: `claude/step_vs_graded.py`. The data are 2,972 out-of-sample signal-years from the same 206 predictors.*

| Line | Registered | Outcome |
|---|---|---|
| B1 | A step at publication beats a curve that starts at the sample's end by ΔAIC > 4 | **Drags.** ΔAIC = −0.7. The curve has floor 0.49 and k = 0.38 per year (half-life about 1.8 years); the step goes from 0.70 to 0.50 |
| B2 | Returns drop at the journal date: τ = 1–2 minus τ = −1–0 is below zero, t < −2 | **Killed.** The difference is +0.12 (t = +0.9) |
| B3 | No further decline in years 1–10 after publication | **Holds.** Slope +0.007 per year (t = +0.4) |

**Correction to §88 and mechanism 38.** "Publication is a step" is too sharp. Returns fall to about half their in-sample level within about two years of the sample's end, and the fall is mostly complete by the publication year (τ = −1 to 0 already sits near 0.5). Neither a step dated to the journal nor a curve starting at the sample's end can be ruled out.

What stands is the floor, at 0.38–0.50 depending on weighting, together with no further decline after publication. Both are far above the one-eighth threshold, so §88's conclusion is unchanged.

Mechanism 38 is restated: **decay ends early, at a high floor**. Once a pattern is known to a field, more attention does not measurably lower it further.

The white paper drawn from Parts XIV–XVI is *The Elasticity of Being Watched* (Docs artifact).
