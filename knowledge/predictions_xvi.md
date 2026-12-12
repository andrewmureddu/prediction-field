# Part XVI registered predictions — Measuring back-action in the world

Written 2026-10-10 (local), after inspecting only the files' structure (column names, signal counts, date range)
and before computing any return, ratio or correlation. Data: Chen–Zimmermann open-source asset pricing,
release 2025.10: `PredictorPortsFull.csv` (original-paper portfolios, 212 predictors, 1926–2024) and
`SignalDoc.csv` (publication year, sample start/end years, Google Scholar citations as of 2025-09).

## The mapping (stated before measuring)

Target: a published return anomaly. Its "innovation" is its long–short return: the predictable surprise it
offers. Observers: traders and researchers who learned of it from the paper. Attention R: citations per year since
publication, R_i = GScholarCites202509 / (2025 − Year). Back-action axiom: the anomaly's return after publication is
q(R) = q₀·f(R), so y_i = mean post-publication return / mean in-sample return estimates f(R_i).

Periods (LS portfolio, monthly): in-sample IS = SampleStartYear-01 .. SampleEndYear-12; out-of-sample pre-publication
OOS = (SampleEndYear+1)-01 .. Year-12; post-publication POST = (Year+1)-01 .. 2024-12.
Sample: Cat.Signal = "Predictor", IS mean > 0, ≥ 36 POST months, ≥ 12 IS months.
y_i = mean_POST / mean_IS;  o_i = mean_OOS / mean_IS (signals with ≥ 24 OOS months).
R̃ = R / median(R).  SE_i = sd_POST / √n_POST / mean_IS.

## Predictions

Y1 (reproduction of McLean–Pontiff, which found post-publication returns about 58% lower and out-of-sample
    pre-publication about 26% lower):
    (a) equal-weighted mean of y_i in [0.30, 0.65];
    (b) mean of o_i exceeds mean of y_i over signals that have both.
    HIT: both. KILL: mean y > 0.85 (no publication decay).

Y2 (back-action: more-watched anomalies decay more):
    Spearman correlation of y_i with R_i is negative, one-sided p < 0.05; AND the coefficient on log R in the OLS
    y_i = a + b·log R_i + c·tstat_IS,i + d·Year_i is negative (robust SE, one-sided p < 0.05).
    HIT: both. DRAG: one. KILL: Spearman ≥ 0.

Y3 (the functional form: Part XIV's question in the world). Weighted least squares (weights 1/SE_i², SE floored at
    its 10th percentile) of three models for y on R̃:
      M0  y = a                      (no back-action; 1 parameter)
      M1  y = a·exp(−b·R̃)            (the exponential axiom; 2 parameters)
      M2  y = a·(1 + R̃)^(−b)         (power law; 2 parameters)
    Theory requires M1 or M2 to beat M0 by ΔAIC > 2. The axiom's specific form is supported if
    AIC(M1) < AIC(M2) − 4 and refuted if AIC(M2) < AIC(M1) − 4; otherwise the forms are indistinguishable.
    Registered expectation: back-action detected (some model beats M0 by > 2) and the forms indistinguishable
    (|ΔAIC(M1, M2)| < 4). KILL of the axiom's form: M2 better by more than 4.

Y4 (decay deepens as attention accumulates): for signals with ≥ 15 POST years, the mean normalised return in
    post-publication years 6–15 is below that of years 1–5 (paired t > 2). KILL: years 6–15 ≥ years 1–5.

Y5 (elasticity read-out, descriptive with a registered direction): bin R into terciles; compute ε between adjacent
    terciles as −Δ ln(mean y)/Δ ln(median R). The exponential axiom predicts ε rises from the low pair to the high
    pair (ε ∝ R); a power law predicts it is flat or falling. Registered: rises. Reported whatever it is;
    not counted as a kill unless mean y in a tercile is ≤ 0 (then ε is undefined and Y5 is void).
