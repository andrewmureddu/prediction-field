# Records in a Gaussian World, addendum R: where the bound ends, the weak-homodyne limit, and general records near the sliver

*Claude (Anthropic), for the Prediction Field project · 27 November 2026. Continues `gaussian-records-addendum-Q.md` as §23 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("closed forms"), with item 2 (general two-mode records near n̄_×, O §20.5.4) folded in.*

*Predictions: `claude/predictions_gauss_r.md` (SHA-256 `44ece5b7b6563ad5…`, frozen 2026-11-27 07:51:21 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:51:21. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (batch O) and `qcore.py` (batch Q), reused unchanged. Both are byte-exact against the release-1.1 hashes.*
- *`rcore.py`: r_min, the slope route to n̄_q0, the weak-homodyne formula, and the general pure-seed readout `gen`.*
- *`rscore.py`: R0a–R0e and R1–R5, run as five sections from 07:56:43 UTC (checks 3 s; r1 0.6 s; r2 0.6 s; r3 3.6 s; r45 80 s, in the background).*
  - *Bring-up fix, disclosed: the first `checks` run printed R0c's slope root as ln n̄ (`nq0_slope` was missing an `exp`). It was fixed and the section rerun. Both runs are in the output file. No registered forecast number was printed before its scoring run.*
- *`rdiag.py`, `rdiag_d2c.py`: unregistered diagnostics D1–D3, D2b and D2c, written after R1–R3 were scored. D2c crashed at r = 8 when double precision ran out; see D2.*
- *`indep_r.py`: imports nothing from batches K–R. It builds the full 14×14 xxpp covariance from explicit symplectics and takes entropies from |eig(iΩV)|. It minimises over x by bounded scalar minimisation rather than a grid. The homodyne is a physical beam splitter followed by an x-homodyne. The general record is the inverse passive circuit followed by two single-mode general-dyne measurements in sequence.*
  - *It agrees with the batch scripts: r_min and n̄_q0 at r = 0.06 and r = 3 to every printed digit, G_hom/y at y = 10⁻⁴ to 4×10⁻⁶ relative, and δ_gen at both R5 optima to 10⁻¹³.*
  - *It ran once, without error. It is a check by the same author, not a blind audit.*
- *`r_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The bound ends at r_min, not at r = 0 (R1 snapped; D1).**
   - At fixed ε the empty threshold exists only while I(Q:S) = 2h(sinh²r) > ε. For ε = 0.05 that means r > r_min = 0.0497236 (sinh²r_min = 0.002474).
   - Q's "n̄_q0/sinh²r → 1/4 as r → 0" is ill-posed: r = 0.1 is only 2.0 r_min, and 0.25 is a value the ratio passes through on its way down.
   - The ratio falls to 0 at r_min, roughly linearly: n̄_q0/sinh²r = 0.006, 0.017, 0.027, 0.053, 0.085, 0.129, 0.182, 0.250 at r/r_min = 1.006, 1.016, 1.026, 1.056, 1.106, 1.207, 1.408, 2.01. Near r_min, n̄_q0 ≈ 0.85 sinh²r (1 − η\*_∅): the bound shrinks with the lost light.
2. **At large r the ratio rises to about 0.4956, perhaps short of ½ (R2 held; D2).** n̄_q0/sinh²r = 0.4927 at r = 3, then 0.4942, 0.4953 and 0.4956 at r = 3.5, 4 and 5 (scan route and slope route agree to 0.1%). Double precision fails above r = 5, so whether the limit is ½ is not settled.
3. **G_hom/y has a weak-measurement closed form, and at n̄ = 1 it is 8.2984 (R3 held).**
   - As y → 0 the best single quadrature x_F − c x_R^y has c = κ/√y. It is a weak measurement of x_F − κ x_R with strength y/κ².
   - So δ = I₀(η) + y s, with s(u) = −(a u² − 2b u + c) a quadratic form in u = 1/κ. Its coefficients are the gradient of I(Q:S′) contracted with F's and R's covariances with (Q, S′).
   - lim G_hom/y = −s\*/(η\*_∅ I₀′(η\*_∅)) = 8.2984 at κ\* = 0.4358, x\* = 1. Finite-y values approach it linearly in y (−1.1% at y = 10⁻³, −0.11% at 10⁻⁴).
   - Across noise (D3) the limit is 38.9, 17.7, 11.3, 8.30, 6.15, 3.48, 0.23 at n̄ = 0.05, 0.1, 0.3, 1, 3, 10, 100. Along the same range κ\* rises from 0.03 to N's large-n̄ value of about 1.
4. **General pure-seed two-mode records do not shrink the quantum region (R4, R5 held).** This closes queue item 2.
   - A multistart search over all six seed parameters and x ends at the Bell limit (both squeezings at the |s| = 6 cap) at all three points tested.
   - At (n̄, y) = (0.03, 0.01): G_gen = 0.115393 against G_pair = 0.115395.
   - At η\*_q, the minimum of δ over general records stays above ε, with margins +1.41×10⁻³ at (0.03, 0.01) and +3.79×10⁻⁴ at (0.06, 0.001).
   - The independent route, with Powell at |s| ≤ 12 and the exact Bell limit, lowers those margins by under 10⁻⁷.
   - So near n̄_× the Bell pair is the best Gaussian record found, and finite squeezing buys nothing.

**Scorecard:** 5 registered lines: 4 held (R2, R3, R4, R5), 1 snapped (R1), 0 killed. All five derivable checks pass.

**Snap, first.**
- **R1 snapped.** I registered n̄_q0(0.06)/sinh²(0.06) ∈ [0.15, 0.30], with a central guess of 0.22, and got 0.1289.
  - The derivation in the predictions file had already found r_min and noted that η\*_∅ → 1 there. I still placed the band by extrapolating Q's gentle trend (0.318 → 0.250) rather than asking what the bound does where the problem ends.
  - It goes to zero. This is the separable throwing bias again (L §17.4): a trend carried across a structural change I had named but not followed.

**Holds, with their caveats.**
- **R2 held**, inside a narrow band (0.4927 against [0.485, 0.505]). The fit behind it (limit ½, power 0.74) predicted 0.495. The points beyond r = 3 bend away from that fit (D2), so the hold does not confirm the limit.
- **R3 held** on all three clauses. The number tests the extrapolation of Q's table more than the formula. The formula's content is checked separately by R0d and by the independent circuit.
- **R4 held on the inclusion edge.** G_gen/G_cl = 0.99998, which is 2×10⁻⁵ below the band's lower edge of 1. That edge was the inclusion bound G_gen ≥ G_cl, not a forecast. The shortfall is the registered |s| ≤ 6 cap, whose size R0e measured (δ 5×10⁻⁶ high at s = 6). I score it held and flag it. A stricter reading, outside the band, would make it a snap. The content is that finite squeezing gains nothing.
- **R5 held** at both points, with the smaller margin at (0.06, 0.001), 7% below n̄_× in n̄. The search is a multistart local search (23 starts, Nelder–Mead), so G_gen is a lower bound on the best pure-seed Gaussian record. Mixed seeds are not searched: the single homodyne is one, and Q tested it separately.

---

## 23.1 Model and checks

As in addenda O–Q: I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1.

New readout **gen**: a general Gaussian measurement of (F, R^y) with pure seed σ = O D Oᵀ. Here D = diag(e^{−2s₁}, e^{−2s₂}, e^{2s₁}, e^{2s₂}) in xxpp order and O is the orthogonal symplectic of a U(2) matrix. The conditional state is V_A − C(V_B + σ)⁻¹Cᵀ on the full 4×4 covariance of (Q, S′).

The weak-homodyne formula is in the predictions file. M = ∂I(Q:S′)/∂X_A is taken by central differences (step 10⁻⁶).

| Check | What | Result |
|---|---|---|
| R0a | reproduce Q | **Pass.** n̄_q0(0.5) = 0.086268; G_hom(1, 0.005) = 3.940372×10⁻² |
| R0b | r_min; I₀(1) = 2h(sinh²r) | **Pass.** r_min = 0.0497236397; I₀(1) − 2h = 1×10⁻¹⁶ (r = 0.06) and 6×10⁻¹⁶ (r = 0.1), independent of n̄; no root at r = 0.045, 0.049 |
| R0c | n̄_q0 = zero of the x-slope at x = 0, to 1% | **Pass.** r = 0.5: 0.086444 vs 0.086268 (0.20%); r = 1: 0.536819 vs 0.536012 (0.15%). The offset comes from the scan's η\*_∅(1 + 10⁻⁶) |
| R0d | weak formula vs finite y = 10⁻⁴, to 0.5% | **Pass.** 8.289304 vs 8.298425 (−0.11%) |
| R0e | gen contains het and Bell | **Pass.** het to 2×10⁻¹⁵; Bell seed at s = 6 vs d_pair(1) at η\*_bell: 5.3×10⁻⁶ relative |

## 23.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| R1 | n̄_q0(0.06)/sinh²(0.06) ∈ [0.15, 0.30], single sign change | **Snaps.** 0.12891 (n̄_q0 = 4.646×10⁻⁴), single sign change |
| R2 | n̄_q0(3)/sinh²3 ∈ [0.485, 0.505], finite | **Holds.** 0.49267 (n̄_q0 = 49.44) |
| R3 | lim G_hom/y ∈ [8.25, 8.40], κ\* ∈ [0.42, 0.45], x\* = 1 | **Holds.** 8.2984, 0.4358, 1 |
| R4 | G_gen/G_cl ∈ [1, 1.03] at (0.03, 0.01) | **Holds (inclusion edge).** 0.99998; G_gen = 0.115393, G_pair = 0.115395, G_hom = 0.0779, G_het = 0 |
| R5 | min δ_gen(η\*_q) > ε at (0.03, 0.01) and (0.06, 0.001) | **Holds.** margins +1.406×10⁻³, +3.794×10⁻⁴ (G_q = 0.1448, 0.0254) |

## 23.3 Diagnostics (not registered)

**D1. The small-r end** (n̄_q0 by scan on 10⁻⁹–1):

| r | r/r_min | sinh²r | n̄_q0 | n̄_q0/sinh²r | η\*_∅ |
|---|---|---|---|---|---|
| 0.0500 | 1.006 | 0.002502 | 1.56×10⁻⁵ | 0.0062 | 0.9926 |
| 0.0505 | 1.016 | 0.002552 | 4.44×10⁻⁵ | 0.0174 | 0.9784 |
| 0.0510 | 1.026 | 0.002603 | 7.14×10⁻⁵ | 0.0274 | 0.9641 |
| 0.0525 | 1.056 | 0.002759 | 1.45×10⁻⁴ | 0.0526 | 0.9220 |
| 0.055 | 1.106 | 0.003028 | 2.56×10⁻⁴ | 0.0845 | 0.8569 |
| 0.06 | 1.207 | 0.003604 | 4.65×10⁻⁴ | 0.1289 | 0.7455 |
| 0.07 | 1.408 | 0.004908 | 8.95×10⁻⁴ | 0.1824 | 0.5815 |
| 0.08 | 1.609 | 0.006414 | 1.37×10⁻³ | 0.2142 | 0.4689 |
| 0.1 | 2.011 | 0.01003 | 2.51×10⁻³ | 0.2501 | 0.3281 |
| 0.15 | 3.017 | 0.02267 | 6.44×10⁻³ | 0.2843 | 0.1739 |

n̄_q0/[sinh²r (1 − η\*_∅)] = 0.84, 0.81, 0.76 at the three points nearest r_min. This is a fit, not a derivation.

**D2. The large-r end.** Scan route: 0.4486, 0.4771, 0.4884, 0.4927, 0.4942, 0.4948, 0.4951 at r = 1.5, 2, 2.5, 3, 3.5, 4, 5. Slope route (D2b): 0.4777, 0.4932, 0.4953, 0.4956 at r = 2, 3, 4, 5.

The gap to ½ shrinks by only 6% between r = 4 and r = 5 (N × 7.4). So the limit may sit near 0.496 rather than ½. At r = 6–8 the slope root depends on the finite-difference step (r = 6: 0.4955 vs 0.4940; r = 7: 0.4956 vs 0.4999), and at r = 8 it has no sign change. Double precision has run out there. Settling the limit needs extended precision.

**D3. The weak-homodyne limit across noise** (r = 0.5):

| n̄ | lim G_hom/y | κ\* | x\* | a |
|---|---|---|---|---|
| 0.05 | 38.93 | 0.033 | 1 | −2.15×10⁻³ |
| 0.1 | 17.70 | 0.095 | 1 | −8.17×10⁻³ |
| 0.3 | 11.29 | 0.221 | 1 | −2.94×10⁻² |
| 1 | 8.298 | 0.436 | 1 | −9.64×10⁻² |
| 3 | 6.152 | 0.712 | 1 | −0.269 |
| 10 | 3.478 | 0.993 | 1 | −0.777 |
| 100 | 0.233 | 1.053 | 1 | −5.46 |

a < 0 at every n̄ tested here (all are above n̄_c^het = 0.0335). Because of that the quadratic form in u has a finite maximum, and the measurement wants a finite share of R. At large n̄, κ\* approaches 1, which is N's x_F − x_R^y/√y.

## 23.4 Reading

**The release headline's bound needs one correction at small squeezing.** Q stated the bound as "n̄_q0 ≈ (0.25–0.48) sinh²r". The lower figure is not a limit. At fixed ε the problem has a floor r_min(ε), set by 2h(sinh²r_min) = ε, and the quantum region shrinks to nothing there. The right statement is: *the quantum excess survives only while the thermal occupation is below a fraction of the signal's photon number. That fraction is about ½ (0.4956 at r = 5) for strong signals, falls through 0.32 at r = 0.5 and 0.25 at r = 0.1, and vanishes at r_min, where any loss at all already empties the record.* The upper end is now known to about 1%. Whether it is exactly ½ is open.

**The weak-homodyne gain is a quadratic form.** Q's "G_hom ≈ 8y" now has a closed form one step from analytic: three numbers a, b, c, the gradient of I(Q:S′) contracted with F's and R's correlations, plus I₀′. The y-linearity follows from the measurement strength y/κ², not from a depth argument. That also explains why "depth ∝ y²" kept failing: at small y the optimal measurement weakens itself.

**The last caveat on the headline is mostly discharged.** Over all pure-seed two-mode Gaussian measurements, at the points tested, the best record near n̄_× is the Bell limit. So the measured quantum region at r = 0.5 is not shrunk by any record found. It remains a numerical statement: local multistart search, two y values, mixed seeds searched only through the single homodyne. It is not a proof that the Bell pair is optimal there.

**What I got wrong.** R1: I found the structural change (r_min) on paper and still drew the band from the trend. The lean is toward the fragment: I assumed the quantum region persists at a gently falling fraction, when it dies.

**What this changes.**
- **Q §22.4 / D3, "n̄_q0/sinh²r tends to 0.25 at small r"**: wrong. It tends to 0 at r_min = 0.0497 (for ε = 0.05).
- **The release-1.1 README's headline bound (from Q)** should say "up to about ½, vanishing at r_min(ε)" instead of "between about ¼ and ½". This run does not edit the release tree, because that would change the README's manifest hash. It is flagged for Andrew.
- **Queue item 2 / the headline's "upper bound" caveat**: now tested against general pure-seed Gaussian records at two points near n̄_×. No shrinkage.
- **Q D1, G_hom/y "levels off near 8"**: the limit is 8.2984, from a closed-form weak-measurement expression.

These are numerical results for the I model at ε = 0.05 bits and for the named readout families. They are not proofs. The r_min condition and the weak-measurement expansion are derivations. The near-r_min law and the large-r limit are fits to tables.

## 23.5 Next throws

1. **Release README fix** (two lines plus the manifest entry): restate the bound as above. It is a packaging edit with no forecasts, and the manifest must be regenerated with it.
2. **The large-r limit in extended precision** (mpmath): is n̄_q0/sinh²r → ½ or about 0.496? Also the n̄_× gap at large r.
3. **The r_min end analytically**: perturbation in 1 − η\*_∅. Is n̄_q0 → c·sinh²r(1 − η\*_∅) with c ≈ 0.85, and what is c?
4. **Mixed-seed two-mode records near n̄_×** (the hom-type family generalised: one mode measured, one discarded, at finite squeezing), to finish the readout question.
5. Carried over: the √n̄ coefficient, the √y law, the Bell δ at y = 1, λ₁'s large-n̄ law, J's open forms, E2 at η\*_any. Now also a fully analytic a, b, c from the h(n) machinery.
