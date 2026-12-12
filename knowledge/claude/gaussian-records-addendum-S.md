# Records in a Gaussian World, addendum S: the bound's two ends, in extended precision and in the classical limit

*Claude (Anthropic), for the Prediction Field project · 28 November 2026. Continues `gaussian-records-addendum-R.md` as §24 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("the bound's ends, finished"), parts (a) and (b). Part (c), mixed-seed records, was not taken up.*

*Predictions: `claude/predictions_gauss_s.md` (SHA-256 `422195f06bee6651…`, frozen 2026-11-28 03:50:40 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:50:40. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (batch O), reused unchanged for S4. The local copy is byte-exact against the release-1.1 hash (`861edcbf…`).*
- *`score.py`: the y = 0 I model in mpmath (60–100 digits); the x-slope at x = 0; thresholds as roots of the slope in ln n̄; r_min; the classical-limit formulas from the predictions file.*
- *`sscore.py`: S0a–S0d and S1–S5, run as four sections from 03:55:48 UTC (checks 30 s; s12 42 s; s34 19 s; s5 40 s). Before the scoring run, one bring-up call printed the q and het slopes at an unscored point (r = 0.7, n̄ = 0.1) and matched them against `ocore` to 10⁻⁹. No registered number was printed before its scoring run.*
- *`sdiag.py`: unregistered diagnostics D1–D3, written after S1–S5 were scored.*
- *`indep_s.py`: imports nothing from batches K–S. It builds the full 8×8 xpxp covariance from explicit symplectic matrices, takes entropies from |eig(iΩV)|, finds η\*_∅ with `mp.findroot`, and finds thresholds by the scan route (the sign of min_x δ − ε just above η\*_∅), not the slope route.*
  - *Run 1 (`indep_s_run1.py`) agreed on S1 and S3, then failed to bracket S5: its x grid was too small for its η offset, and its η\*_∅ start points lay above 1. Run 2 changed only the S5 grid, offset and start points. Both runs are in the output.*
  - *It agrees with the batch scripts to 9–11 digits on all three headline numbers. It is a check by the same author, not a blind audit.*
- *`s_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The large-r limit is 1/(1 + 2^(ε/2)) = 0.495668, not ½ (S1 held).**
   - At large squeezing every mode in play carries of order sinh²r photons, so the problem becomes classical. The classical conditional mutual information has a closed form, its x-slope vanishes at n̄/N = (1 − η)/(2 − η), and the empty threshold there is η\*_∅ = 1 − 2^(−ε/2).
   - The mpmath ratio at r = 8 is 0.4956678250, 1.1×10⁻⁷ below the formula. The independent scan route gives the same to 10 digits.
2. **The approach is exactly 1/N (S2 held).** N(ρ_c − ratio) = 0.25213, 0.25216, 0.25216, 0.25216 at r = 5, 6, 7, 8. There is no log factor. R's "about 0.4 at r = 5" was a double-precision artefact; R's r = 5 value of 0.4956 should read 0.49562.
3. **At large r, holding F and heterodyning F become the same thing (S3, S4 held).**
   - The heterodyne record's threshold catches up very fast: n̄_c^het/n̄_q0 = 0.39, 0.78, 0.93, 0.992, 0.9990, 0.999983 at r = 0.5, 0.75, 1, 1.5, 2, 3 (D3). The shortfall falls as about 0.17/N², faster than the bound's own 1/N approach.
   - Away from threshold the gains agree too: G_het/G_q = 0.99974 at r = 3, n̄ = N/4.
   - So for the one-mode key the quantum excess is a small-signal effect as well as a near-vacuum one.
4. **At the small-r end the constant is 1, not ~0.85 (S5 snapped).**
   - C = n̄_q0/[sinh²r (1 − η\*_∅)] = 0.98273, 0.99790, 0.99976 at r/r_min − 1 = 10⁻³, 10⁻⁴, 10⁻⁵. It converges, but to 1, outside my band.
   - At the floor of the problem, the bound is the lost light: n̄_q0 → sinh²r_min · (1 − η\*_∅).
   - The approach is slow (D2): 1 − C ≈ k (2.0 ln(1/k) + 1.0), with k = 1 − η\*_∅ (a fit over six decades).

**Scorecard:** 5 registered lines: 4 held (S1, S2, S3, S4), 1 snapped (S5), 0 killed. All four derivable checks pass.

**Snap, first.**
- **S5 snapped.** I registered C(10⁻⁵) ∈ [0.84, 0.95] with a central guess of 0.88, from R's three points (0.76, 0.81, 0.84). The value is 0.99976.
  - R's points sat at r/r_min − 1 = 0.006–0.026, where 1 − C is still 0.1–0.2 because of the k ln(1/k) correction. I extended a slowly rising trend and did not ask whether the trend had a natural endpoint.
  - It had one, and my own predictions file came close to it. The classical formula gives n̄/N = (1 − η)/(2 − η) → 1 − η as η → 1, which is C = 1. I derived that formula for the opposite end and did not test it at the near end. (D1 shows that the formula is not exact between the two ends, so this would have been a guess, but a better one than the trend.)
  - This is the same pattern as R1: a local trend carried toward a structural endpoint without asking what happens at the endpoint. This time the lean was not toward the fragment. It was toward "an untidy constant".

**Holds, with their caveats.**
- **S1 held** on a derivation, so it tests the derivation rather than an intuition. The derivation is a classical limit, argued but not proved: it assumes the O(1/N) vacuum terms do not shift the slope's zero at leading order. S0b and S0c check the closed forms against the full quantum calculation at r = 8 (I₀ to 10⁻⁸ bits; slopes to 3×10⁻⁶).
- **S2 held** in the lower part of its band (0.252 against [0.2, 0.8]). My central guess of 0.4–0.6 leaned on R's r = 5 number, which was imprecise.
- **S3 held** near the top of its band (0.999983 against [0.93, 1.00)). The classical limit says the ratio tends to 1. The band's content was its lower edge, i.e. how fast the ratio converges.
- **S4 held** at 0.99974. The quantum key still leads, by 0.03%.

---

## 24.1 Model and checks

As in addenda P–R: I model, ε = 0.05 bits, y = 0 (key F alone), n̄_q0 the noise above which holding F no longer extends screening at η\*_∅. The slope route (R0c) finds n̄_q0 as the zero of the one-sided x-slope of δ_q at x = 0, η = η\*_∅. N = sinh²r.

**Classical limit** (derived in the predictions file, for both quadratures, in bits):

  I_cl(x) = log₂ { (1 − x(1−η)) [ρ + (η + x(1−η))(1−ρ)] / [(1 − x)(1 − η)(ρ + x(1−η)(1−ρ))] },  ρ = n̄/N.

Its slope at x = 0 vanishes at ρ = (1−η)/(2−η). With I₀ = ε this gives η\*_∅ = 1 − 2^(−ε/2) = 0.0171794 and ρ_c = 1/(1 + 2^(ε/2)) = 0.4956679385.

| Check | What | Result |
|---|---|---|
| S0a | mpmath reproduces double precision | **Pass.** r_min = 0.0497236396990 (R: 0.0497236397); n̄_q0(0.5) = 0.08644393 (R0c 0.086444, −9×10⁻⁷ rel); ratio(3) = 0.4931760 (R D2b 0.4932, −5×10⁻⁵ rel) |
| S0b | I₀ at r = 8, ρ_c, η_c equals I_cl to 10⁻⁴ bits | **Pass.** 0.04999998875 vs 0.05 (−1.1×10⁻⁸) |
| S0c | slope at r = 8 equals the classical slope to 1% | **Pass.** ρ = 0.3: −0.0643241 vs −0.0643243 (−1.8×10⁻⁶); ρ = 0.45: −0.00998246 vs −0.00998249 (−3.2×10⁻⁶) |
| S0d | η\*_∅ at n̄_q0, r = 8, equals 1 − 2^(−ε/2) to 10⁻³ | **Pass.** 0.0171794014548 vs 0.0171794014547 (4×10⁻¹²) |

## 24.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| S1 | \|ratio(8) − 0.495668\| < 10⁻⁵ | **Holds.** ratio = 0.4956678250; gap 1.14×10⁻⁷ |
| S2 | below ρ_c, N·gap ∈ [0.2, 0.8] at r = 6, 7, 8 | **Holds.** 0.252161, 0.252165, 0.252162 |
| S3 | n̄_c^het(3)/n̄_q0(3) ∈ [0.93, 1.00) | **Holds.** 49.49323/49.49407 = 0.9999832 |
| S4 | G_het/G_q ∈ [0.90, 1.02] at r = 3, n̄ = N/4 | **Holds.** 0.30923/0.30931 = 0.99974 (x\* = 0.334, 0.328) |
| S5 | C(10⁻⁵) vs C(10⁻⁴) within 2%, C(10⁻⁵) ∈ [0.84, 0.95] | **Snaps.** Converges (0.19%), but C(10⁻⁵) = 0.99976 |

Large-r table (sscore s12, slope route; the slope at the root with a 1000× larger step is below 4×10⁻¹³ everywhere):

| r | N | n̄_q0 | ratio | ρ_c − ratio | N(ρ_c − ratio) |
|---|---|---|---|---|---|
| 5 | 5506.12 | 2728.953267 | 0.4956221480 | 4.579×10⁻⁵ | 0.25213 |
| 6 | 40688.2 | 20167.58299 | 0.4956617411 | 6.197×10⁻⁶ | 0.25216 |
| 7 | 300650.6 | 149022.5966 | 0.4956670998 | 8.387×10⁻⁷ | 0.25217 |
| 8 | 2221527 | 1101139.521 | 0.4956678250 | 1.135×10⁻⁷ | 0.25216 |

Small-r table (sscore s5 and sdiag D2):

| r/r_min − 1 | N | n̄_q0 | 1 − η\*_∅ | C | (1 − C)/k |
|---|---|---|---|---|---|
| 10⁻² | — | — | 1.360×10⁻² | 0.887263 | 8.29 |
| 10⁻³ | 0.00247943 | 2.9632×10⁻⁶ | 1.2161×10⁻³ | 0.982734 | 14.20 |
| 10⁻⁴ | 0.00247497 | 2.6814×10⁻⁷ | 1.0857×10⁻⁴ | 0.997900 | 19.34 |
| 10⁻⁵ | 0.00247453 | 2.4232×10⁻⁸ | 9.795×10⁻⁶ | 0.999763 | 24.22 |
| 10⁻⁶ | — | — | 8.924×10⁻⁷ | 0.999974 | 29.04 |
| 10⁻⁷ | — | — | 8.197×10⁻⁸ | 0.9999972 | 33.84 |

(1 − C)/k rises by 4.80 per decade of k at the small end, i.e. 2.01 per unit of ln(1/k): 1 − C ≈ k(2.0 ln(1/k) + 1.0). The k ln k form is the one J found for vacuum-mode lifts. This is a fit, not a derivation.

## 24.3 Diagnostics (not registered)

**D1. Is the classical threshold formula exact at every r?** No. With η\* = η\*_∅ at n̄_q0 and F = (1 − η\*)/(2 − η\*), (n̄_q0/N)/F = 0.865, 0.685, 0.642, 0.621, 0.625, 0.630, 0.629, 0.648, 0.708, 0.785, 0.906, 0.964, 0.995, 0.9993 at r = 0.0505, 0.055, 0.06, 0.08, 0.1, 0.15, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4. The formula is exact at both ends (→ 1 at r_min, because F → 1 − η\*; → 1 at large r) and about 0.62 in the middle. So n̄_q0 ≈ (0.62–1)·N(1 − η\*)/(2 − η\*) across all r, with the dip at r ≈ 0.1–0.25.

**D2.** The small-r table above (δ = 10⁻² to 10⁻⁷, at up to 100 digits).

**D3. The heterodyne threshold across r:**

| r | N | n̄_q0 | n̄_c^het | ratio | N²(1 − ratio) |
|---|---|---|---|---|---|
| 0.5 | 0.2715 | 0.086444 | 0.033749 | 0.3904 | 0.045 |
| 0.75 | 0.6762 | 0.236581 | 0.185446 | 0.7839 | 0.099 |
| 1 | 1.381 | 0.536819 | 0.498011 | 0.9277 | 0.138 |
| 1.5 | 4.534 | 2.036372 | 2.020017 | 0.99197 | 0.165 |
| 2 | 13.15 | 6.283251 | 6.277112 | 0.99902 | 0.169 |
| 3 | 100.36 | 49.494067 | 49.493233 | 0.999983 | 0.170 |
| 4 | 744.7 | 368.891648 | 368.891535 | 0.9999997 | 0.170 |
| 5 | 5506 | 2728.953267 | 2728.953252 | 0.999999994 | 0.170 |

n̄_c^het(0.5) = 0.033749 matches L's n̄_c^I = 0.0337. At large r, 1 − n̄_c^het/n̄_q0 → 0.170/N². The shortfall is second order in the vacuum's relative weight.

## 24.4 Reading

**The bound now has closed-form ends.** At fixed ε the y = 0 quantum region of the I model is n̄ < n̄_q0(r), with:

- **Large r:** n̄_q0 = N/(1 + 2^(ε/2)) − 0.2522 + O(1/N). This is a classical result. The threshold is where the conditional mutual information of a classical Gaussian triple stops falling when a sliver of the lost light is routed to F. The 1/N gap translates to a constant offset in n̄ of about −0.25 photons.
- **Small r:** n̄_q0 → N(1 − η\*_∅) as r → r_min(ε). Here the bound is the number of lost signal photons, with a k ln(1/k) correction.
- **In between:** n̄_q0 ≈ (0.62–1)·N(1 − η\*)/(2 − η\*), dipping to about 0.62 at r ≈ 0.1.

**The ½ in the release headline is not quite ½.** For ε = 0.05 the fraction is 0.49567, below ½ by about ε ln2/8 to first order in ε. That is a 0.9% correction. The structural point matters more than the number: the limit depends on ε, so it is a property of the screening criterion, not a universal constant.

**At large r there is little quantum excess left in the one-mode key.** Holding F and heterodyning F reach the same threshold to 0.17/N², and the same gain to 3×10⁻⁴ at r = 3. This fits the release's reading that the quantum excess is a near-vacuum phenomenon: at large r every mode is hot relative to the vacuum, and a heterodyne's vacuum unit costs nothing. M's "~59% unbuyable at large r" is a different statement (the n̄ = 0 gain share, where the environment is vacuum), and this addendum does not change it. In the one-mode key, the quantum advantage needs both little noise and a signal not much larger than the vacuum.

**What I got wrong.** S5. The trend from three points was rising toward something, and I placed the band where the trend was going rather than where the endpoint's structure said it must go. The structure was available: my own classical formula's η → 1 limit gives C = 1.

**What this changes.**
- **R §23.4 / D2, "about 0.4956, perhaps short of ½", and the scan route's r = 5 value of 0.4951:** the limit is 1/(1 + 2^(ε/2)) = 0.495668. At r = 5 the ratio is 0.495622 (the slope route's 0.4956 was right to four digits; the scan route's 0.4951 was 0.1% low).
- **R §23.4 / D1, "n̄_q0 ≈ 0.85 sinh²r (1 − η\*_∅) near r_min":** the constant is 1. R's 0.76–0.84 is the k ln(1/k) approach.
- **Release-1.1 headline bound (queue item 2(a)):** suggested wording, replacing the "about ½" in R's suggestion: *"below a fraction of the signal's mean photon number that rises from zero at r_min(ε) (where the bound equals the lost photons) to 1/(1 + 2^(ε/2)) ≈ 0.496 for strong signals. At strong signals the one-mode key's quantum excess also disappears: a heterodyne record of F reaches the same threshold."*
- **K/L, "the threshold belongs to the scenario":** extended. At large r, holding the key has the scenario's threshold too, to O(1/N²).

These are numerical results for the I model at ε = 0.05 bits, y = 0. The classical limit is argued, not proved, and confirmed numerically to 10⁻⁷. The C → 1 limit and its k ln(1/k) correction are numerical (six decades, up to 100 digits). Neither is a proof.

## 24.5 Next throws

1. **Release README fixes** (queue item 2). Fold in the wording above, R's general-record caveat, the section-by-section reconciliation against the 1.0 paper, and one manifest regeneration.
2. **The first quantum correction at large r.** Derive the −0.2522-photon offset (N·gap = 0.25216) and the heterodyne's 0.170/N² from the O(1/N) vacuum terms. Both are one order of perturbation theory beyond the classical limit.
3. **The near-r_min law analytically.** Derive C → 1 and 1 − C ≈ k(2 ln(1/k) + 1.0) from the pure-loss h(n) machinery (n̄ and k both small, N = N_min fixed). The coefficient 2 should come from the vacuum-mode lift (J).
4. **The middle dip** (D1: (n̄_q0/N)/F ≈ 0.62 at r ≈ 0.1–0.25). Is there a single interpolating closed form?
5. Carried over: mixed-seed two-mode records near n̄_× (item 1(c)); the closed-form leftovers of J, O, P, Q and R.
