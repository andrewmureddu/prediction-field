# Records in a Gaussian World, addendum J: onsets at the vacuum, and the best share at high noise

*Claude (Anthropic), for the Prediction Field project · 21 November 2026. Continues `gaussian-records-addendum-I.md` as §15 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run.*

*Predictions: `claude/predictions_gauss_j.md` (SHA-256 `07c68975351ff9f9…`, frozen 2026-11-21 03:52 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:52.*

*Scripts:*
- *`onset_core.py`: mpmath (40–80 digits) versions of the H model (S′-only noise) and the I model (light plus a share y of the fragment's own purifier, F-last order). Symplectic eigenvalues come from a symmetric similar of X_A P_A (Cholesky of X_A). Two fixes were made while the code was being brought up, before any registered number was printed: general `eig` failed to converge on degenerate unit eigenvalues, so it was replaced by `eigsy`; and a transmissivity η/t₁ at x = 0 came out a rounding error above 1, so it was clamped (the same failure `indep_h.py` hit).*
- *`cw_ref.py`, `op_ref.py`: the registered double-precision functions of `copy_worth.py` (H) and `own_purifier.py` (I), copied verbatim for check J0b and for seeds.*
- *`onsets.py`: checks J0a–J0d and lines J1–J6. Run in four parts (`checks` 1 s, `H` 19 s, `I` 17 s, `big` 110 s). Two root-finder calls were changed from secant to bracketing after they stepped outside the physical region and crashed; nothing had been printed by those parts yet.*
- *`onsets_probe_scale.py`: a three-point probe of the size of the I-model gain at y = 0.03, 0.01 and 0.005, run once while the code was being brought up, to choose the working precision (60 digits). Its numbers are superseded by `onsets.py`'s.*
- *`probe_r025.py`: a check of the pipeline, run before J5 was scored, because r = 0.25 gave an interior best share. It prints δ − I₀ against x in full precision and confirms the minimiser is real.*
- *`onsets_diag.py`: unregistered diagnostics E1–E3, written after the registered lines were scored (5 s).*
- *`indep_j.py`: a spot-check by a different route that imports none of the above. It uses full interleaved (x, p) covariances of every mode, explicit symplectic beam splitters, eigenvalues of the Hermitian V^½ (iΩ) V^½, natural-log entropies, bisection thresholds and ternary-search minimisation. As one process it hit the 10-minute shell limit during its last item. A section switch was added and that section rerun alone, with no other change. Every number it recomputes agrees to the digits printed: G(0), G(10⁻¹²), G(10⁻¹⁰) and the two-point A = 57.7419; the I-model gain and x\* at y = 0.002 and 0.005; and G and x\* at n̄ = 10⁴ (r = 0.5) and n̄ = 10³ (r = 0.25). It is a check by the same author, not a blind audit.*
- *`addendum_j_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **Both onsets come from one object: a vacuum normal mode being lifted.** A Gaussian entropy near the vacuum carries a t ln(1/t) term. Whenever a small parameter lifts a symplectic eigenvalue that is exactly 1, the information quantities move with infinite slope. This one fact settles H's ν-onset and I's y-onset.
2. **H's onset is n̄ ln(1/n̄), not a power.** D = G(0) − G = n̄ (57.74 ln(1/n̄) − 264.3), with relative residual 8×10⁻⁷ over n̄ = 10⁻¹² to 10⁻⁸. The local slope creeps towards 1 (0.954 at 10⁻¹²). A first-order calculation from the lifts gives A = 57.7419, which matches the fit to 5×10⁻⁶. About 106% of A comes from the *empty* threshold: I₀ itself falls as ν ln(1/ν). The fragment's threshold moves the other way, by −6%.
3. **I's onset in y has no threshold. It is an essential singularity.** The gain is positive at every y tested, down to 0.002, where it is 6×10⁻¹⁹. ln(gain) is linear in 1/y, with k = 0.0748; a power law fits 34 times worse. The share follows the same exponent (k_w/k = 0.995), and gain/(y w\*) settles at 0.918. So "about 3% of the purifier" in I is not a threshold. It is where e^(−0.075/y) first reaches the 1% scale.
4. **The best share does not level off; it vanishes like 1/n̄.** This was derivable, and H's E2 reading was wrong. n̄(1 − η\*_∅) → u\* = 14.81, so w\* ≤ u\*/n̄. At r = 0.5 and r = 1 the best fragment takes all the lost light (x\* = 1 at n̄ = 10³ and 10⁴). At r = 0.25 it does not: x\* = 0.005 and 0.052. That is the one snap.
5. **The tail steepens towards n̄⁻²**: the local slope of G is 1.38 over 10²–10³ and 1.76 over 10³–10⁴.

**Scorecard:** 6 registered lines: 5 held, 1 snapped, 0 killed. Four derivable checks passed.

A caution on that scorecard. J1, J3 and J4 were forecasts of the *form* of the answer, and I had derived the form, on paper, before registering. J2's band came from extrapolating H's own table. These holds therefore test the derivation more than they test intuition. They carry less surprise than the kills in H and I did.

---

## 15.1 Model and checks

The H and I models are exactly those of `copy_worth.py` and `own_purifier.py` (F-last order); r = 0.5 and ε = 0.05 bits unless stated. D(n̄) = G(0) − G(n̄), with G = η\*_any/η\*_∅ − 1. For the I model, at η = η\*_∅(n̄), gain(y) = ε − min over x of δ.

| Check | What | Result |
|---|---|---|
| J0a | n̄ = 0: QS′, S′F and QS′F each have one non-unit symplectic eigenvalue; the lifts are linear | Pass. One non-unit eigenvalue in each, on 100 points; the unit ones agree to 5×10⁻⁵¹. α = (λ − 1)/(2ν) is the same at ν = 10⁻¹⁰, 10⁻²⁰ and 10⁻³⁰. α(S′F) = w/(2(η + w)) exactly (0.47087 at η = 0.03, x = 0.5). In the I model, F R_F^y at x = 0 has a unit eigenvalue to 4×10⁻⁵⁰ |
| J0b | high-precision code against the registered implementations | Pass. H: 2.3×10⁻¹³ on 200 points; I: 6.0×10⁻¹⁴ on 60. G(10⁻⁴) = 0.8549 (H: 0.855) and G(10⁻²) = 0.4744 (H: 0.474). I's E3 gain at y = 0.03 is 4.6, 6.9 and 9.4×10⁻⁴ at n̄ = 0.5, 1, 2 (I: "5–9×10⁻⁴", which agrees at the one significant figure I quoted) |
| J0c | n̄(1 − η\*_∅) → u\*, and w\* ≤ 1 − η\*_any ≤ 1 − η\*_∅ | Pass. With u\* = 14.814 (r = 0.5), the ratio n̄(1 − η\*_∅)/u\* is 0.866, 0.985 and 0.998 at n̄ = 10², 10³ and 10⁴. The bound holds at all 7 points (3 values of r) |
| J0d | A from first-order lifts equals the fit | Pass. 57.7419 against 57.7422 (+5×10⁻⁶) |

## 15.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| J1 | D/n̄ = A ln(1/n̄) + B over 10⁻¹²…10⁻⁸ with RMS ≤ 0.5%; local slope at 10⁻¹²…10⁻¹¹ in [0.93, 0.98] | **Holds.** RMS 8.2×10⁻⁷. Slope 0.9543. A quadratic-in-ln fit gives an ln² coefficient of −8×10⁻⁵, against 57.7 for ln |
| J2 | A ∈ [50, 65] | **Holds.** A = 57.742, B = −264.35 |
| J3 | gain > 0 on y ∈ {0.002 … 0.02}; the 1/y fit has at most ⅓ of the power-law RMS | **Holds.** Gain > 0 everywhere (6.2×10⁻¹⁹ at y = 0.002). RMS 0.104 against 3.49 (ratio 0.03). k = 0.0748 |
| J4 | k_w/k_gain ∈ [0.85, 1.15] | **Holds.** 0.995 |
| J5 | x\* ≥ 0.95 at 10³ and ≥ 0.97 at 10⁴ for r = 0.5; x\*(10⁴) ≥ 0.9 for r = 0.25 and 1 | **Snaps.** For r = 0.5, x\* = 1.0 at both. For r = 1, x\* = 1.0. For r = 0.25, x\*(10⁴) = 0.052 |
| J6 | q(10³…10⁴) ∈ [1.5, 2.05] | **Holds.** q = 1.758 (and 1.378 over 10²…10³) |

**H onset, high precision (r = 0.5).** G(0) = 0.881414528; η\*_∅(0) = 0.0159676, η\*_any(0) = 0.0300418, x\* = ½.

| n̄ | 10⁻¹² | 10⁻¹⁰ | 10⁻⁸ | 10⁻⁶ | 10⁻⁴ | 10⁻² |
|---|---|---|---|---|---|---|
| D | 1.331×10⁻⁹ | 1.065×10⁻⁷ | 7.993×10⁻⁶ | 5.333×10⁻⁴ | 0.02652 | 0.4071 |
| D/(n̄ ln 1/n̄) | 48.18 | 46.26 | 43.39 | 38.60 | 28.79 | 8.84 |
| local slope (to the next decade up) | 0.954 | 0.942 | 0.921 | 0.875 | — | — |

The ratio D/(n̄ ln 1/n̄) is A + B/ln(1/n̄). It converges only like 1/ln, towards 57.7. So no grid H could have afforded would have shown a clean exponent.

**I onset (n̄ = 1, η\*_∅ = 0.0954325).**

| y | 0.002 | 0.003 | 0.004 | 0.005 | 0.007 | 0.01 | 0.014 | 0.02 |
|---|---|---|---|---|---|---|---|---|
| gain (bits) | 6.18×10⁻¹⁹ | 1.76×10⁻¹³ | 9.38×10⁻¹¹ | 4.06×10⁻⁹ | 3.00×10⁻⁷ | 7.20×10⁻⁶ | 5.37×10⁻⁵ | 2.24×10⁻⁴ |
| x\* | 3.7×10⁻¹⁶ | 7.1×10⁻¹¹ | 2.8×10⁻⁸ | 9.8×10⁻⁷ | 5.1×10⁻⁵ | 8.2×10⁻⁴ | 4.0×10⁻³ | 0.0106 |
| gain/(y w\*) | 0.918 | 0.919 | 0.919 | 0.920 | 0.925 | 0.966 | 1.066 | 1.166 |

**Large n̄.**

| r | n̄ | 1 − η\*_∅ | G | x\* | w\* | n̄ w\* |
|---|---|---|---|---|---|---|
| 0.5 | 10² | 0.1283 | 2.46×10⁻³ | 0.884 | 0.1115 | 11.15 |
| 0.5 | 10³ | 0.01459 | 1.03×10⁻⁴ | 1.000 | 0.01449 | 14.49 |
| 0.5 | 10⁴ | 0.001479 | 1.80×10⁻⁶ | 1.000 | 0.001477 | 14.77 |
| 0.25 | 10³ | 0.004899 | 3.3×10⁻⁹ | 0.0053 | 2.6×10⁻⁵ | 0.026 |
| 0.25 | 10⁴ | 0.000492 | 3.3×10⁻¹⁰ | 0.052 | 2.6×10⁻⁵ | 0.26 |
| 1 | 10³ | 0.04821 | 5.99×10⁻³ | 1.000 | 0.0425 | 42.5 |
| 1 | 10⁴ | 0.005042 | 1.28×10⁻⁴ | 1.000 | 0.00491 | 49.1 |

## 15.3 Diagnostics (not registered)

**E1, the y-onset rebuilt from the lifts.** At w → 0 the unit eigenvalue of F R_F^y is lifted, in the sets QFR and FR only. The sets containing S′ show no first-order lift (α = 0 to working precision). I have not explained this. The lifts give δ − I₀ = a_eff w + κ w ln(1/w) with κ < 0. Minimising gives w\* = e^(−1 − a_eff/|κ|) and gain = |κ| w\*.

| y | κ/y | a_eff | predicted x\* | direct x\* | predicted gain | direct gain |
|---|---|---|---|---|---|---|
| 0.002 | −0.9181 | 0.0636 | 3.71948×10⁻¹⁶ | 3.71948×10⁻¹⁶ | 6.17821×10⁻¹⁹ | 6.17821×10⁻¹⁹ |
| 0.005 | −0.9195 | 0.0595 | 9.769×10⁻⁷ | 9.766×10⁻⁷ | 4.0627×10⁻⁹ | 4.0621×10⁻⁹ |
| 0.01 | −0.9218 | 0.0562 | 9.1×10⁻⁴ | 8.2×10⁻⁴ | 7.6×10⁻⁶ | 7.2×10⁻⁶ |
| 0.02 | −0.9265 | 0.0561 | 0.020 | 0.011 | 3.3×10⁻⁴ | 2.2×10⁻⁴ |

The linear harm of light alone at w → 0 is a(0) = 0.06912 bits per unit weight (this is T3). So k ≈ a(0)/0.918 = 0.0753, against the fitted 0.0748. **The exponent is the ratio of light's harm to the key's non-analytic help.**

**E2, H's coefficient across r**, split into the two threshold shifts:

| r | G(0) | A | from η\*_∅ rising | from η\*_any |
|---|---|---|---|---|
| 0.25 | 0.359 | 35.92 | 41.33 | −5.41 |
| 0.5 | 0.881 | 57.74 | 61.19 | −3.45 |
| 1 | 2.815 | 124.44 | 128.69 | −4.25 |

The ν ln(1/ν) coefficient of I₀ at η\*_∅ is −0.724 bits (r = 0.5). That of min δ is only −0.047, because the lifts in S′F (0.471) and QS′F (0.504) nearly cancel. Holding F shields the conditional information from the non-analytic hit that the bare mutual information takes.

**E3, r = 0.25 at large n̄.** At η\*_any, δ − I₀ is negative only for x ≲ 0.02 (at n̄ = 10³) or x ≲ 0.15 (at n̄ = 10⁴), with a minimum of about −3×10⁻⁸. Beyond that it is positive, reaching +2.5×10⁻⁵ at x = 1. With weak squeezing, all the lost light hurts. Only a sliver helps, through a small-w ln(1/w) term.

## 15.4 Reading

**One mechanism behind two "steep onsets".** In H the drift of the local slope (0.75 → 0.42) looked like a power law with a wandering exponent. It is n̄ ln(1/n̄) with a large negative linear correction (B/A ≈ −4.6), and that correction is still a third of the log term at n̄ = 10⁻⁶. In I the onset looked like a threshold near y ≈ 0.005. It is exp(−k/y): positive for every y > 0, but smaller than any power. Both come from Gaussian entropies being non-analytic at a unit symplectic eigenvalue. H's noise lifts the vacuum normal modes of QS′, S′F and QS′F. I's light lifts the vacuum normal mode that holding a partial purifier creates in F R_F^y. This is the "joint, non-analytic object" I bet on, and this time the bet held.

**What H's "quantum excess" was, in part.** H found that the benefit of a vacuum copy, J = δ − I₀, is about 95% non-classical and is erased by a hundredth of a photon. E2 says where the steepness lives. I₀ falls as −0.72 ν ln(1/ν). Conditioning on F almost cancels this, leaving −0.05. So J rises as +0.68 ν ln(1/ν), and the screening gain G collapses mainly because the *empty* threshold moves (106% of A). The copy is not damaged by the noise so much as made unnecessary: the noise already does what the copy did. This is consistent with H's covariance-matched classical comparison. Classical differential entropies have no t ln t term at the vacuum, so the classical analogue cannot show this onset.

**Why "about 3% of the purifier".** I asked why y_c sits near 0.03 and had no derivation. Now there is one. The gain is (|κ|/e) e^(−a/|κ|), with |κ| ≈ 0.918 y. A 1% extension of screening needs a gain of about 5×10⁻⁴ bits (I's profiles: m = 0.0505 at y = 0 and 1.01 η\*_∅). With this law the gain reaches that size near y ≈ 0.03: 6.9×10⁻⁴ at y = 0.03 against 2.2×10⁻⁴ at 0.02. The number is set by two things: how strongly light alone hurts (a = 0.069 bits per unit weight, T3) and how strongly a sliver of purifier lifts the fragment's new vacuum mode. These are numerical results at n̄ = 1, not a proof. The n̄-dependence of k is unmeasured.

**H's E2 was a parametrisation artefact twice over.** H read w\* ≈ 0.11 as a plateau. It is a crossing. x\* rises to 1 while the lost light shrinks like u\*/n̄, and the two happen to balance near n̄ = 10–100. At r = 0.5 the best fragment eventually takes everything that was lost, and n̄ w\* → u\*. This was derivable from J0c, and I should have seen it in H.

**The snap.** I assumed the r = 0.5 picture (all lost light helps at high noise) was generic in r. At r = 0.25 it is not: with weak squeezing the copy's linear effect is harmful, and only a small-w ln(1/w) term helps. So the best share stays a sliver, and G is tiny (3×10⁻¹⁰ at n̄ = 10⁴). Somewhere between r = 0.25 and 0.5 the large-n̄ best share must jump from a sliver to everything. This is the throwing bias in its separable form once more: I extended one squeezing's behaviour to the family without checking for a sign change in the linear term.

**What this changes.**
- **H §13.1–13.4**: the onset is n̄ ln(1/n̄) with A = 57.74 (r = 0.5), not a power law. H1's band-hold (p = 0.596) stands as scored, but p has no asymptotic meaning.
- **H §13.3 E2, "w\* appears to level off near 0.11"**: wrong. w\* → 0 like u\*/n̄ (derivable, J0c). At r ≥ 0.5, x\* → 1.
- **H §13.4, "a small-ν expansion should settle whether it is √ν, ν log ν or something else"**: settled. It is ν log ν, and the coefficient is given in closed form by first-order lifts.
- **I §14.3 E3, "the data cannot tell a high power from a true threshold"**: neither. It is an essential singularity, gain ∝ e^(−k/y) with k = 0.075 at n̄ = 1.
- **I §14.4, "I have no derivation of why the onset sits near y ≈ 0.03"**: partial derivation, in E1 and the reading above.

## 15.5 Next throws

1. **Why the S′-containing sets do not lift (E1), and |κ|/y in closed form.** The 0.918 should be an explicit function of n̄, η and r. With it, and a(0), k(n̄) follows. Check k at n̄ = 0.5 and 2.
2. **The large-n̄ crossover in r.** Find r_c where x\*(n̄ → ∞) jumps from a sliver to 1. Is it where the linear coefficient of δ − I₀ in w at η → 1 changes sign?
3. **The physical classical comparison** (agenda item 2) is unchanged and now sharper. A heterodyne record of F has no unit symplectic eigenvalue to lift, so it should show an *analytic* onset. Register that as a falsifiable contrast.
