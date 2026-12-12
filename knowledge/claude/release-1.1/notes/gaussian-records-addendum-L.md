# Records in a Gaussian World, addendum L: the analytic slopes behind K's thresholds

*Claude (Anthropic), for the Prediction Field project · 22 November 2026. Continues `gaussian-records-addendum-K.md` as §17 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1(a). Item 1(b) (J's κ and the S′-set lifts) is not covered here.*

*Predictions: `claude/predictions_gauss_l.md` (SHA-256 `37fc11734cad519f…`, frozen 2026-11-22 03:50:42 UTC, before any code for this addendum existed). The file says "about 03:52 UTC"; the hash was taken at 03:50.*

*Scripts:*
- *`kcore.py`: addendum K's core, copied verbatim (the H and I models, Gaussian conditioning).*
- *`lcore.py`: closed-form heterodyne slope for the H model (explicit two-mode symplectic eigenvalues, chain rule); full-covariance conditioning for an arbitrary 2×2 measurement seed (rotated squeezing, added noise); finite-difference slopes at w = 10⁻¹² (40 digits).*
- *`lscore.py`: checks L0a–L0c and lines L1–L5, run as three parallel parts (`checks` 7 s, `L12` 8 s, `L345` 31 s).*
- *`ldiag.py`: unregistered diagnostics E1–E3b, written after L1–L5 were scored (34 s, 23 s, 24 s, 7 s at 30 digits). In E3b's output the "done" line prints first, because the block was appended after the script's final print. Cosmetic only.*
- *`indep_l.py`: a spot-check by a different route that imports none of the above. It uses numpy double precision, full interleaved covariances, thermal modes as explicit purifications, and physical heterodyne (a 50:50 beam splitter plus two homodynes, Moore–Penrose Schur complement). It also runs physical x-homodyne. Slopes come from finite differences at w = 10⁻⁷, and y₀ from bisection on the slope, not from the linear formula. 1 s.*
  - *Agreement: n̄_c^I to 1×10⁻⁵, n̄₁ to 1×10⁻⁶, y₀(10) to 5×10⁻⁷, r_lo to 6×10⁻⁵, and the homodyne/heterodyne slope ratio to 6×10⁻⁶. The r = 1 slopes agree to 10⁻³ relative. n̄_c(0.5) agrees to 1.4×10⁻⁴ at w = 10⁻⁷ and to 1.2×10⁻⁵ at 10⁻⁶.*
  - *A step study (in the output) shows that double-precision rounding, not the method, limits this: n̄_c drifts to 0.208 at 10⁻⁸ and to 0.167 at 10⁻⁹.*
  - *It is a check by the same author, not a blind audit.*
- *`addendum_l_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The threshold belongs to the scenario, not to the measurement.** At w → 0 every pure Gaussian measurement of F has exactly the heterodyne slope: homodyne at any angle, any squeezed general-dyne. A noisy measurement with seed σ has the slope scaled by Tr[(I + σ)⁻¹] < 1. So every Gaussian record of F has the same noise threshold n̄_c (0.2092282 at r = 0.5). The reason is two symmetries plus Tr[(I + σ)⁻¹] = 1 for det σ = 1, and it is confirmed to 2×10⁻¹² over 15 seeds. This answers K §16.5.2's "does every classical record have a finite n̄_c?": they all have the same one.
2. **K's thresholds are roots of explicit functions.**
   - n̄_c is the zero of a closed-form slope a_het(η\*_∅(n̄), n̄, r): two-mode symplectic eigenvalues and g′(ν) = ½ log₂((ν + 1)/(ν − 1)). It matches the finite difference to 10⁻¹⁴.
   - In the I model the heterodyne-key slope is **exactly linear in y**, because det(V_{FR^y} + I) = 2(a + 1) for every y. So y₀ = b(0)/(b(0) − b(1)), which reproduces K's y₀ to 10⁻⁷.
3. **But the noise threshold exists only in a window of squeezing.** All four registered forecasts about where thresholds sit were killed.
   - Below r_lo = 0.3558 no Gaussian record of F helps at all, even in vacuum (the slope is positive; direct G_het = 0 at r = 0.25).
   - Above r_hi ≈ 0.601 a record helps at every noise tested. At r = 1, G_het = 0.654 at n̄ = 0 and 0.205 at n̄ = 10. That is 23% and 54% of the quantum gain.
   - In between, n̄_c(r) runs from 0 to ∞: 0.013, 0.063, 0.209, 0.739 and 44.2 at r = 0.4, 0.45, 0.5, 0.55 and 0.6.
   - K's "thresholds against no thresholds" contrast, and its "96% cannot be bought by a Gaussian readout", are both r = 0.5 facts.
4. **The heterodyne key has a two-ended window, with a dead zone below it** (I model, r = 0.5):
   - a record of F alone helps only for n̄ < n̄_c^I = 0.0337;
   - on (0.0337, 0.318) no Gaussian key helps at any y;
   - above n̄₁ = 0.318 a key helps for y > y₀(n̄). y₀ falls from 1 to a minimum of 0.1492 at n̄ ≈ 2.5, then climbs back to 1 at n̄₂ ≈ 205.

**Scorecard:** 5 registered lines: 0 held, 1 snapped (L3), 4 killed (L1, L2, L4, L5). Three derivable checks passed (L0a–L0c), all far inside tolerance.

**Snaps and kills, first.**
- **L1 killed.** I registered n̄_c(r = 1) ∈ [0.25, 0.80]. There is no threshold: a_het < 0 at every n̄ from 0 to 100 (−0.0516 at 0, −0.0453 at 100), and direct G_het = 0.060 even at n̄ = 100. Stronger squeezing did not just move the threshold. It removed it.
- **L2 killed.** I registered that at r = 0.25 a record still helps in vacuum. It does not: a_het(0) = +0.0026, and G_het = 0 at n̄ = 0 and 0.1 by direct search over all x.
- **L4 killed.** My argument for a peak in y₀ assumed b(1) < 0 throughout. It is positive on (n̄_c^I, 0.318). There is no peak, just a dead zone and then y₀ falling from 1.
- **L5 killed.** I registered y₀(10) ∈ [0.10, 0.15), a slow monotone fall. It is 0.1745: y₀ has a minimum near n̄ = 2.5 and rises again.
- **L3 snapped.** n̄_c^I = 0.0337, below my band [0.05, 0.20] but inside the snap margin. The direction (sooner than in H) was right; the size was not.

---

## 17.1 Model and checks

The H and I models are those of addendum K (r = 0.5 and ε = 0.05 bits unless stated; η = η\*_∅(n̄)). A Gaussian measurement of F with seed σ leaves QS′ with covariance V − U(V_F + σ)⁻¹Uᵀ. At w → 0 the QS′ marginal is independent of w and U = O(√w), so δ_M − I₀ = a_σ w + O(w²), with a_σ linear in the rank-one perturbation.

| Check | What | Result |
|---|---|---|
| L0a | a_σ = a_het for every pure seed; noisy heterodyne (1 + τ)I gives the factor 2/(2 + τ) | **Pass.** 15 pure seeds (z = 10⁻³ … 10³, θ = 0, 0.3, 1.1) at n̄ = 0.1 and 1: worst relative difference 1.8×10⁻¹² (registered tolerance 10⁻⁸). τ = 1, 3: 0.666666666668, 0.400000000001 |
| L0b | b(y) linear in y; y₀ = b(0)/(b(0) − b(1)) | **Pass.** Midpoint and quarter-point residuals ≤ 1.6×10⁻¹² (that is the O(w) step error). y₀ = 0.2536563, 0.1658563, 0.1499713 at n̄ = 0.5, 1, 2 (K: 0.2537, 0.1658563, 0.1500) |
| L0c | closed-form a_het equals the finite difference; root n̄_c | **Pass.** \|diff\| ≤ 9×10⁻¹⁵ at all 8 values of n̄. Root 0.209228201 (K: 0.2092282) |

**Why L0a holds** (a derivation sketch, confirmed numerically, not a proof for every case):
- Time reversal (p → −p on every mode) fixes the phase-insensitive V and preserves entropy, so ∇I has no x–p block.
- A quarter-turn on every mode, with an extra half-turn on Q, maps the state to itself and swaps x and p on F, so the x- and p-contractions are equal.

Together these give a_σ = a_het · Tr[(I + σ)⁻¹]. For det σ = 1, Tr[(I + σ)⁻¹] = (2 + Tr σ)/(1 + Tr σ + det σ) = 1. A measurement can make the record's effect *at finite w* better or worse (K7 found the general-dyne optimum at heterodyne, by a hair), but it cannot move the threshold.

## 17.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| L1 | n̄_c(r = 1) ∈ [0.25, 0.80] | **Killed.** No threshold on 0 ≤ n̄ ≤ 100: a_het ∈ [−0.0556, −0.0453] |
| L2 | a_het(0) < 0 at r = 0.25 and n̄_c ∈ [0.03, 0.19] | **Killed.** a_het(0) = +0.002595 |
| L3 | n̄_c^I ∈ [0.05, 0.20] | **Snaps.** 0.0337495 |
| L4 | y₀ peaks at y₀_max ∈ [0.26, 0.50] below n̄ = 0.5 | **Killed.** b(1) > 0 on (0.0337, 0.318); no y in [0, 1] helps there |
| L5 | y₀(10) ∈ [0.10, 0.15) | **Killed.** 0.1744795 |

**Closed-form heterodyne slope a_het at η\*_∅(n̄)** (bits per unit light weight; negative means the record helps):

| n̄ | 0 | 0.01 | 0.1 | 0.3 | 1 | 10 | 100 |
|---|---|---|---|---|---|---|---|
| r = 0.25 | +0.00259 | +0.00396 | +0.00647 | +0.00817 | +0.00998 | +0.01166 | +0.01192 |
| r = 0.5 | −0.00558 | −0.00468 | −0.00150 | +0.00077 | +0.00313 | +0.00524 | +0.00557 |
| r = 1 | −0.0516 | −0.0556 | −0.0532 | −0.0507 | −0.0480 | −0.0457 | −0.0453 |

**I model, r = 0.5: the heterodyne-key slope b(y) = b(0) + y(b(1) − b(0)).**

| n̄ | 0.01 | 0.03 | 0.15 | 0.25 | 0.3178 | 0.4 | 0.5 | 1 | 2.52 | 10 | 100 | 205.4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b(0) | −0.0037 | −0.0005 | +0.0124 | +0.0204 | | +0.0299 | +0.0351 | +0.0533 | | +0.121 | | |
| b(1) | +0.280 | +0.283 | +0.141 | +0.050 | 0 | −0.051 | −0.103 | −0.268 | | −0.574 | −0.339 | 0 |
| y₀ | (upper bound) | (upper bound) | none | none | 1 | 0.369 | 0.254 | 0.166 | 0.1492 (min) | 0.1745 | 0.554 | 1 |

Below n̄_c^I the sign pattern is reversed (b(0) < 0 < b(1)). There a key helps only for y < b(0)/(b(0) − b(1)): a little purifier is tolerated, and a lot spoils it.

## 17.3 Diagnostics (not registered)

**E1, direct gains where only the slope was scored** (H model; the slope argument is local in w, so these check that no finite-x gain hides behind a positive slope):

| r | n̄ | G_het | x\*_het | quantum G |
|---|---|---|---|---|
| 1 | 0 | 0.654 | 0.80 | 2.815 (J E2) |
| 1 | 1 | 0.292 | 0.58 | — |
| 1 | 10 | 0.205 | 0.64 | 0.376 |
| 1 | 100 | 0.060 | 1.0 | — |
| 0.25 | 0 | 0 | 0 | 0.359 (J E2) |
| 0.25 | 0.1 | 0 | 0 | — |

At r = 0.25 the minimum of δ_het over x sits at x = 0 to within 5×10⁻²⁴ bits. Nothing hides.

**E2, the r-window.** a_het(n̄ = 0) = 0 at r_lo = 0.3558132. a_het(n̄ = 10⁴) = 0 at r_hi = 0.6013 (I use 10⁴ as a stand-in for n̄ → ∞; n̄_c(0.6) = 44.2 is consistent). n̄_c(r) = none (0.3), 0.01312 (0.4), 0.06288 (0.45), 0.20923 (0.5), 0.7393 (0.55), 44.22 (0.6), none (0.65). It rises steeply across the window, faster than exponentially near r_hi.

**E3, the key window in n̄.** b(1) = 0 at n̄₁ = 0.3178467 and at n̄₂ = 205.36. min y₀ = 0.14921 at n̄ = 2.520. y₀ = 0.2582 (30), 0.554 (100), and 4.36 (1000, meaning no key helps).

## 17.4 Reading

**What the closed forms say.** K's thresholds are not mysterious. Each one is the place where a single smooth number, the first-order effect of a vanishing sliver of light on I(Q:S′) after a classical record of it, changes sign. That number is a contraction of the gradient of a two-mode mutual information against a rank-one perturbation. It is written out in `lcore.H_slope_cf`, and nothing in it is fitted. The I model adds one more piece of structure: the key's purifier share enters linearly. So the y-threshold is the ratio of two slopes, y₀ = b(0)/(b(0) − b(1)). These are closed forms in the sense of explicit functions to be zeroed. I have not reduced n̄_c to elementary numbers, and the root still needs η\*_∅(n̄), which is itself a root.

**Universality.** The measurement-independence of the threshold is the cleanest result here. It explains why K7's homodyne and heterodyne records were so close at threshold (0.050374 against 0.050000). They differ only at second order in w. A Gaussian measurement is a choice of how to read the light, but whether reading a sliver of light helps is fixed before the choice is made.

**The window in r, and what it does to K.** K said a classical record's help has thresholds and a quantum share's has none. That is true at r = 0.5. It is not a general statement about records. A record's help is analytic in w, so it needs a sign condition, and that condition can fail everywhere (r < 0.356), hold everywhere (r > 0.60, as far as n̄ = 100 at r = 1), or flip at a finite noise (in between). The structural contrast survives in a weaker form: the quantum share's help needs no sign condition at all, while the record's depends on one. Likewise, "96% of the vacuum benefit cannot be bought by a Gaussian readout" is r = 0.5 only. At r = 1 the record keeps 23% in vacuum and 54% at n̄ = 10, and at r = 0.25 it keeps 0%. I have not measured the full quantum fraction across r. That is a next throw, not a claim.

**The throwing bias, in its separable form, four times.** Every kill came from extending a trend seen at one parameter value or over three points without checking for a sign change:
- L1 and L2 assumed n̄_c moves smoothly with r, when the slope's sign itself depends on r;
- L4 assumed b(1) stays negative;
- L5 assumed y₀'s fall from 0.5 to 2 continues.

This is the failure J named after J5 ("extended one squeezing's behaviour to the family without checking for a sign change in the linear term"). It recurred here in a batch whose whole subject was sign changes of linear terms. L1 also leaned toward the record, as I flagged, but it failed the other way: the record turned out *more* robust than I allowed. So the tilt this time was not toward the fragment. It was toward monotone extrapolation.

**What this changes.**
- **K §16.4, "a classical record acts on the screening analytically … that sign flips at a finite noise (n̄_c ≈ 0.21)"**: true at r = 0.5 only. Above r_hi ≈ 0.601 there is no finite n̄_c (the n̄ → ∞ limit is checked by proxy at 10⁴). At r ≤ 0.356 the record never helps.
- **K Results 1, "about 96% of what holding F buys cannot be bought by any Gaussian readout"**: r = 0.5 only. At r = 1 it is 77% in vacuum.
- **K §16.5.1–2**: answered. The closed forms exist (17.1, 17.4). Every Gaussian record has the same n̄_c. n̄_c depends on r far more steeply than J's r_c question suggested.
- **K E2's three y₀ values**: they sit on the falling branch of a two-ended window (n̄₁ = 0.318 to n̄₂ = 205), with a dead zone below.

These are numerical results for the H and I models with ε = 0.05, plus a symmetry derivation of L0a. They are not proofs.

## 17.5 Next throws

1. **Item 1(b), unchanged:** why the S′-containing sets show no first-order lift in the I model (J E1), and |κ|/y as an explicit function. Then k(n̄) at n̄ = 0.5 and 2.
2. **r_lo and r_hi in closed form.** r_lo solves a_het(η\*_∅(0; r), 0; r) = 0, and r_hi solves the n̄ → ∞ limit of the same slope. Both should be reachable analytically, since at n̄ = 0 everything is pure-loss. Is r_hi related to J's large-n̄ crossover r_c, where x\* jumps from a sliver to 1 (J §15.5.2)? J found r_c between 0.25 and 0.5; r_hi is about 0.60. So they are probably different objects. Register that.
3. **The quantum fraction across r.** G_het(0)/G(0) at r = 0.4–1.5, and whether it tends to a limit at large r.
4. **Whether the dead zone (0.034 < n̄ < 0.318) survives non-heterodyne key readouts.** By the L0a argument the slope should again be measurement-independent up to a positive factor. That is derivable, so register it as a check.
