# Records in a Gaussian World, addendum M: the r-window in closed form, the quantum fraction across r, and a readout that opens the dead zone

*Claude (Anthropic), for the Prediction Field project · 22 November 2026. Continues `gaussian-records-addendum-L.md` as §18 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1(c). Item 1(b) (J's κ and the S′-set lifts) is not covered here.*

*Predictions: `claude/predictions_gauss_m.md` (SHA-256 `b5093c4a47589226…`, frozen 2026-11-22 07:51:54 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:51.*

*Scripts:*
- *`kcore.py`, `lcore.py`: addenda K and L's cores, copied verbatim.*
- *`mcore.py`: pure-loss closed forms at n̄ = 0 (I₀, δ_het, δ_q, a_het); closed-form gains; the n̄ → ∞ limit of the heterodyne slope (η = 1, ν = 2m); generalized-quadrature homodyne of the I-model key and the key matrix A.*
- *`mscore.py`: checks M0a–M0d and lines M1–M5, run as seven parallel parts (M0ab 22 s, M0c 30 s, M0d 3 s, M1 30 s, M23 34 s, M4 4 s, M5 27 s; 30–80 digits).*
- *`mdiag.py`: unregistered diagnostics E1–E3, written after M1–M5 were scored (52 s, 3 s, 8 s). E1's angle search was simplified to a 9-point grid before it was first run, for speed.*
- *`indep_m.py`: a spot-check that imports none of the above. It uses numpy double precision, full interleaved covariances built from explicit beam-splitter symplectics, thermal modes as explicit purifications, entropies from eigvals(iΩV), scipy minimisation, and Richardson finite differences (1 s). On its first run a beam-splitter transmissivity rounded above 1 and gave a NaN; I clamped it and reran.*
  - *Agreement: r_lo to 1.7×10⁻⁷. The proxy root at n̄ = 10⁵ is 0.6013565, against the exact 0.6013540; the difference, 2.5×10⁻⁶, is the size of the double-precision step error. (The printed label "expected proxy offset ~ +6e-7" has the wrong sign: the 10⁵ proxy should sit 6×10⁻⁷ below r_hi.) R(1) = 0.232282 and R(1.5) = 0.335631 agree to all six printed digits. The best joint-homodyne key slope is −0.328382, the same as E1's direct search.*
  - *It is a check by the same author, not a blind audit.*
- *`addendum_m_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **r_lo and r_hi are roots of explicit elementary functions.**
   - At n̄ = 0 everything is pure loss. With N = sinh² r and h(n) = (n+1)log₂(n+1) − n log₂ n:
     - I₀ = h(N) + h(ηN) − h((1−η)N);
     - the quantum δ_q = h((1−w)N) + h((η+w)N) − h(wN) − h((1−η−w)N);
     - a heterodyne record of F maps λ² → λ²(1−w) and η → η/(1−w).
   - So a_het(0) = −N(N+1)h′(N) − ηN²h′(ηN) + (N(N+1) − ηN²)h′((1−η)N). r_lo = 0.35581318239 is the root of that together with I₀ = ε (N = 0.13204, η\* = 0.030211).
   - r_hi = 0.60135397 is the root of the n̄ → ∞ limit: S′ = S plus classical noise ν, with ν fixed by I₀ = ε (ν = 29.63 at r = 0.5). a_het approaches it exactly as 1/n̄. Near r_hi, n̄_c ≈ 0.0605/(r_hi − r): the divergence is a simple pole.
2. **Heterodyne buys a share of the vacuum benefit that grows with r and saturates near 41%.** R = G_het(0)/G(0):

   | r | 0.4 | 0.5 | 0.6 | 0.75 | 1 | 1.5 | 3 | 6 |
   |---|---|---|---|---|---|---|---|---|
   | R | 0.005 | 0.038 | 0.081 | 0.145 | 0.232 | 0.336 | 0.403 | 0.4067 |

   Just above r_lo the gain switches on quadratically, G_het ≈ 1.76 (r − r_lo)², with x\* → 0.
3. **L's dead zone is a heterodyne artefact (M4 killed).** In the I model, the slope of any Gaussian key readout is Tr[A W] for a fixed 4×4 matrix A (M0d, to 4×10⁻¹¹). On L's dead zone, A has a negative eigenvalue at every y > 0. The helpful readout is a joint homodyne of x_F − (0.75 to 0.82) x_R, which subtracts the thermal noise that F shares with its purifier. At n̄ = 0.1 and y = 1, where L found that no heterodyne key helps at any y, it extends screening by at least 39%. Over the four dead-zone points I tested, the extension is 34–46%. L0a's measurement-universality holds for a one-mode record only.
4. **J's crossover r_c does not exist as n̄ → ∞ (M5 killed).** The quantum linear coefficient c_q stays positive on 0.2 ≤ r ≤ 0.6, with no sign change. The best share is set instead by a balance: δ_q − I₀ ≈ −|κ| w ln(1/w) + c_q w has its minimum at w_opt = exp(−1 − c_q/|κ|), but only 1 − η ≈ m/n̄ of light is lost. So x\* = min(1, w_opt/(1 − η)), and this tends to 1 at every r once n̄ > n̄_×(r): 1.9×10⁵ at r = 0.25, 5.9×10³ at 0.3, 99 at 0.5. The formula matches direct minimisation to 0.1% (E2). J5's "sliver" at r = 0.25 was a finite-n̄ effect.

**Scorecard:** 5 registered lines: 3 held (M1, M2, M3), 0 snapped, 2 killed (M4, M5). Four derivable checks passed (M0a–M0d).

**Kills, first.**
- **M4 killed.** I registered that A ⪰ 0 on the dead zone, so that no Gaussian key readout would help there. A has a negative eigenvalue at all 16 points with y > 0, including n̄ = 0.1 and 0.2, which is the kill condition. Its eigenvalues are about −0.15 to −0.37, against positive ones of 0.26 to 0.98. At y = 0, R is decoupled and A has an exact zero mode, not a negative one. I had written "this is the 'no sign change' assumption again" into the forecast, and it was.
- **M5 killed.** I registered r_c ∈ [0.30, 0.45]. There is no sign change of c_q on [0.2, 0.6], at n̄ = 10⁴ or 10⁶. c_q falls from 0.0116 to 0.0044 but stays positive. The bisection returned its upper endpoint (0.6), which the script reports as r_c. The registered line also defines r_c as "its zero", so the kill condition "no sign change on [0.2, 0.6]" applies directly. J §15.5.2's hypothesis is answered no.

**Holds, with their caveats.**
- **M1 held.** q = 1.9966. The quadratic onset was nearly derivable once the w² coefficient was known to be positive (0.00292 at r_lo, printed after scoring), so this tests a derivation more than an intuition.
- **M2 held.** R increases on the whole grid, and R(1.5) = 0.3356 lies in [0.30, 0.55].
- **M3 held.** R(3) = 0.4029 lies in (0.3356, 1). The band was wide. The content is that R saturates near 0.407 (E3), well below 1.

---

## 18.1 Model and checks

H and I models as in addendum K (ε = 0.05 bits; r = 0.5 for the I model). At n̄ = 0, Q, S′, F and the rest of the environment E form a pure state, and S is split passively with vacuum inputs. Two facts then give the closed forms:
- S(QF) = S(S′E), and S(S′F) is a one-mode entropy after a passive rotation.
- A heterodyne projection of a split-off fraction w of the TMSV arm onto a coherent state leaves a TMSV with λ² → λ²(1 − w). The covariance does not depend on the outcome, so it is enough to project onto vacuum.

| Check | What | Result |
|---|---|---|
| M0a | closed-form I₀, δ_het, δ_q vs `kcore` | **Pass.** worst 5.8×10⁻⁴² at 50 digits (tolerance 10⁻²⁰) |
| M0b | closed-form a_het(0) vs `lcore`; r_lo; gains | **Pass.** 1.8×10⁻⁴⁰; r_lo = 0.3558131824 (L 0.3558132); G(0) = 0.881414528, G_het(0) = 0.03335 (r = 0.5); 2.81517, 0.65391 (r = 1) |
| M0c | a_het → a_∞ like 1/n̄; r_hi; pole | **Pass.** log-slopes −0.99988 (r = 0.5, 1); r_hi = 0.60135397 (L proxy 0.6013; exact proxy root 0.6013479); p = 1.0032 |
| M0d | key slope = vᵀAv/(vᵀV_K v); Tr[A(V_K + σ)⁻¹] for any σ | **Pass.** 30 random quadratures, 9 random two-mode seeds, heterodyne: worst 4.2×10⁻¹¹ (tolerance 10⁻⁸) |

M0d makes the criterion exact at first order in w. Every Gaussian measurement of the key gives W = (V_K + σ)⁻¹ ⪰ 0 or a limit of it, and homodyne of a generalized quadrature v gives W = vvᵀ/(vᵀV_K v). So the dead zone is universal if and only if A ⪰ 0. The most helpful single quadrature solves the generalized eigenproblem Av = λV_K v. The eigenvector of A that the M4 printout uses is close to it but not the same (−0.3225 against −0.3284 at n̄ = 0.1, y = 0.5).

## 18.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| M1 | onset exponent q ∈ [1.8, 2.2] at r_lo, x\* → 0 | **Holds.** q = 1.9966; x\* = 5.3×10⁻⁴, 5.3×10⁻³, 0.051 at r − r_lo = 10⁻⁴, 10⁻³, 10⁻² |
| M2 | R increasing on 0.4–1.5, R(1.5) ∈ [0.30, 0.55] | **Holds.** R(1.5) = 0.3356 |
| M3 | R(3) ∈ (R(1.5), 1) | **Holds.** R(3) = 0.4029 |
| M4 | A ⪰ 0 on the dead zone, all y | **Killed.** λ_min(A) < 0 at every y > 0, every n̄ tested |
| M5 | zero of c_q at n̄ → ∞ in [0.30, 0.45] | **Killed.** c_q > 0 on [0.2, 0.6]; no zero |

**The r-window, assembled** (H model, heterodyne or any one-mode Gaussian record of F):

| quantity | value | defined by |
|---|---|---|
| r_lo | 0.355813182394 | a_het(0) = 0 at η\*_∅(0), pure loss, elementary functions |
| r_hi | 0.601353970180 | a_∞ = 0: η = 1, ν with I(Q:S′) = ε |
| n̄_c near r_hi | 0.0605/(r_hi − r) | simple pole (p = 1.003) |
| G_het(0) near r_lo | 1.76 (r − r_lo)² | quadratic onset, x\* ∝ r − r_lo |

**I-model key matrix A on the dead zone** (r = 0.5; eigenvalues come in equal pairs by the x ↔ p symmetry):

| n̄ | y = 0.25 | 0.5 | 0.75 | 1 | heterodyne b at y = 1 |
|---|---|---|---|---|---|
| 0.05 | −0.148 | −0.188 | −0.212 | −0.230 | +0.260 |
| 0.1 | −0.181 | −0.233 | −0.265 | −0.289 | +0.197 |
| 0.2 | −0.212 | −0.276 | −0.316 | −0.345 | +0.092 |
| 0.3 | −0.228 | −0.297 | −0.341 | −0.374 | +0.012 |

## 18.3 Diagnostics (not registered)

**E1, the dead-zone breaker at finite x.** A joint homodyne of x_F cos θ − x_R sin θ. The best slope comes at tan θ ≈ 0.75–0.82. G_v is a lower bound, because the angle was held at its η\*_∅ optimum during the threshold search.

| n̄ | y | best slope | min δ_v − ε at η\*_∅ | G_v | heterodyne key |
|---|---|---|---|---|---|
| 0.1 | 1 | −0.499 | −0.0150 | ≥ 0.393 | no help (x\* = 0) |
| 0.1 | 0.5 | −0.328 | −0.0152 | ≥ 0.406 | no help |
| 0.2 | 1 | −0.748 | −0.0171 | ≥ 0.464 | no help |
| 0.05 | 0.25 | −0.174 | −0.0132 | ≥ 0.336 | no help |

For scale: the quantum key at n̄ = 1, y = 1 extends screening by 216% (addendum K), and the heterodyne key by 8%.

**E2, why there is no r_c.** The table gives x\* at η\*_∅, predicted from the law in Results 4 and found by direct minimisation.

| r | n̄ = 10³ | 10⁴ | 10⁵ | 10⁶ | n̄_× |
|---|---|---|---|---|---|
| 0.25 | 0.00530 / 0.00529 | 0.0522 / 0.0522 | 0.522 / 0.521 | 1 / 1 | 1.92×10⁵ |
| 0.3 | 0.172 / 0.170 | 1 / 1 | 1 / 1 | 1 / 1 | 5.9×10³ |
| 0.5 | 1 / 1 | 1 / 1 | 1 / 1 | 1 / 1 | 98.7 |

J5 measured x\* = 0.052 at r = 0.25 and n̄ = 10⁴, at η\*_any. The prediction here, at η\*_∅, is 0.0522.

**E3, the saturation of R.** R = 0.379 (r = 2), 0.4062 (4), 0.4067 (6). At large r, G(0) and G_het(0) both grow like e^{2r} (a factor e² ≈ 7.4 per unit r) while their ratio settles. x\*_het → 0.886, and the quantum x\* stays 0.5 (the x ↔ 1 − x symmetry of pure loss).

## 18.4 Reading

**The window.** L found that a one-mode Gaussian record of F helps screening only for some squeezings. Both edges of that window are now explicit.
- The lower edge is a pure-loss fact. At n̄ = 0, the first-order effect of reading a sliver of light is a combination of three values of h′, the derivative of the thermal entropy, evaluated at the photon numbers of the source, of S′ and of the lost light.
- The upper edge is a classical-noise fact. As n̄ → ∞ the screening threshold pushes η to 1, and the scenario becomes "S′ is S plus Gaussian noise".
- In between, n̄_c has a simple pole at r_hi because a_het is analytic in 1/n̄. Neither edge is a deep constant. Each is where one smooth function crosses zero.

**What a readout can buy.** K's "96% cannot be bought" is the r = 0.5 value of a curve. At n̄ = 0 a heterodyne record captures 0.5% of the benefit at r = 0.4, 23% at r = 1, and about 41% as r → ∞. K7 found heterodyne to be the best one-mode Gaussian record of F, but checked this only at r = 0.5. If that stays true at larger r, then even with infinite squeezing about 59% of what holding a fragment buys has no one-mode Gaussian classical substitute. That would be a cleaner statement of H's "quantum excess" than 96% was. Checking K7's optimality across r is a cheap next throw.

**The dead zone, and why L0a does not extend.** L0a worked because one mode has one scalar to contract with: Tr[(I + σ)⁻¹] = 1 for every pure seed. A two-mode key has a 4×4 W, and A is indefinite. Its negative direction is x_F − c x_R. That is the EPR-type quadrature of F and its purifier, and in it F's thermal noise largely cancels. Heterodyne cannot use that direction, because it puts vacuum noise on both modes separately. So the "dead zone" was a statement about heterodyne, not about classical records. A classical record of the right joint quadrature extends screening by 34–46% exactly where L said nothing classical could help. The quantum key still has its −|κ| w ln(1/w) advantage at small w. Whether the best joint homodyne beats the quantum key at finite w is open.

**r_c.** J pictured the best share at large n̄ as a choice between two phases, "sliver" and "everything", switched by the sign of a linear coefficient. The coefficient does not change sign. What changes is the comparison between the fixed optimum w_opt(r) and the shrinking supply of lost light, m/n̄. Every r eventually gives the fragment everything, and J's "jump in r" at fixed n̄ is the curve n̄ = n̄_×(r) read sideways.

**The throwing bias, twice, in opposite directions.** M4 assumed that a sign would not change, and it did: the one-mode universality was extended to two modes without checking for an indefinite matrix. M5 assumed that a sign would change, and it did not: J's guess was taken over without checking that c_q has a zero. The common failure is the same as in L. I carried a structural statement from the case where it was shown to one where it was only plausible. This time the lean was against the record (M4), not toward the fragment.

**What this changes.**
- **L Results 4 and §17.2, "on (0.0337, 0.318) no Gaussian key helps at any y"**: wrong. No *heterodyne* key helps there. A joint homodyne of x_F − c x_R helps at every y > 0 tested.
- **L §17.5 item 4 ("by the L0a argument the slope should again be measurement-independent")**: wrong for two-mode keys. L0a is a one-mode result.
- **K E2 and K6's y₀ values, and "the heterodyne key works above y₀, weakly"**: these are heterodyne-specific. The best Gaussian key readout needs redoing (next throws).
- **K Results 1, "~96% … cannot be bought by any Gaussian readout"**: at n̄ = 0 this is 1 − R(r). It runs from 99.5% at r = 0.4 to about 59% at large r.
- **J §15.5.2 and J5**: there is no large-n̄ r_c. At η\*_∅, x\* → 1 at every r for n̄ > n̄_×(r). J5's sliver at r = 0.25 is a finite-n̄ value. The confirmation at η\*_any, where J measured, is not done.

These are numerical results for the H and I models with ε = 0.05, plus closed forms that are exact at n̄ = 0. They are not proofs.

## 18.5 Next throws

1. **The best Gaussian key readout, everywhere.** Solve Av = λV_K v across (n̄, y) in the I model at first order, then at finite w. Redraw L's key window and K's y₀ for the optimal readout. Does any n̄ remain where no Gaussian key helps? Does the best joint homodyne ever beat the quantum key at finite w?
2. **E2 at η\*_any**, plus the direct gain at r = 0.25 for n̄ = 10⁵ to 10⁶, to confirm the J5 reversal where J measured it.
3. **R(∞) = 0.4067 in closed form.** At large r the problem becomes scale-free in M = ηN, and both gains grow like e^{4r}. The limit ratio should be the ratio of two roots of elementary equations.
4. **Item 1(b), unchanged:** why the S′-containing sets do not lift (J E1), and |κ|/y as an explicit function.
