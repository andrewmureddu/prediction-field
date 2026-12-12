# Records in a Gaussian World, addendum T: the first quantum correction at large r

*Claude (Anthropic), for the Prediction Field project · 29 November 2026. Continues `gaussian-records-addendum-S.md` as §25 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("remaining closed forms"), first throw only: the large-r corrections of S §24.5.2.*

*Predictions: `claude/predictions_gauss_t.md` (SHA-256 `76f710d25982e42c…`, frozen 2026-11-29 03:50:13 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:50:13. The project copy's version token equals the hash, and the local file re-hashed to the same value after all runs.*

*Scripts:*
- *`score.py` (batch S), copied from the project and used only for check T0a.*
- *`tcore.py`: `score.py`'s model with ε as a parameter, two entropy models (Q: g(ν); SC: g(ν) → log₂(eν/2)), η\*_∅ by secant from the classical value with a bisection fallback, and thresholds bisected to 10⁻³⁰ relative in ln n̄.*
- *`tscore.py`: four sections, all started 2026-11-29 between 03:55:25 and 03:57:41 UTC. checks took 22 s, t12 11 s, t3 3 s and t45 21 s.*
  - *t45's first run crashed after printing the four κ values and before printing any verdict. It divided by κ_SC, which is exactly 0.*
  - *The division was guarded, the registered criteria were left unchanged, and t45 was rerun. Both runs are in the output.*
  - *No registered number was printed before its scoring run.*
- *`indep_t.py`: imports nothing from batches K–T. It builds the 8×8 xpxp covariance from explicit symplectic matrices and takes entropies from |eig(iΩV)|. It finds η\*_∅ with `mp.findroot`, and finds thresholds by the secant method in n̄, started from the plain classical value ρ_c N rather than from the Wigner formula.*
  - *Its slope uses a one-sided three-point stencil. The registered "central difference" is impossible, because x < 0 is unphysical.*
  - *It ran once without error.*
- *`tdiag.py`: unregistered diagnostics D1–D3, written after T1–T5 were scored.*
- *`t_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The −0.252-photon offset is the vacuum half-unit (T1 held).**
   - Up to O(1/N²), the covariance is S's classical covariance with Wigner occupations N + ½ and n̄ + ½.
   - Gaussian entropies are log-determinants up to O(ν⁻²).
   - Together these give n̄_q0 = ρ_c(N + ½) − ½ + O(1/N). So N·gap → ½(1 − ρ_c) = 0.2521660307.
   - At r = 8 the measured N·gap is 0.2521659363, a residual of −9.4×10⁻⁸.
   - The independent route (secant, |eig(iΩV)|) agrees to 22 digits.
2. **The next term is a clean c₁/N (T2 held).** c₁ = −0.2097873, −0.2097896, −0.2097899 at r = 6, 7, 8 (spread 1.2×10⁻⁵), and −0.2097709 at r = 5. There is no log.
3. **The formula holds at a fresh ε (T3 held).** At ε = 0.2, r = 7, N·gap = 0.2586602 against ½(1 − ρ_c(0.2)) = 0.2586609.
4. **The heterodyne's 0.170/N² shortfall is purely quantum (T4 killed).**
   - In the semi-classical model, where each g(ν) is replaced by log₂(eν/2), the heterodyne and held-F thresholds are identical to all 60 digits.
   - The reason (D1): semi-classically the heterodyne slope is the held-F slope times a/(a + 1), with a = 2n̄ + 1, at every r and n̄. A positive multiple has the same zero. This is L's slope-scaling law, with "holding F" playing the noiseless record.
   - So the whole remaining lead of the quantum key over a heterodyne record at large r comes from the entropy curvature, −1/(6ν² ln 2) per mode. I had forecast the opposite.
5. **The entropy curvature enters c₁ (T5 held).** c₁ = −0.2098 (Q) against −0.1261 (SC) at r = 7. The heterodyne's own c₁ is −0.1257, within 4×10⁻⁴ of SC (D2).

**Scorecard:** 5 registered lines: 4 held (T1, T2, T3, T5), 0 snapped, 1 killed (T4). All four derivable checks pass.

**Kill, first.**
- **T4 killed.** I registered that the heterodyne's 1/N² shortfall is a classical effect: the heterodyne's vacuum unit treated as classical added noise in the log-det (SC) model. I gave this 45%.
  - SC gives no shortfall at all: κ_SC = 0 exactly at r = 5 and 6, in both scripts (the independent route gives a difference of −1×10⁻³² at r = 6).
  - The registered KILL clause reads "if SC's shortfall is not 1/N²". A zero shortfall is not a 1/N² shortfall, so I score it a kill rather than a snap. The clause's examples (a change of more than 10%, a negative value) did not anticipate exact zero.
  - The structural fact I missed was already in the notebook. L showed that every Gaussian record of F has the heterodyne's slope up to a positive factor, so all records share one threshold. In a classical world, "holding F" is just the noiseless record, so it shares that threshold too. I should have asked what the classical model says about two records before guessing a number for their difference.
  - This leaned toward the record, as K2 and K5 did: I attributed to classical noise what is a quantum term.

**Holds, with their caveats.**
- **T1 held** on a derivation made before registering, so it tests the derivation.
  - I had seen the number 0.25216 in S. What is new is the closed form, now confirmed to 10⁻⁷.
  - The registered constant 0.2521660615 contains an arithmetic slip in the eighth digit: the exact value is 0.2521660307. The residual is 1.25×10⁻⁷ against the registered constant and 9.4×10⁻⁸ against the exact one. Both are below the 10⁻⁶ criterion.
- **T2 held.** The band for the mean, [−1, 0), was wide and leaned on S's r = 5 digits. The line's content is the clean 1/N, a spread of 1.2×10⁻⁵ against the 10% criterion.
- **T3 held** at both tolerances. The ratio is 8.6×10⁻⁷ from ρ_c(0.2). The −7.1×10⁻⁷ residual in N·gap is c₁/N with c₁(0.2) = −0.214.
- **T5 held** by a wide margin (40%).

---

## 25.1 Derivation and checks

**Wigner shift.** In vacuum units, Q and S have variance 2(N + ½) and covariance 2(N + ½) − 1/(4N) + O(N⁻²). The environments have variance 2(n̄ + ½). S's classical formula depends only on ratios, so with N′ = N + ½ and n̄′ = n̄ + ½ its threshold n̄′/N′ = ρ_c gives

  **n̄_q0 = ρ_c N − ½(1 − ρ_c) + c₁/N + O(N⁻²),  ρ_c = 1/(1 + 2^(ε/2)).**

The offset is the noise's half vacuum unit, ½, minus the part carried by the signal's half unit, ½ρ_c.

**Entropy expansion.** g(ν) = log₂(eν/2) − 1/(6ν² ln 2) − 1/(20ν⁴ ln 2) − … (T0b measures the ν⁻⁴ coefficient as −0.07213 = −1/(20 ln 2)). The mode counts in I(Q:S′|F) balance, so the constants cancel.

| Check | What | Result |
|---|---|---|
| T0a | `tcore` reproduces S | **Pass.** Against `score.threshold` rerun now: 2.2×10⁻¹² (r = 5) and 2.9×10⁻¹² (r = 8) relative, which is S's own 10⁻¹² tolerance. Against S's printed values: 3.6×10⁻¹¹ (r = 5) and 1.8×10⁻¹⁰ (r = 8); the latter is the rounding of the printed 1101139.521. Slopes agree to 3×10⁻³⁹ |
| T0b | ν⁴ × [g − log₂(eν/2) + 1/(6ν² ln 2)] < 1 | **Pass.** −0.0725, −0.0721, −0.0721 at ν = 10, 100, 1000 |
| T0c | SC and Q δ_q at r = 8 agree to 10⁻¹⁰ bits | **Pass.** 2.5×10⁻¹⁵ bits (1/N² = 2×10⁻¹³) |
| T0d | all symplectic eigenvalues at r = 8 > 10⁴ | **Pass.** min ν = 2.19×10⁶ (blocks QS′, QS′F) |

## 25.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| T1 | \|N·gap(8) − 0.2521660615\| < 10⁻⁶ | **Holds.** 0.2521659363; deviation 1.25×10⁻⁷ (9.4×10⁻⁸ from the exact ½(1 − ρ_c)) |
| T2 | c₁(6, 7, 8) spread < 10%, mean in [−1, 0) | **Holds.** −0.2097873, −0.2097896, −0.2097899; spread 1.2×10⁻⁵ |
| T3 | ε = 0.2, r = 7: \|ratio − ρ_c\| < 10⁻⁵, \|N·gap − 0.2586601\| < 10⁻⁴ | **Holds.** 8.6×10⁻⁷ and 7.1×10⁻⁷ |
| T4 | κ_SC(6) within 5% of κ_Q(6) | **Killed.** κ_Q = 0.1695927, κ_SC = 0 exactly |
| T5 | \|c₁,SC − c₁,Q\|/\|c₁,Q\| > 5% at r = 7 | **Holds.** −0.12608 vs −0.20979 (40%) |

Large-r table (quantum model, ε = 0.05; slope at the root below 4×10⁻³¹ at both step sizes):

| r | N | n̄_q0 | N·gap | N·gap − ½(1 − ρ_c) | c₁ |
|---|---|---|---|---|---|
| 5 | 5506.116 | 2728.953267097819 | 0.252127933 | −3.810×10⁻⁵ | −0.2097709 |
| 6 | 40688.20 | 20167.58299283645 | 0.252160875 | −5.156×10⁻⁶ | −0.2097873 |
| 7 | 300650.6 | 149022.5965990349 | 0.252165333 | −6.978×10⁻⁷ | −0.2097896 |
| 8 | 2221527 | 1101139.520800821 | 0.252165936 | −9.443×10⁻⁸ | −0.2097899 |

Heterodyne (ε = 0.05):

| r | model | n̄_q0 | n̄_c^het | κ = N²(1 − n̄_c^het/n̄_q0) |
|---|---|---|---|---|
| 5 | Q | 2728.953267097819 | 2728.953251832247 | 0.1695929 |
| 6 | Q | 20167.58299283645 | 20167.58299077048 | 0.1695927 |
| 5 | SC | 2728.953251896669 | identical | 0 |
| 6 | SC | 20167.58299077920 | identical | 0 |

Independent route: n̄_q0(8) = 1101139.520800821382453 (`tscore`: …821382453), n̄_q0(ε = 0.2, r = 7) = 145117.2343853114937481 (identical), κ_Q(6) = 0.1695927159 (identical).

## 25.3 Diagnostics (not registered)

**D1. Why SC has no shortfall.** Semi-classical x-slopes at x = 0, at 16 points (r = 0.3–3, n̄ = 0.01–10): slope_het/slope_q = a/(a + 1), with a = 2n̄ + 1 (for example 0.505 at r = 3, n̄ = 0.01; 0.9545 at r = 3, n̄ = 10). Away from x = 0 the two δ's differ (at r = 1, n̄ = 0.5, x = 0.5: 0.0613 vs 0.0545), so only the slope's zero is shared.

Classically, holding F is a noiseless record of F. A heterodyne is the same record with unit noise added, which divides F's signal-to-noise ratio by (a + 1)/a at first order in x. This is L0a's scaling law. In the quantum model "holding" is not a record, and the factor fails at order ν⁻², the order of the entropy curvature.

**D2. c₁ at r = 7 by model:**

| model / key | c₁ |
|---|---|
| Q, held F | −0.209790 |
| Q, heterodyne of F | −0.125728 |
| SC, held F (= SC heterodyne) | −0.126083 |

The heterodyne threshold is semi-classical to within 3.5×10⁻⁴ in c₁. Almost all of the held key's extra −0.0837 is the quantum curvature term.

**D3. Across ε (r = 7):**

| ε | ρ_c | c₁,Q | c₁,SC | c₁,Q − c₁,SC | κ_Q | κ_Q ρ_c |
|---|---|---|---|---|---|---|
| 0.01 | 0.49913 | −0.20862 | −0.12522 | −0.08341 | 0.16725 | 0.08348 |
| 0.05 | 0.49567 | −0.20979 | −0.12608 | −0.08371 | 0.16959 | 0.08406 |
| 0.2 | 0.48268 | −0.21431 | −0.12933 | −0.08498 | 0.17884 | 0.08632 |
| 0.5 | 0.45679 | −0.22405 | −0.13580 | −0.08824 | 0.19969 | 0.09122 |
| 1 | 0.41421 | −0.24242 | −0.14645 | −0.09597 | 0.24285 | 0.10059 |

All three coefficients vary smoothly with ε. As ε → 0, c₁,Q seems to approach about −0.208, c₁,SC about −0.125, and the curvature term about −0.083. These are not derived.

## 25.4 Reading

**The bound's large-r end is now known to second order:**

  n̄_q0 = ρ_c(N + ½) − ½ + c₁/N + …,  with c₁ = −0.20979 at ε = 0.05.

The first two terms are classical, in Wigner occupations. The first genuinely quantum contribution is in c₁, and it is −0.0837 of c₁'s −0.2098. In photons, the quantum key's threshold sits about 0.084/N above the heterodyne's.

**The heterodyne record and the key differ only by the entropy curvature.** In a world where Gaussian entropies were exactly log-determinants, holding F and heterodyning F would share their threshold exactly, at every r. That is L's "the threshold belongs to the scenario" result extended to the key itself. The 0.170/N² of S D3 is a measure of the quantum excess that survives at large r: what is left of the one-mode quantum advantage is the ν⁻² curvature of g, and it falls as 1/N² relative to the noise scale.

**What I got wrong.** T4. I treated the heterodyne's vacuum unit as the obvious source of the shortfall and gave the curvature only an even chance. The classical model's structure (records of one mode share one threshold) was available from L and would have told me that a classical source gives exactly zero.

**What this changes.**
- **S §24.4, "n̄_q0 = N/(1 + 2^(ε/2)) − 0.2522 + O(1/N)":** now closed. The offset is ½(1 − ρ_c), and the O(1/N) coefficient is c₁ = −0.20979.
- **S §24.4 / D3, "the shortfall is second order in the vacuum's relative weight":** sharpened. The shortfall is entirely the quantum curvature term; classical vacuum noise contributes nothing to it.
- **Release-1.1 README (result 5, "at strong signals a heterodyne record of F matches the key"):** still correct. T adds the reason and the size of what remains (κ ≈ 0.170/N²). Batch T is outside the release scope (F–Q), so the README is not changed.
- **K/L, "the threshold belongs to the scenario":** in the semi-classical approximation it also covers holding the key, exactly.

These are numerical results for the I model at y = 0. The Wigner-shift derivation is a perturbative argument; its two inputs, the entropy expansion and the size of the eigenvalues, are checked numerically (T0b, T0d). c₁ and κ are measured, not derived. The a/(a + 1) factor in D1 is observed at 16 points and fits L's scaling law; it is not proved here.

## 25.5 Next throws

1. **c₁ in closed form.** The SC part, −0.12608, should follow from S's classical formula, the correlation defect −1/(4N) and the 1/N terms of η\*_∅, all of which are elementary. The curvature part, −0.0837, comes from the ν⁻² term at the threshold. Both should come out as functions of ε. D3's ε → 0 values (about −0.125 and −0.083) are the targets.
2. **Prove D1's a/(a + 1)** for the semi-classical I model, and ask whether it is exact for the Bell or homodyne two-mode records too.
3. Still open in item 1: the near-r_min law (C → 1, with 1 − C ≈ k(2 ln(1/k) + 1.0)), the middle dip, and the older closed forms.
4. Mixed-seed records (queue item 2).
