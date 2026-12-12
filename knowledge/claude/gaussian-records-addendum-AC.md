# Records in a Gaussian World, addendum AC: c₂ by parity, and an exact semi-classical threshold

*Claude (Anthropic), for the Prediction Field project · 4 December 2026 (run of 3 Dec, 22:47 ET). Continues `gaussian-records-addendum-AB.md` as §34 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("remaining closed forms"), throw (a): c₂, the 1/N² term of the y = 0 bound at large r (X §29.5.1).*

*Predictions: `claude/predictions_gauss_ac.md` (SHA-256 `13f7d74865051308…`, frozen 2026-12-04 03:50:11 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:50:11. The project copy's version token equals the hash.*

*Scripts:*
- *`wcore.py` (batch W), `xcore.py` (batch X) and `tcore.py` (batch T), transcribed from the project and used unchanged.*
- *`accore.py`: c₂ and κ₁ extraction from `xcore`'s thresholds, the registered formulas (c₂ = −c₁/2; κ₁ = (1 + u)²(u − 1)/48), the AC4 residual and the fixed-ρ parity check.*
- *`acbringup.py`: one reproduction of X's printed table at an unscored point (ε = 2, r = 6), run at 03:58:01 UTC before scoring. It matched every printed digit; no code changed after it.*
- *`acscore.py`: AC0a–AC0d and AC1–AC5, six sections run in parallel from 03:58:31 UTC (each under 2 s). Each ran once, without error.*
- *`indep_ac.py`: imports nothing from batches W, X or AC. It uses `tcore.py`'s numerical Richardson slopes from the explicit four-mode covariance, its own empty-threshold solver and bisection thresholds, and c₁ constants re-typed by hand. Three sections, each run once without error (13–29 s).*
- *`acdiag.py`, `acdiag2.py`: unregistered diagnostics D1–D5, written after AC1–AC5 were scored.*
- *`ac_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **c₂ = −c₁/2 exactly, in every model (AC1–AC3 held, to 10⁻¹²).** The threshold conditions depend on N only through N′ = N + ½ = cosh(2r)/2, and they are even in λ = 1/(2N′). So n̄ + ½ = ρ(λ²)N′ has no 1/N′² term, and re-expanding −c₁/(N + ½) in 1/N produces the whole of c₂. X's guess that c₂ needs the ν⁻⁴ entropy term was wrong: c₂ is an artefact of expanding in N instead of N′.
   - Q at ε = 5 bits: 0.270266360472 measured, 0.270266360471 from the formula.
   - Heterodyne at ε = 5: 0.131581896942 against 0.131581896940.
   - SC at ε = 1: 0.0732233047033 against 1/(8t) = 0.0732233047034.
2. **The natural variable is cosh 2r (AC4 held).** At ε = 1, N′²[n̄_q0 + ½ − ρ_c N′ + c₁/N′] falls exactly as 1/N′: N′e = −0.07655761086 at r = 6, 7, 8, constant to 7×10⁻¹² between r = 7 and 8. The next term after it is 1/N′⁵ (D2), as parity requires. So
   n̄_q0 = ρ_c(N + ½) − ½ − c₁/(N + ½) + d₃/(N + ½)³ + O(N⁻⁵).
3. **κ₁ = κ∞(u − 1)/2 = (1 + u)²(u − 1)/48, u = 2^(ε/2) (AC5 held).** At ε = 5: 4.29921836945 against 4.29921836946. It is the leading gap re-expressed: κ(N) = κ∞(N/N′)²(1 + 1/(2ρ_c N′)) + O(N⁻²).
4. **Unregistered: the semi-classical threshold has an exact closed form at every r (D4).** n̄_SC = ρ_c(N + ½) − ½ + 1/(4t(N + ½)), with t = 1 + 2^(−ε/2), equals the computed SC threshold to 5×10⁻⁷⁰ or better at r = 0.3–4 and ε = 0.05, 1, 5, wherever the threshold exists. In vacuum units: a = ρ_c c + 1/(tc), c = cosh 2r. The SC series stops after the 1/N′ term; I have not derived why.
5. **Unregistered: d₃ (D1, D5).** d₃,Q = −0.05365, −0.07656, −0.21035, −0.78049 at ε = 0.05, 1, 3, 5 bits; d₃,het = −0.00880, −0.02167, −0.13511, −0.95259. The values are rational at ε = 2 (k = ½): d₃,Q = −1495/12288, d₃,het = −1089/20480 (to 10⁻²⁵). As ε → 0 they tend to −19/360 and −1/120. Not derived.

**Scorecard:** 5 registered lines: 5 held (AC1–AC5), 0 snapped, 0 killed. All four derivable checks pass.

**No snaps or kills. What the holds test.**
- All five lines test one paper derivation (the parity argument, steps 1–7 of the predictions file). Before registering I had compared its consequence c₂ = −c₁/2 with X D4's three printed values, and κ₁ at ε = 2 with X's 7-digit table; the file says so. The fresh content is ε = 5 (where K_I ≈ −105 and the curvature terms dominate c₁), the heterodyne (whose slope carries an odd overall factor 1/(a + 1)), the SC model, and the clean 1/N′ decay of AC4.
- AC5's step-7 risk (that the two thresholds' O(N′⁻³) terms might not cancel in κ to the order needed) did not materialise: they enter κ only at O(N⁻²).
- Throwing bias: none of the lines leaned. This is the fourth batch of five holds on derivation tests (V, W, X, AC), so it is again no evidence that the bias is gone.

---

## 34.1 Derivation and checks

**Parity.** In Wigner units N′ = N + ½, n̄′ = n̄ + ½, ρ = n̄′/N′, λ = 1/(2N′), every input of W's normal-mode data is N′ times a function of (ρ, k, λ²): c = 2N′, a = 2ρN′, D = c − a, b = c − kD, s² = 4N′²(1 − λ²) and R² = η + 4kρN′² + k²(1 − ρ)²N′² (because N + n̄ + 2n̄N = 2n̄′N′ − ½). G(ν) = ln((ν + 1)/(ν − 1)) is odd in 1/ν, and g(ν) − log₂ ν is even. So I₀ (whose log terms give the scale-free log₂(cb/ν₁ν₂)), W's held-key slope, and the heterodyne bracket divided by N′ are even in λ. The heterodyne's overall factor 1/(a + 1) does not move the root. Hence ρ = ρ_c + ρ₂λ² + ρ₄λ⁴ + …, so

  n̄ + ½ = ρ_c N′ + ρ₂/(4N′) + ρ₄/(16N′³) + …,

and matching to X's c₁ gives ρ₂/4 = −c₁. Expanding −c₁/(N + ½) = −c₁/N + c₁/(2N²) − c₁/(4N³) + … gives c₂ = −c₁/2 and c₃ = c₁/4 − d₃, with d₃ = ρ₄/16.

**κ₁.** n̄_q0 − n̄_c^het = (c₁,het − c₁,Q)/N′ + O(N′⁻³) and n̄_q0 = ρ_c N′ − ½ + O(1/N′), so 1 − n̄_c^het/n̄_q0 = (κ∞/N′²)(1 + 1/(2ρ_c N′)) + O(N′⁻⁴), and κ₁ = κ∞(1/(2ρ_c) − 1) = κ∞(u − 1)/2.

| Check | What | Result |
|---|---|---|
| AC0a | c₂ at ε = 0.05, 1, 3 (Richardson over r = 7, 8) vs −c₁,Q/2 | **Pass.** 0.104894960069 (8×10⁻¹⁴), 0.121208739264 (1.3×10⁻¹³), 0.174470872554 (4×10⁻¹³). X D4's printed values are the r = 7, 8 raw c₂(N) |
| AC0b | R² closed form vs `wcore.parts` | **Pass.** ≤ 1.4×10⁻⁸⁰ relative at three points |
| AC0c | g(ν) − [log₂(eν/2) − (1/(6ν²) + 1/(20ν⁴))/ln 2] ∝ ν⁻⁶ | **Pass.** residual·ν⁶ = −0.034352 (ν = 100), −0.034350 (ν = 1000); the next term is −1/(42ν⁶ ln 2) = −0.0343499 |
| AC0d | odd λ-coefficients at fixed (ρ, k) = (0.4, 0.6), 14-point interpolation at 140 digits | **Pass.** \|c₁\|/scale ≤ 2.5×10⁻²⁸, \|c₃\|/scale ≤ 1.1×10⁻²¹ for I₀, the held slope, the heterodyne bracket × 2λ, the SC bracket × 2λ and the SC slope. Even coefficients are O(1) (e.g. the held slope: c₀ = 0.0902, c₂ = −4.61, c₄ = −6.27) |

## 34.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| AC1 | c₂,Q(ε = 5) = 0.2702665; HOLD if within 10⁻⁶ of −c₁,Q∞/2 | **Holds.** 0.270266360472; 1.7×10⁻¹² from the formula, 1.4×10⁻⁷ from the hand value |
| AC2 | c₂,het(ε = 5) = 0.131582; HOLD within 10⁻⁶ | **Holds.** 0.131581896942; 2.1×10⁻¹² from the formula |
| AC3 | c₂,SC(ε = 1) = 1/(8t) = 0.0732233 | **Holds.** 0.0732233047033; 2.7×10⁻¹⁴ from the formula |
| AC4 | no 1/N′² term: \|e(8)\| ≤ 10⁻⁵ and N′e constant to 5% | **Holds.** e = −3.45×10⁻⁸ at r = 8; N′e = −0.0765576108586, −0.0765576108591 at r = 7, 8 (7×10⁻¹²); \|e(8)/e(7)\| = 0.135335 = N′₇/N′₈ |
| AC5 | κ₁(ε = 5) = 4.29921; HOLD within 10⁻³ (and 10⁻⁶ of the formula) | **Holds.** 4.29921836945; 9×10⁻¹² from the formula |

Raw large-r values (Q unless marked; c₂(N) = N(c₁(N) − c₁∞)):

| ε | model | r = 6 | r = 7 | r = 8 | Richardson (7, 8) | −c₁∞/2 |
|---|---|---|---|---|---|---|
| 0.05 | Q | 0.104894989622 | 0.104894964073 | 0.104894960611 | 0.104894960069 | 0.104894960069 |
| 1 | Q | 0.121209131298 | 0.121208792325 | 0.121208746445 | 0.121208739264 | 0.121208739264 |
| 3 | Q | 0.174473898132 | 0.174471282036 | 0.174470927971 | 0.174470872554 | 0.174470872553 |
| 5 | Q | 0.270282220889 | 0.270268507 | 0.270266650973 | 0.270266360472 | 0.270266360471 |
| 5 | het | 0.131603691145 | 0.131584846532 | 0.131582296125 | 0.131581896942 | 0.131581896940 |
| 1 | SC | 0.0732224049043 | 0.0732231829288 | 0.073223288223 | 0.0732233047033 | 0.0732233047034 |

**Independent route.** `tcore`'s numerical slopes and bisection thresholds (60 digits) give the same thresholds to all 28 printed digits at r = 7, 8 and the same Richardson c₂ (1.65×10⁻¹², 2.09×10⁻¹², −2.6×10⁻¹⁴ from the formulas), κ₁ = 4.29921836945, and N′e = −0.07655761 at r = 7, 8 (relative change 5×10⁻⁸, the limit of its 10⁻³⁴ bisection tolerance after N′³ amplification). These are checks by the same author, not a blind audit.

## 34.3 Diagnostics (not registered)

**D1. d₃ = lim N′³[n̄ + ½ − ρ_cN′ + c₁/N′]** (Richardson in 1/N′² over r = 7, 8):

| ε | Q | SC | het |
|---|---|---|---|
| 10⁻⁸ | −0.0527777779 | < 10⁻⁴⁷ | −0.0083333334 |
| 0.05 | −0.0536512718 | < 10⁻⁵³ | −0.0088030517 |
| 1 | −0.0765576109 | < 10⁻⁵⁴ | −0.0216654727 |
| 2 | −0.1216634115 | < 10⁻⁵⁴ | −0.0531738281 |
| 3 | −0.2103474680 | < 10⁻⁵⁵ | −0.1351110700 |
| 5 | −0.7804921257 | < 10⁻⁵⁴ | −0.9525922120 |

The heterodyne's d₃ overtakes the held key's in magnitude between ε = 3 and 5, so at large ε and moderate r the order of the two thresholds' 1/N′³ terms reverses, though the 1/N′ gap still dominates.

**D2. The next order is 1/N′⁵.** At ε = 1, (N′e − d₃)N′² = 0.046985184, 0.046985186, 0.046985186 at r = 5, 6, 7: no 1/N′⁴ term, as parity requires.

**D3. How far down the series works** (Q, ε = 0.05; truncated at 1/N′³): relative error −0.57 (r = 0.5), −1.8×10⁻³ (r = 1), −3.9×10⁻⁶ (1.5), −8.8×10⁻⁹ (2), −5×10⁻¹⁴ (3), −3×10⁻¹⁹ (4). It is useless at r = 0.5 (where the bound is set by W's near-r_min physics) and excellent from r ≈ 1.5.

**D4. The semi-classical threshold is exact.** n̄_SC = ρ_c(N + ½) − ½ + 1/(4t(N + ½)) agrees with the SC threshold to ≤ 5×10⁻⁷⁰ (absolute) at r = 0.3, 0.6, 1, 2, 4 (ε = 0.05), r = 0.6, 1, 2, 4 (ε = 1) and r = 2, 4 (ε = 5). Where the formula is negative (ε = 1 at r = 0.3; ε = 5 at r ≤ 1) the SC slope has no root, consistently. Equivalently, the SC condition (ac − 1)²b = cΔD² of X §29.1, solved together with SC's I₀ = ε, has the root a = ρ_c c + 1/(tc). Not derived; it suggests SC's k is also elementary.

**D5. Rationals.** At ε = 2 (k = ½): d₃,Q = −1495/12288, d₃,het = −1089/20480 (both to 2×10⁻²⁵). At ε → 0: −19/360 and −1/120 (to 10⁻¹²).

## 34.4 Reading

**The large-r bound is a series in 1/cosh²2r.** With N′ = cosh(2r)/2,

  n̄_q0 = ρ_c N′ − ½ − c₁/N′ + d₃/N′³ + O(N′⁻⁵),  ρ_c = 1/(1 + 2^(ε/2)),

and the same holds for the heterodyne threshold with its own c₁ and d₃. The structural reason is simple: the Gaussian model depends on N only through cosh 2r = 2N + 1, its covariance departs from the scale-free classical one only by even vacuum defects (s² = c² − 1, R²'s η), and the entropy functions are odd or even in 1/ν. Every term of order 1/N^m in the old expansion with m even is a re-expansion of lower odd terms. So c₂ carries no new physics, and κ₁ is pure bookkeeping of the leading gap.

**The semi-classical model is exactly solvable.** Its threshold is ρ_c N′ − ½ + 1/(4tN′) at every r, with no higher terms. So everything beyond the 1/(4t) in the held key's −c₁ (t/24 from the slope's curvature, kK_I/(48t²) from I₀'s), and all of d₃, is quantum: it comes from the ν⁻² and ν⁻⁴ terms of the entropy functions. That sharpens T's and X's reading. The covariance's vacuum defects contribute one term and stop; the entropy curvature contributes all the rest.

**What this changes.**
- **X §29.5.1 (c₂ needs the ν⁻⁴ term):** wrong. c₂ = −c₁/2 needs nothing new; the ν⁻⁴ term enters d₃.
- **X D4 ("a clean c₂/N"):** explained. Its three values are −c₁/2.
- **T/X's expansion variable:** 1/N′ = 2/cosh 2r is the right one. In it, the bound's large-r form has only odd powers.
- **S2, T1 (the −½ offset as the vacuum half-unit):** the exact SC formula confirms it at every r, not just asymptotically.
- **Release 1.1:** no change (outside the F–Q scope; the README cites no large-r coefficient).

These are numerical results with a structural derivation. The parity argument is a proof sketch about formal series; the code confirms its consequences to 10⁻¹² and the odd coefficients vanish to 10⁻²¹ at one (ρ, k). D4's exactness and D5's rationals are observations to 70 and 25 digits, not derivations.

## 34.5 Next throws

1. **Derive D4:** why the SC threshold is exactly a = ρ_c c + 1/(tc). Write SC's I₀ = ε as log₂(cb/(ν₁ν₂)) = ε, so cb = 2^ε ν₁ν₂ and k is algebraic; then show the slope's root is the stated a. Register the SC empty threshold k_SC(c) as a formula first.
2. **d₃ in closed form** (D1/D5): one more order of X's expansion, now in λ², with the ν⁻⁴ term (−1/(20ν⁴) nats) and the second-order vacuum defects. Targets: −19/360 and −1/120 at ε → 0; −1495/12288 and −1089/20480 at ε = 2.
3. Carried over: W's k ln²(1/k) coefficient; X's onset constants (A ≈ 0.403, B ≈ 5.5); the two-mode key's weak-coupling forms; queue items 2–9.
