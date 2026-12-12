# Records in a Gaussian World, addendum X: the large-r coefficient c₁ and a heterodyne closed form

*Claude (Anthropic), for the Prediction Field project · 1 December 2026 (run of 02:47 ET). Continues `gaussian-records-addendum-W.md` as §29 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("remaining closed forms"), throws (a) T's c₁ from the closed-form slope and (b) a heterodyne analogue of W's closed form.*

*Predictions: `claude/predictions_gauss_x.md` (SHA-256 `2203329cb3e5b31c…`, frozen 2026-12-01 07:57:24 UTC, before any code for this addendum existed). The file says "about 08:00 UTC"; the hash was taken at 07:57:24. The project copy's version token equals the hash.*

*Scripts:*
- *`wcore.py` (batch W) and `tcore.py` (batch T), transcribed from the project and used unchanged. `xbringup.py` and X0c reproduce W's and T's numbers from them to 10⁻²² and better.*
- *`xcore.py`: the heterodyne closed-form slope, semi-classical (SC) versions of both slopes and of I₀, thresholds by Illinois in ln n̄, the n̄ = 0 record function f and r_lo(ε), and the registered c₁ formulas.*
- *`xbringup.py`: one comparison at an unscored point (r = 1, n̄ = 0.3), run before scoring: the heterodyne closed form matched `tcore`'s numerical slope to 3×10⁻³⁹.*
- *`xscore.py`: X0a–X0d and X1–X5, five sections run in parallel from 08:04:14 UTC (each under 3 s). Each ran once, without error.*
- *`indep_x.py`: imports nothing from batches W or X. It uses `tcore.py`'s numerical Richardson slopes from the explicit covariance and its bisection thresholds for X1–X3 (r = 7) and the onset (X5), and a separately written pure-loss f with `findroot` for r_lo. It ran once per section without error.*
- *`xdiag.py`: unregistered diagnostics D1–D4, written after X1–X5 were scored.*
- *`x_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **T's c₁ is now a closed form in ε (X1 held).** In the code's sign convention (n̄_q0 = ρ_c(N + ½) − ½ − c₁/N), with k = 2^(−ε/2), t = 1 + k and K_I = 1 + t² − (3 + 2k)/k²:
   - c₁,SC = −1/(4t) = −(1 − ρ_c)/4;
   - c₁,Q = −1/(4t) − t/24 + k K_I/(48t²);
   - c₁,het = −1/(4t) + (1 − k)t/(24k) + k K_I/(48t²).

   At ε = 3 bits (a fresh ε, k = 0.354) the measured c₁∞ is −0.348941745107; the formula gives the same to 2×10⁻¹³. As ε → 0: c₁,Q → −5/24, c₁,SC → −1/8, the curvature part → −1/12.
2. **A heterodyne record of F has an exact closed-form slope (X0a, X2 held).** 2 ln 2 · slope_het = [k/(a + 1)]{Z₁G(ν₁) + Z₂G(ν₂) − ηD²G(b) − s²G(c)}, with W's normal-mode data. It matches T's numerical slope to 10⁻³⁷. Its 1/N expansion gives c₁,het = −0.189423948 at ε = 3 bits (measured −0.189423948242; formula to 10⁻¹³).
3. **κ = (1 + 2^(ε/2))²/24 exactly (X3 held).** The heterodyne shortfall at large r, κ = N²(1 − n̄_c^het/n̄_q0), is 0.375000 at ε = 2 bits (extrapolated to 4×10⁻¹³). The I₀ correction cancels in it: only the two entropy-curvature terms remain. At ε = 0.05 it is 0.16959268 (T: 0.1695927).
4. **T D1's a/(a + 1) is an identity (X0b).** Semi-classically both slopes are the same classical quadratic form, η[(ac − 1)²/(cΔ) − D²/b] with Δ = k(ac − 1) + 1, times 1/a (held) or 1/(a + 1) (heterodyne).
5. **The I-model record window opens at M's r_lo (X0d, X4, X5 held).** At n̄ = 0 the heterodyne slope reduces to a pure-loss function f. Its root is r_lo = 0.355813182394 at ε = 0.05 (M's H-model value to 6×10⁻¹²: the two models coincide at n̄ = 0) and 0.577066325 at ε = 1 bit (X4; hand estimate 0.577). Below r_lo no record of F helps at any n̄ tested. Above it, n̄_c^het switches on as δ/ln(1/δ): local exponent 1.053 between δ = 10⁻⁴ and 10⁻⁵ (X5).

**Scorecard:** 5 registered lines: 5 held (X1–X5), 0 snapped, 0 killed. All four derivable checks pass.

**No snaps or kills. What the holds test.**
- X1–X3 test one derivation, which I had already matched against T's D3 table at five ε before registering (the file says so). Their content is the fresh ε (3 and 2 bits), where k is far from 1 and the I₀-curvature term K_I is large (−26.8 at ε = 3). The registered hand values were within 3×10⁻⁷ of the exact formula; the extrapolated measurements agree with the formula to 2×10⁻¹³.
- X4 tested my hand arithmetic on the n̄ = 0 function: 0.577066 against a band of [0.570, 0.584] around 0.577.
- **X5 was the risky line.** The sign of ∂f/∂k at r_lo was a hand estimate of two terms of size ~5 that nearly cancel. Had it gone the other way, the record window would have bent below r_lo. It did not: at r = r_lo(1 − 10⁻⁴) the heterodyne slope is positive at all 45 grid points from n̄ = 10⁻¹² to 0.05, and the onset is the log-corrected linear one I derived.
- Throwing bias: no line leaned toward the fragment or the record. Three batches in a row now hold everywhere (V, W, X), but most of these lines tested derivations rather than intuitions, so this is not evidence that the bias is gone.

**A correction to T's prose.** T §25.1 and §25.4 write n̄_q0 = ρ_c(N + ½) − ½ **+** c₁/N. `tscore.py` defines c₁ = N(N·gap − ½(1 − ρ_c)) with gap = ρ_c − n̄/N, which gives n̄_q0 = ρ_c(N + ½) − ½ **−** c₁/N. T's tables and numbers are right; only the sign in its formula text is wrong. With the minus sign, the held key's threshold sits above the heterodyne's by (c₁,het − c₁,Q)/N = 0.084/N at ε = 0.05, as T and S say. This addendum uses the code's convention throughout.

---

## 29.1 Derivation and checks

**Heterodyne closed form.** A heterodyne record m of F is a classical record with noise variance a + 1 per quadrature. To first order in x, conditioning on m lowers each symplectic eigenvalue of a block by z_j²/(a + 1), whether F's coupling to that normal mode is active or passive. So I(A:m) = Σ_j z_j² G(ν_j)/(2 ln 2 (a + 1)), and δ_het − I₀ = I(QS′:m) − I(S′:m) − I(Q:m) gives the formula in Results 2.

**The classical form.** With G → 2/ν both of W's weak-coupling factors become 2/(νa) (held) or 2/(ν(a + 1)) (record). The bracket collapses: cD − s² = 1 − ac, and

  Z₁/ν₁ + Z₂/ν₂ − ηD²/b − s²/c = η[(ac − 1)²/(cΔ) − D²/b],  Δ = cb − ηs² = k(ac − 1) + 1.

The SC threshold is the zero of (ac − 1)² b − cΔD². Dropping the 1's gives a b = k D², which is S's ρ = (1 − η)/(2 − η).

**1/N expansion.** In Wigner units λ = 1/(2N′), ρ = n̄′/N′, the exact covariance departs from the scale-free one only through s² = c² − 1 and Δ = kac + η. The entropies add G = 2/ν + 2/(3ν³) and g = log₂(eν/2) − 1/(6ν² ln 2). At the classical point (ρ = k/t, β = 1/t) the normal modes are μ₁,₂ = k(w ± 1)/(2t), w = √(5 + 4k), with Z̃₁,₂ = k[(7 + 5k)/w ± (k + 3)]/(2t²). The curvature sums collapse because ξ₁² − ξ₁ + 1 = ξ₂² + ξ₂ + 1 = 2 + k, ξ₁ξ₂ = t:
- held F: tρ − k = λ²(1/k + t/3);
- heterodyne: tρ − k = λ²(1/k − ηt/(3k));
- I₀ = ε: ln β − ln(kρ) = ε ln 2 + λ²[η/(kρ) + K_I/6] (quantum; no K_I term in SC).

The linearised pair has determinant 2t, which gives δρ = λ²[B/2 − kA/(2t²)] and the formulas above. κ = (c₁,het − c₁,Q)/ρ_c = t/(24kρ_c) = t²/(24k²).

| Check | What | Result |
|---|---|---|
| X0a | `slope_het` closed form vs `tcore.slope("het")`, three points | **Pass.** 4.9×10⁻³⁹, 2.0×10⁻³⁷, 2.1×10⁻⁴⁰ relative (r = 0.5, 3, 8) |
| X0b | SC: slope_het/slope_q − a/(a + 1); normal-mode form vs classical reduction; vs `tcore` SC | **Pass.** ≤ 10⁻⁸¹; ≤ 3×10⁻⁷⁵; 3×10⁻³⁷ and 2×10⁻³⁷ |
| X0c | reproduce T; formulas vs T's measured values | **Pass.** n̄_q0(8) to 2×10⁻²²; c₁,Q(8) = −0.2097898729; κ(6) = 0.1695927159. Formulas at ε = 0.05: −0.2097899201, −0.1260830154, −0.1257282663, κ = 0.1695926795; at ε = 1: −0.2424174785, −0.1464466094, κ = 0.2428511302 (T D3: −0.24242, −0.14645, 0.24285) |
| X0d | r_lo from f vs M; f vs `slope_het` at n̄ = 10⁻³⁰ | **Pass.** 0.355813182394 (6.2×10⁻¹² from M's 0.3558131824); slopes agree to all 12 printed digits at r = 0.3, 0.5, 1 |

## 29.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| X1 | c₁,Q∞(ε = 3) = −0.348942 ± 2×10⁻⁵ | **Holds.** −0.348941745107 (r = 7, 8); 2.6×10⁻⁷ from the hand value, 1.8×10⁻¹³ from the formula |
| X2 | c₁,het∞(ε = 3) = −0.189424 ± 2×10⁻⁵ | **Holds.** −0.189423948242; 5.2×10⁻⁸ from the hand value, 1.3×10⁻¹³ from the formula |
| X3 | κ∞(ε = 2) = 0.375 ± 10⁻⁴ | **Holds.** 0.375 − 3.7×10⁻¹³ (κ(N) = 0.3750046, 0.3750006, 0.3750001 at r = 6, 7, 8) |
| X4 | r_lo(ε = 1) ∈ [0.570, 0.584] | **Holds.** 0.577066325 (r_min(1) = 0.3184) |
| X5 | no help at r_lo(1 − 10⁻⁴); p ∈ [1.0, 1.2] | **Holds.** Slope positive at all 45 grid points (min 1.04×10⁻⁶); p = 1.0532 (1.0622 between 10⁻³ and 10⁻⁴) |

Large-r thresholds (closed form, quantum model; the slope at every root is below 10⁻⁷⁵):

| ε | r | n̄_q0 | c₁,Q(N) | n̄_c^het | c₁,het(N) |
|---|---|---|---|---|---|
| 3 | 6 | 10627.54555586694 | −0.348937457 | 10627.54555194650 | −0.189421620 |
| 3 | 7 | 78530.72476917395 | −0.348941165 | 78530.72476864338 | −0.189423633 |
| 3 | 8 | 580271.1253283459 | −0.348941667 | 580271.1253282741 | −0.189423906 |
| 2 | 6 | 13562.39929251192 | −0.288190903 | 13562.39928943982 | −0.163192439 |
| 2 | 7 | 100216.5236814259 | −0.288193965 | 100216.5236810102 | −0.163194173 |
| 2 | 8 | 740508.7100424618 | −0.288194380 | 740508.7100424056 | −0.163194408 |

At ε = 2 the exact values are rational: c₁,Q = −83/288, c₁,het = −47/288, κ = 3/8.

Onset of the record above r_lo (ε = 0.05):

| δ = r/r_lo − 1 | n̄_c^het | n̄_c/δ | n̄_c ln(1/n̄_c)/δ |
|---|---|---|---|
| 10⁻³ | 2.5059×10⁻⁵ | 0.02506 | 0.2655 |
| 10⁻⁴ | 2.1717×10⁻⁶ | 0.02172 | 0.2832 |
| 10⁻⁵ | 1.9214×10⁻⁷ | 0.01921 | 0.2971 |

**Independent route.** `tcore`'s numerical slopes give, at r = 7, n̄_q0 and n̄_c^het equal to `xcore`'s to all 28 printed digits at ε = 3 and 2. They give c₁,Q(7) = −0.348941164794, c₁,het(7) = −0.189423633218, κ(7) = 0.375000623645 (ε = 2), the same digits. The separately written pure-loss f gives r_lo = 0.355813182393766 (ε = 0.05) and 0.577066324998763 (ε = 1). `tcore`'s heterodyne slope is positive at n̄ = 10⁻¹² … 10⁻² at r_lo(1 − 10⁻⁴), and its bisection gives n̄_c^het equal to all 15 printed digits at δ = 10⁻⁴ and 10⁻⁵. These are checks by the same author, not a blind audit.

## 29.3 Diagnostics (not registered)

**D1. Across ε.** c₁,Q, c₁,SC, curvature part, c₁,het, κ:
- ε = 10⁻⁸: −0.2083333, −0.1250000, −0.0833333, −0.1250000, 0.1666667 (the limits −5/24, −1/8, −1/12, −1/8, 1/6);
- ε = 0.01: −0.208623, −0.125217, −0.083406, −0.125145, 0.167246 (T D3 at r = 7: −0.20862, −0.12522, −0.08341, κ 0.16725);
- ε = 0.5: −0.224046, −0.135803, −0.088243, −0.132829, 0.199693 (T D3: −0.22405, −0.13580, −0.08824);
- ε = 5: −0.540533, −0.212445, −0.328088, −0.263164, 1.846405.

The curvature part grows with ε and overtakes the semi-classical part between ε = 3 and 5 bits. At ε → 0 the heterodyne's c₁ equals the semi-classical one exactly; at ε = 5 it is 24% larger in magnitude.

**D2. The onset's form.** The quantity n̄_c ln(1/n̄_c)/δ creeps up: 0.265, 0.283, 0.297, 0.308, 0.317, 0.325 at δ = 10⁻³ … 10⁻⁸. A two-parameter form n̄_c ≈ Aδ/(ln(1/n̄_c) + B) with A ≈ 0.403, B ≈ 5.5 fits δ = 10⁻³, 10⁻⁵ and 10⁻⁸ to 0.2%. This is a fit, not derived.

**D3. The record's share of the bound across r** (ε = 0.05). n̄_c^het/n̄_q0 = 0.0087 (r = 0.36), 0.117 (0.4), 0.390 (0.5), 0.928 (1), 0.99902 (2), 0.999983 (3). The r = 0.5, 1 and 3 values are S's 0.39, 0.93 and 0.999983, and n̄_c^het(0.5) = 0.033749 is L3/P's 0.0337/0.0335.

**D4. The next order is a clean c₂/N.** N(c₁(N) − c₁,Q∞) = 0.104895 (ε = 0.05), 0.121209 (1) and 0.174471 (3), the same at r = 7 and 8 to 4×10⁻⁷. Not derived.

## 29.4 Reading

**The large-r end of the bound is now closed in elementary functions.** To second order,

  n̄_q0 = ρ_c(N + ½) − ½ + [1/(4t) + t/24 − kK_I/(48t²)]/N + O(N⁻²),  k = 2^(−ε/2), t = 1 + k.

Each term has a source. The first is classical in Wigner occupations. The 1/(4t) is the classical covariance's two vacuum defects (the correlation s² = c² − 1 and the determinant's +η). The t/24 is the entropy curvature in the slope. The K_I term is the curvature in the empty threshold I₀ = ε.

**What separates holding F from recording it, at large r.** The heterodyne's coefficient differs from the held key's only through the slope's curvature term: +t/24 for holding F against −ηt/(24k) for the record. Their difference, t/(24k), is the whole of κ. In photons the held key's threshold sits t/(24kN) above the record's. It is 1/(12N) at weak ε and grows as 2^(ε/2)/24 per 1/N at large ε. This is T's "the remaining lead is the entropy curvature", now with its size.

**The record window is a pure-loss fact.** In both the H and I models the lower edge r_lo is set at n̄ = 0, where the models coincide. It is where the heterodyne's weak-coupling sum over the lost light's normal mode, (1 + kN)G(ν₁), balances the S′ and Q terms. Near r_min no record of F helps at any temperature; only holding F does, and only while F is colder than the lost light (W). Above r_lo the record's threshold rises as δ/ln(1/δ). The log comes from mode 2 of (Q, S′), which is nearly pure: its occupation enters I₀ as n̄ ln(1/n̄) and pulls the empty threshold.

**What this changes.**
- **T §25.1/§25.4, the formula text:** the sign of c₁/N is corrected (above). T's numbers stand.
- **T §25.5.1 (c₁ in closed form) and §25.5.2 (prove D1):** done.
- **T D3 ("c₁,Q → about −0.208, c₁,SC → about −0.125, curvature → about −0.083 as ε → 0"):** exactly −5/24, −1/8 and −1/12.
- **S D3 / T4 (the heterodyne's 0.170/N²):** κ = (1 + 2^(ε/2))²/24, which is 0.16959 at ε = 0.05.
- **L/M (the r-window):** the I model's lower edge equals M's r_lo, by the n̄ = 0 identity. In the I model the window has no upper edge, since n̄_c^het/n̄_q0 → 1.
- **Release 1.1:** no change. Result 5's "at strong signals a heterodyne record of F matches the key" now has an exact large-r gap, but X is outside the release scope.

These are analytic results checked numerically. The heterodyne slope is a first-order perturbative identity, confirmed to 10⁻³⁷ against an independent numerical slope. The c₁ formulas come from a hand expansion to second order, confirmed to 10⁻¹³ at two fresh ε and to T's printed digits at five others. The onset's log form is derived only at leading order (D2's constants are a fit).

## 29.5 Next throws

1. **c₂ in closed form** (D4: 0.1049, 0.1212, 0.1745 at ε = 0.05, 1, 3): one more order of the same expansion, with the ν⁻⁴ entropy term (−1/(20 ln 2)) entering. Register the formula first.
2. **W's k ln²(1/k) coefficient** (−6.1, −8.9, −25.1): still open.
3. **The onset constants** A ≈ 0.403, B ≈ 5.5 of D2, from a second-order expansion of f in n̄ near r_lo.
4. **Two-mode keys (y > 0) with the weak-coupling structure:** a closed form for the Bell/EPR-heterodyne slope, aiming at V's κ√y ≈ 0.077 and U's 7.9 y.
5. Carried over: queue items 2–9.
