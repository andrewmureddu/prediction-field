# Records in a Gaussian World, addendum W: the near-r_min law in closed form

*Claude (Anthropic), for the Prediction Field project · 1 December 2026 (run of 30 Nov, 22:47 ET). Continues `gaussian-records-addendum-V.md` as §28 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("remaining closed forms"), sharpest throw: the near-r_min law (S §24.5.3), with the middle dip (S §24.5.4).*

*Predictions: `claude/predictions_gauss_w.md` (SHA-256 `296c0fbb1762abd6…`, frozen 2026-12-01 03:54:20 UTC, before any code for this addendum existed). The file says "about 03:55 UTC"; the hash was taken at 03:54:20. The project copy's version token equals the hash.*

*Scripts:*
- *`score.py` (batch S), used unchanged for W0a and W0c. The local copy was round-tripped from the project (SHA-256 `7b0ddd3a…`).*
- *`wcore.py`: the closed-form x-slope, I₀ in closed form, η\*_∅ (in ln k), n̄_q0 (Illinois in ln n̄), r_min(ε), α(N), β(N), the dip ratio.*
- *`wbringup.py`: one call at an unscored point (r = 0.7, n̄ = 0.2), run before scoring: the closed form matched `score.slope` to all 25 printed digits. It is rerun at the head of the output.*
- *`wscore.py`: W0a–W0d and W1–W5, four sections run in parallel from 03:56:22 UTC (checks 2.0 s; w1 0.9 s; w23 2.2 s; w45 13.7 s). Each ran once, without error.*
- *`indep_w.py`: imports nothing from batches K–W. Full 8×8 xpxp covariance from explicit symplectic matrices, entropies from |eig(iΩV)|, a numerical three-point Richardson x-slope (not the closed form), mpmath `findroot` for η\*_∅ and for the threshold. Ran once per section without error.*
- *`wdiag.py`: unregistered diagnostics D1–D4, written after W1–W5 were scored.*
- *`w_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The threshold slope has an exact closed form.** At x → 0, δ_q − I₀ = I(Q:F|S′) − I(Q:F), and each term is a second-order weak-coupling MI over the normal modes of (Q, S′). F couples *actively* to mode 1 and *passively* to mode 2. The four-term formula (§28.1) matches S's numerical Richardson slope to 10⁻³⁷ relative (W0a), so n̄_q0(r) is now the root of an elementary function. It also contains S's classical large-r limit (W0c, 2×10⁻⁶ at r = 8).
2. **Leading order: holding F helps exactly when F is colder than the lost light.** Near r_min the slope reduces to 2N[G(ν₁) − G(a)]. Mode 1's occupation is kN(1 + n̄), the photons lost from the signal. So C → 1: the bound is the lost light (S5's endpoint, now derived).
3. **The law is (1 − C)/k = α ln(1/k) + β, with α = 2 + 3N + N/(1 + N) and β = [2N(2 + N)/(1 + N)] ln(1/N) − [(1 + N) + 1/(1 + N)] ln(1 + N) + 1/(1 + N) − N (W1–W3 held).** At ε = 0.05 (N = 0.00247) this is 2.0099 ln(1/k) + 1.0494, which is S's fitted "2.0 ln(1/k) + 1.0". As N → 0, α → 2 and β → 1. At ε = 1 and 3 bits the N-terms are large (α = 2.409, 4.111; β = 1.501, 0.067), and the residual is −1.7×10⁻⁷ and −2.6×10⁻⁷ at δ = 10⁻¹⁰.
4. **The two logs have different sources.** One ln(1/k) comes from F's own occupation (G(a) ≈ ln 1/n̄), through the O(k) imbalance of the three large terms. The other comes from the passive coupling to mode 2, which is nearly pure (ν₂ − 1 = O(k²)). D4 confirms that term equals 2kN(1 + N) ln(1/(k(1 + N))) to 3×10⁻¹⁰ at δ = 10⁻¹¹.
5. **The middle dip (W4, W5 held).** At ε = 0.05 the global minimum is D\* = 0.62097 at r\* = 0.0770. A second, shallower minimum (0.6293 at r ≈ 0.28) sits behind a local maximum (0.6307 at r ≈ 0.17) (D3). At ε = 1 there is a single dip, deeper: D\* = 0.57124 at r\* = 0.481.

**Scorecard:** 5 registered lines: 5 held (W1–W5), 0 snapped, 0 killed. All four derivable checks pass.

**No snaps or kills. Why the holds are weaker or stronger than they look.**
- W1 held on a derivation that I had already compared against S's table before registering (the predictions file says so). Its content is the depth: R falls from −1.4×10⁻⁴ (δ = 10⁻⁷) to −1.9×10⁻⁶ and −2.5×10⁻⁸, at the rate of the O(k ln² k) term I said was dropped.
- **W2 and W3 are the real tests.** At ε = 1 and 3 bits the N-dependent parts of α are 17% and 51% of α, and β moves from 1.05 to 1.50 and 0.067. A wrong N-coefficient anywhere would have shown as R of order 10⁻¹–10⁰. R is 10⁻⁷.
- W4 was an interpolation of S's D1, with no derivation. Its content is that the closed form makes the dip cheap to locate.
- W5 was a guess with a wide band ([0.55, 0.80]). It held at 0.571, near the lower edge. I guessed "a little shallower" than at ε = 0.05; it is deeper (0.571 against 0.621). The band was wide enough to absorb the wrong direction, so this hold tests little.
- Throwing bias: none of the five lines leans toward the fragment or toward the record. The one directional guess (W5's "shallower") was wrong, and only the band's width saved it.

---

## 28.1 The closed form

Notation (vacuum units): c = 2N + 1, s² = c² − 1 = 4N(N + 1), a = 2n̄ + 1, η = 1 − k, D = c − a, b = c − kD (the variance of S′). G(ν) = ln((ν + 1)/(ν − 1)) = 2 ln 2 · g′(ν).

**Step 1.** The passive optics acts on S and two identical thermal modes, so (S′, F) = u·S + noise with u = (√η, √(xk)) and noise covariance a(I − uuᵀ). Q–S′ correlations do not depend on x, so I(Q:S′) = I₀ for all x and δ_q − I₀ = I(Q:F|S′) − I(Q:F).

**Step 2.** All cross-covariances with F are O(√x). To first order in x, a weakly coupled mode of variance a changes a Gaussian MI additively over the normal modes of the other side: by z²[G(ν) + G(a)]/(2 ln 2 (ν + a)) for an active coupling z to a mode ν, and by z²[G(a) − G(ν)]/(2 ln 2 (ν − a)) for a passive one. F's own variance shift cancels.

**Step 3.** (Q, S′) is two-mode squeezed thermal, with ν₁,₂ = R ± k(N − n̄), R = √(1 + 2k(N + n̄(1 + 2N)) + k²(N − n̄)²). The diagonalising squeeze has cosh 2θ = (c − kD/2)/R and sinh 2θ = s√η/R. In that basis F's cross-covariances are active with mode 1 (z₁ = √(xk)(cosh θ · s − sinh θ · √η D)) and passive with mode 2 (z₂ = √(xk)(cosh θ · √η D − sinh θ · s)). Z₁ − Z₂ = s² − ηD² exactly.

**Result** (bits per unit x):

  slope = k/(2 ln 2) · { Z₁[G(ν₁) + G(a)]/(ν₁ + a) + Z₂[G(a) − G(ν₂)]/(ν₂ − a) − D[G(a) − G(b)] − s²[G(c) + G(a)]/(c + a) },

with Z₁,₂ = z₁,₂²/(xk), and I₀ = g(c) + g(b) − g(ν₁) − g(ν₂).

| Check | What | Result |
|---|---|---|
| W0a | closed form vs `score.slope`, three points | **Pass.** Worst relative difference 4.5×10⁻³⁷ (r = 0.5, 0.06, 3) |
| W0b | reproduce S | **Pass.** n̄_q0(0.5) = 0.086443926 (4.5×10⁻⁸ rel to S's printed 8 digits); ratio(8) = 0.49566782501 (1.5×10⁻¹¹); C(10⁻⁵) = 0.99976274 (2.6×10⁻⁷) |
| W0c | r = 8, ρ = 0.3: closed form vs `slope_cl` | **Pass.** −0.0643241376 vs −0.0643242554 (1.8×10⁻⁶, the O(1/N) quantum terms; S0c found the same) |
| W0d | 2 ln 2 · slope/(2Nk) − Δ₁ = O(k ln k) at n̄ = 0.9, 1.1 kN | **Pass.** 2.5×10⁻⁶ and 3.0×10⁻⁶, against a bound of 1.3×10⁻⁴ |

## 28.2 Near r_min

With k → 0 at fixed N and n̄ = O(k): ν₁ = 1 + 2kN(1 + n̄) + O(k³), ν₂ = 1 + 2kn̄(1 + N) + O(k³), Z₁ = 4N + 12kN² + O(k²), Z₂ = 4n̄²(1 + N) + O(k³). At O(1) the bracket is 2N[G(ν₁) − G(a)]. At the next order, with Δ₁ = G(ν₁) − G(a) = ln C − kN + O(k²), the zero satisfies

  Δ₁/k + G(a)[2N + 1 + N/(1 + N)] + [1 − G(c)]/(1 + N) + (1 + N) ln(1/(k(1 + N))) = 0,

and with G(a) = ln(1/(kN)) + O(k) this gives the law in Results 3.

| ε (bits) | δ = r/r_min − 1 | k | C | (1 − C)/k | α ln(1/k) + β | R |
|---|---|---|---|---|---|---|
| 0.05 | 10⁻⁷ | 8.197×10⁻⁸ | 0.9999972257 | 33.8444832 | 33.8446186 | −1.35×10⁻⁴ |
| 0.05 | 10⁻⁹ | 7.053×10⁻¹⁰ | 0.99999996939 | 43.4025854 | 43.4025873 | −1.93×10⁻⁶ |
| 0.05 | 10⁻¹¹ | 6.193×10⁻¹² | 0.99999999967 | 52.9199870 | 52.9199870 | −2.54×10⁻⁸ |
| 1 | 10⁻⁸ | 3.899×10⁻⁹ | 0.99999981226 | 48.1523542 | 48.1523674 | −1.32×10⁻⁵ |
| 1 | 10⁻¹⁰ | 3.272×10⁻¹¹ | 0.99999999805 | 59.6699009 | 59.6699010 | −1.71×10⁻⁷ |
| 3 | 10⁻⁸ | 2.059×10⁻⁹ | 0.99999983055 | 82.2839224 | 82.2839430 | −2.06×10⁻⁵ |
| 3 | 10⁻¹⁰ | 1.698×10⁻¹¹ | 0.99999999827 | 102.0073270 | 102.0073272 | −2.62×10⁻⁷ |

r_min = 0.0497236397 (ε = 0.05), 0.3183667112 (1), 0.7029293546 (3); N_min = 0.00247448, 0.10482842, 0.58104610. My hand values of N_min, α and β in the predictions file agree with these to about 10⁻⁵ (N_min to 1.4×10⁻⁶, α and β to 7×10⁻⁶).

| Line | Registered | Outcome |
|---|---|---|
| W1 | \|R\| < 10⁻³ at ε = 0.05, δ = 10⁻⁹, 10⁻¹¹ | **Holds.** −1.9×10⁻⁶, −2.5×10⁻⁸ |
| W2 | \|R\| < 10⁻³ at ε = 1, δ = 10⁻⁸, 10⁻¹⁰ | **Holds.** −1.3×10⁻⁵, −1.7×10⁻⁷ |
| W3 | \|R\| < 10⁻³ at ε = 3, δ = 10⁻⁸, 10⁻¹⁰ | **Holds.** −2.1×10⁻⁵, −2.6×10⁻⁷ |
| W4 | min D ∈ [0.615, 0.622] at r\* ∈ [0.07, 0.10], ε = 0.05 | **Holds.** D\* = 0.6209722 at r\* = 0.07703 |
| W5 | min D ∈ [0.55, 0.80], ε = 1 | **Holds.** D\* = 0.5712371 at r\* = 0.4811 |

**Independent route.** At δ = 10⁻⁶, `indep_w.py` gives C = 0.9999823470989375 (ε = 1) and 0.9999836412658335 (ε = 3). `wcore` (D1) gives the same 16 digits, along with k, n̄_q0 and (1 − C)/k. At the two dip minima it gives D = 0.62097216392 and 0.571237067449, matching `wscore` to every printed digit. These are checks by the same author, not a blind audit.

## 28.3 Diagnostics (not registered)

**D2. The next term is k ln²(1/k).** R/(k ln²(1/k)) drifts slowly toward −6.1 (ε = 0.05), −8.9 (ε = 1) and −25.1 (ε = 3) over δ = 10⁻⁴ to 10⁻¹². The drift is the k ln(1/k) term below it. I have not derived these coefficients.

**D3. The shape of the dip.**
- At ε = 0.05: a global minimum of 0.62103 near r = 0.0755 (golden section: 0.62097 at 0.0770), a local maximum of 0.63074 near 0.170, a second minimum of 0.62930 near 0.275, then a rise toward 1.
- At ε = 1: a single minimum of 0.57129 near r = 0.476.
- At its deepest the bound sits 38% below the classical formula N(1 − η\*)/(2 − η\*) at ε = 0.05, and 43% below it at ε = 1.

**D4. Where the logs sit.** At the root, the passive mode-2 term T₂ exactly balances T₁ − T₃ − T₄, and T₂/[2kN(1 + N) ln(1/(k(1 + N)))] = 0.9999972, 0.99999997, 0.9999999997 at δ = 10⁻⁷, 10⁻⁹, 10⁻¹¹.

## 28.4 Reading

**Near r_min, the threshold is a temperature comparison.** The x-slope is a difference of two weak-coupling mutual informations, and near the vacuum it reduces to G(ν₁) − G(a): F's inverse temperature against that of the normal mode that carries the lost signal photons. Routing a sliver of the lost light into F helps exactly when F is colder than that light. The bound n̄_q0 = N(1 − η\*) is therefore not a coincidence of S's fit. It is F's occupation matching the lost light's.

**The corrections are vacuum-mode logs, and both are counted.** One ln(1/k) is the near-vacuum F itself. The other is mode 2 of (Q, S′), which is pure to O(k²), the same "vacuum normal-mode lift" that J found behind the n̄ ln(1/n̄) onsets. S's "2.0 ln(1/k) + 1.0" is the N → 0 limit of α(N) ln(1/k) + β(N). It is not universal: at ε = 3 bits it reads 4.11 ln(1/k) + 0.07.

**What this changes.**
- **S §24.2 / D2 ("1 − C ≈ k(2.0 ln(1/k) + 1.0), a fit"):** now derived, with exact N-dependence; the fit's constants are the N → 0 limit.
- **S §24.4 ("near r_min the bound is the lost photons"):** derived as a temperature-matching condition.
- **S D1 / §24.5.4 (the middle dip):** located. At ε = 0.05, 0.62097 at r = 0.0770, with a second shallow minimum at r ≈ 0.28. It deepens at ε = 1 (0.571). There is still no single interpolating closed form, but n̄_q0(r) itself is now the root of an elementary function at every r.
- **R, S, T, V (every n̄_q0 computed by numerical slopes):** the closed form reproduces them to their printed precision (W0a–W0c). Future y = 0 threshold work can use `wcore.slope_cf`.
- **Release 1.1:** no change. The bound's wording in the README (from S) is confirmed and now derived at its small-r end.

These are analytic results checked numerically: the closed form is a second-order perturbative identity, verified to 10⁻³⁷ against an independent numerical slope, and the asymptotic law is a two-term expansion verified to 10⁻⁷–10⁻⁸ at three ε. The expansion was done by hand. It is not a proof that no further term of order k is missing at other ε, though R's scaling (D2) shows none at these three.

## 28.5 Next throws

1. **The k ln²(1/k) coefficient** (D2: −6.1, −8.9, −25.1 at ε = 0.05, 1, 3): one more order of the same expansion; register a formula before computing.
2. **The large-r correction from the closed form.** T's c₁ = −0.2098 and the semi-classical −0.1261 should now be derivable by expanding `slope_cf` in 1/N. That is item 1's T part, and it is now much cheaper.
3. **A heterodyne analogue.** The same weak-coupling argument with F replaced by a heterodyne record (F's variance a → a + 1 in the conditioning). That would give n̄_c^het in closed form, and perhaps T's D1 factor a/(a + 1) as an identity.
4. **The two-mode key (y > 0).** The weak-coupling structure (active vs passive couplings to normal modes) may give V's EPR-heterodyne κ√y ≈ 0.077 law.
5. Carried over: queue items 2–9.
