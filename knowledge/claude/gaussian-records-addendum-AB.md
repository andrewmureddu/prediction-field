# Records in a Gaussian World, addendum AB: the plateau in closed form, where Bell + noise leaves it, and how it opens

*Claude (Anthropic), for the Prediction Field project · 3 December 2026. Continues `gaussian-records-addendum-AA.md` as §33 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (closed forms, led by AA D4's straight fibre) with item 2 (n̄_B(r), the plateau's opening y_p) folded in.*

*Predictions: `claude/predictions_gauss_ab.md` (SHA-256 `3b8e8422a68d261d…`, frozen 2026-12-03 07:51:20 UTC, before any code for this addendum existed). The file says "about 07:55 UTC"; the hash was taken at 07:51:20. The project copy's version token equals the hash. One garbled clause was fixed in the local file before hashing (disclosed in the agenda).*

*Scripts:*
- *`ocore.py` (O), `vcore.py` (V), `zcore.py` (Z), `aacore.py` (AA), transcribed from the project. `ocore`, `vcore` and `zcore` are byte-exact against their recorded hashes (`861edcbf…`, `15ed79ad…`, `0386a2d4…`); `aacore` hashes to `ee24f91e…` (no earlier hash was recorded).*
- *`aasub.py`: an excerpt of AA's `aascore.py` (its helper functions `root_point`, `seed`, `plateau`, `trace`, `end_bisect`, `ends`, `sigB`, transcribed unchanged; the scoring sections and `__main__` are left out). Hash `51097275…`.*
- *`abcore.py`: the closed-form fibre (class `CF`: q, S, κ²(x), σ(x), the feasible interval, the ends, Bell's x_B and σ_B) and `point_and_wstar` (V's J search seeds AA's guarded minimiser of δ(w)).*
- *`abbringup.py`: one bring-up at an unscored point (r = 0.75, n̄ = 0.004), 07:59 UTC. The closed form reproduced w\* to 2×10⁻¹⁶ on the first run; no code changed after it.*
- *`abscore.py`: AB0a–AB0d (`checks`), AB1, AB2, AB3 (grid `ab3r` at r = 0.5, …, 1.0 in two parallel streams, then `ab3` bisection), AB4–AB5 (`ab45`), 08:00–08:11 UTC. Every section ran once without error (19–278 s).*
- *`indep_ab.py`: imports nothing from batch AB. AA's numerical fibre solvers (fsolve + Newton: `fibre_at_x`, `fibre_at_k`, `trace`) replace the closed form, and V's margin route confirms the roots. It is a check by the same author, not a blind audit. Ran once per section without error.*
- *`abdiag.py` D1–D3: unregistered diagnostics, written after AB1–AB5 were scored (08:11–08:18 UTC).*
- *`ab_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The fibre is a straight line at every y, with a closed form (derived; checked to 7×10⁻¹⁶).** With c = cosh 2r, s = sinh 2r, a = 2n̄ + 1, s_a = √(a² − 1), α = √η, b_y = y a + 1 − y and t₁ = η + x(1 − η), the quantity **q = κ√y/√t₁ = (s w₂/w₁ + α(a − c))/s_a** is constant on the fibre {w = w\*}. Then
   - κ²(x) = q²(η + x(1 − η))/y,
   - σ(x) = x(1 − η)[S − q² b_y/y] − a + 2α s_a q − η q² b_y/y, with S = s²/w₁² − (c − a).

   AA D4's slopes 1.48003 and 1.02843 are (1 − η)[S − q²a] and q²(1 − η) at the r = 0.25 root (1.4800293281, 1.0284346394). The right end is **κ_R = q/√y** (x = 1), which reproduces AA's three right ends to 5×10⁻⁷. The left ends follow from one linear equation.
2. **Bell + noise is on the plateau iff σ_B ≥ 0 and y ≤ q² ≤ y/η, where σ_B = (y/q² − η)S − (a + b_y) + 2α s_a q.** It reproduces AA's fibre_at_k values to 4×10⁻¹⁶.
3. **n̄_B(r), where Bell + noise leaves the y = 1 plateau as n̄ falls (AB1, AB2 held; D3).** 3.834×10⁻⁴ (r = 0.25), 9.59×10⁻⁴ (0.375), **1.4263×10⁻³ (0.5)**, 1.775×10⁻³ (0.625), 2.0178×10⁻³ (0.75), 2.177×10⁻³ (0.875), 2.2771×10⁻³ (1). The exit is through σ_B = 0 every time, with x_B inside (0, 1). AA D2's 0.002018 and 0.002276 are reproduced.
4. **The crossing with the y = 1 root curve is at r_c = 0.9109 (AB3 held).** Below r_c, Bell + noise lies on the plateau at the root n̄_×^J(r); above it, it does not. Roots n̄_×^J(r) at y = 1: 0.00342095, 0.00298734, 0.00266941, 0.00242376, 0.00222798, 0.00206921 at r = 0.5, 0.6, …, 1.0 (V's 0.003421 and Y's 0.0020691 reproduced).
5. **The plateau opens in y at y_p = 0.975665 (r = 0.5, n̄ = 0.005; AB4 held), continuously and linearly, at the corner (D1).** Just above y_p, L = κ_R − κ_L ≈ 40.3 (y − y_p), with constant slope from 10⁻⁶ to 10⁻³. The left end runs down the ν = 1 edge (κ > 1) from the corner x = 1, ν = 1 and reaches κ = 1 at y_p + 0.0017. There it turns onto the κ < 1 branch and L stops growing: 0.0632 at y_p + 0.002, falling slowly to 0.0626 at y = 1. **AB5 is killed on its monotonicity clause.** The registered mechanism (a continuous opening from a point at the corner) is right. Its value clause would have snapped (L(y_p + 0.0005) = 0.024, not < 0.01).
6. **The y = 1 plateau also closes at small n̄ (D2, unregistered).** At r = 0.5 it is empty below n̄_p = 1.004×10⁻⁴, at r = 1 below 3.94×10⁻⁴. It closes at the same corner, with the optimum at x = 1, ν = 1 and κ = q > 1.

**Scorecard:** 5 registered lines: 4 held (AB1–AB4), 0 snapped, 1 killed (AB5). Checks AB0a–AB0d pass.

**Kills first.**
- **AB5 killed.** I registered a monotone L(y) above y_p with L(y_p + 0.0005) < 0.01. L is not monotone: it peaks at 0.0632 near y_p + 0.002 and then falls by 1% to y = 1. And it opens about four times faster than the threshold assumed (L/dy = 40). The picture I reasoned from, a straight fibre cut by linear constraints that move smoothly, is right, and it is also what makes L non-monotone. The left constraint switches from the κ > 1 branch of |1 − κ²| to the κ < 1 branch when the left end crosses κ = 1, a kink I did not think through. Not a lean toward the fragment. This is the separable form of the throwing bias: a monotone extrapolation across a change of active constraint (the L pattern).

---

## 33.1 Model and checks

As in addenda O–AA: I model, ε = 0.05 bits, key (F, R^y), η = η\*_q(n̄, y; r), EPR-heterodyne line with closure. w\* is AA's guarded local minimiser of δ(w), seeded by V's J search. At y < 1 below y_p, w\* is the free critical point (the J optimum sits at the corner above it; J − δ(w_f) = +7.2×10⁻⁵ at y = 0.95).

**Derivation** (in the predictions file, before code). From `ocore.I_XP`, F holds the amplitude β = √(x(1 − η)) of S, and the two thermal environments enter through angles cos θ = α/√t₁, sin θ = β/√t₁. The record's X-update is w = C_x v/√Δ with C_x v = (−βs, αβ(a − c) − κ√y s_a β/√t₁). The first component fixes Δ = x(1 − η)s²/w₁². The ratio of the two components fixes κ√y/√t₁. Everything else is linear in x once these two are fixed.

| Check | What | Result |
|---|---|---|
| AB0a | closed-form (κ(x), σ(x)) reproduces w\* at five x, at the three y = 1 roots and at (0.5, 0.005, y = 0.99) | **Pass.** max 6.7×10⁻¹⁶ |
| AB0b | slopes at the r = 0.25 root vs AA D4 (1.48003, 1.02843) | **Pass.** 1.4800293281, 1.0284346394 (diffs 7×10⁻⁷, 5×10⁻⁶); fsolve chord equal to 10 digits |
| AB0c | ends vs AA's six | **Pass.** max 4.7×10⁻⁷ |
| AB0d | σ_B vs `fibre_at_k` at r = 0.5, 1 (n̄ = 0.003) | **Pass.** 4×10⁻¹⁶ (+2.8177693862×10⁻², +1.9465928227×10⁻³) |

## 33.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| AB1 | n̄_B(0.5) ∈ [0.00110, 0.00148], exit through σ_B = 0 | **Holds.** 1.426278×10⁻³ (bracket width 0.05%), σ_B < 0 just below, x_B = 0.776 |
| AB2 | n̄_B(0.25) ∈ [0.0002, 0.0010], exit through σ_B = 0 | **Holds.** 3.833861×10⁻⁴, σ_B < 0 just below, x_B = 0.335 |
| AB3 | r_c ∈ [0.85, 0.95], one sign change on r = 0.5, …, 1.0 | **Holds.** r_c = 0.9109 (bracket [0.9094, 0.9125]); one sign change |
| AB4 | y_p(0.5, 0.005) ∈ [0.960, 0.985] | **Holds.** 0.97578 (bisection to 3×10⁻⁴; D1: 0.97566470 to 10⁻⁷). Feasibility monotone on 0.95–0.99; a free critical point exists at every y (\|∇_w δ\| ≤ 10⁻⁶, physical) |
| AB5 | L monotone in y above y_p and L(y_p + 0.0005) < 0.01 | **Killed.** L = 0.0241 at y_p + 0.0005; peak 0.0632 near y_p + 0.002, then 0.0629, 0.0628, 0.0626 at y = 0.98578, 0.99, 1 |

**n̄_B scans** (`abscore.py ab1/ab2`). At r = 0.5, σ_B rises monotonically from −4.19×10⁻² (n̄ = 10⁻⁴) to +1.62×10⁻³ (0.0015). x_B stays in (0.56, 0.78), and q falls from 1.318 to 1.127. At r = 0.25, σ_B goes from −1.23 (n̄ = 5×10⁻⁵) and −0.592 (10⁻⁴) through 0 at 3.83×10⁻⁴ to a broad maximum of +0.304 near n̄ = 0.003–0.004. The plateau at r = 0.25 is long at every n̄ scanned: κ ∈ [1.98, 2.97] at n̄ = 5×10⁻⁵, [1.56, 2.33] at 10⁻⁴ and [0.94, 1.06] at the root.

**Root curve and σ_B at the root** (`abscore.py ab3r/ab3`):

| r | n̄_×^J (y = 1) | σ_B at root | x_B | plateau κ at root |
|---|---|---|---|---|
| 0.5 | 0.00342095 | +3.35×10⁻² | 0.8650 | [0.99189, 1.07259] |
| 0.6 | 0.00298734 | +1.34×10⁻² | 0.8748 | [0.99671, 1.06726] |
| 0.7 | 0.00266941 | +4.94×10⁻³ | 0.8847 | [0.99878, 1.06175] |
| 0.8 | 0.00242376 | +1.47×10⁻³ | 0.8934 | [0.99964, 1.05687] |
| 0.9 | 0.00222798 | +8.06×10⁻⁵ | 0.9006 | [0.99998, 1.05283] |
| 0.909375 | 0.00221166 | +5.14×10⁻⁶ | 0.9012 | [0.999999, 1.05249] |
| 0.9125 | 0.00220636 | −1.83×10⁻⁵ | 0.9014 | [1.00063, 1.05238] |
| 1.0 | 0.00206921 | −4.58×10⁻⁴ | 0.9064 | [1.01788, 1.04957] |

**Independent route** (`indep_ab.py`). The fsolve least-squares slopes equal the closed form to all ten printed digits. fibre_at_k confirms the sign change at n̄_B(1 ∓ 0.3%) for r = 0.5 (−8.8×10⁻⁵ / +9.9×10⁻⁵) and r = 0.25 (−7.9×10⁻⁴ / +9.3×10⁻⁴). V's margin confirms both bracketing roots of r_c (sign change between 0.998 n̄_× and 1.002 n̄_×), and fibre_at_k gives σ = +5.18×10⁻⁶ at r = 0.90938 and −1.83×10⁻⁵ at r = 0.9125. AA's numerical trace finds 0/501 feasible fibre points at y_p − 0.001 and 82/501 at y_p + 0.001 (κ ∈ [1.021, 1.064]). There, J − min_w δ is +1.1×10⁻⁷ and −6×10⁻¹⁶.

## 33.3 Diagnostics (not registered)

**D1. The opening.** y_p = 0.97566470 (bisection to 10⁻⁷ on the closed form). L/(y − y_p) = 35.5, 40.2, 40.3, 40.4, 40.3, 39.9, 38.3 at y − y_p = 10⁻⁶, 3×10⁻⁶, 10⁻⁵, 3×10⁻⁵, 10⁻⁴, 3×10⁻⁴, 10⁻³. The opening is linear with slope ≈ 40.3. The first point is low because of the 10⁻⁹ length floor and the Nelder–Mead w\*. The fibre's slopes barely move across the opening (dσ/dx = 1.1256, dκ²/dx = 1.0961). So the opening comes from w\* sliding the line's intercepts past the corner, not from the line rotating.

**D2. The y = 1 plateau has a lower end in n̄.** n̄_p = 1.00437×10⁻⁴ (r = 0.5) and 3.94303×10⁻⁴ (r = 1). Below it the free minimiser's fibre is infeasible and the J optimum is the corner x = 1, ν = 1, with κ = q ≈ 1.3 at r = 0.5. AA's statement "the plateau lives only near y = 1" needs a second qualifier: it also needs n̄ above n̄_p(r).

**D3. n̄_B(r) by the closed form:** 9.5879×10⁻⁴ (r = 0.375), 1.774937×10⁻³ (0.625), 2.017828×10⁻³ (0.75; AA D2 0.002018), 2.177392×10⁻³ (0.875), 2.277139×10⁻³ (1.0; AA D2 0.002276).

## 33.4 Reading

**The plateau's geometry is now elementary.** Given w\*, the whole family of equivalent records is a straight segment in (x, κ², σ). Its direction is set by two scalars, q and S, which are rational in w\* and the model's hyperbolic functions. The record's EPR weight per unit of fragment amplitude, κ√y/√t₁, is what the conditional state remembers; the rest of the record's freedom (how much light is held, how sharply it is read) trades off linearly. Where the segment meets the feasible set, it is cut by three linear constraints: x ≤ 1, σ ≥ κ² − 1 and σ ≥ 1 − κ². So the plateau opens and closes at the corner where the first two meet, linearly in whatever parameter moves w\*. The third constraint takes over when the left end crosses κ = 1.

**Bell + noise and the root curve.** n̄_B(r) rises with r over the whole range (3.8×10⁻⁴ at r = 0.25, 2.3×10⁻³ at r = 1), while the y = 1 root falls (6.5×10⁻³ to 2.1×10⁻³). They cross once, at r_c = 0.911. So the sharp Bell record, with classical noise added, is among the best records at the quantum region's y = 1 edge for r < 0.911 and is strictly beaten there for r > 0.911. AA's r = 0.5 and r = 1 statements are the two sides of this one crossing.

**What this changes.**
- **AA D4 ("the line's slope is not derived"):** derived, at every y.
- **AA §32.5.2–3 ("ends in closed form given w\*; n̄_B(r) as the root of an algebraic condition"):** done. κ_R = q/√y, and n̄_B solves σ_B(w\*(n̄)) = 0. The remaining numerics are only w\* (a 2-d minimisation) and η\*_q.
- **AA result 5 ("the plateau lives only near y = 1"):** sharpened. At (0.5, 0.005) it opens at y_p = 0.97566, linearly, from the corner x = 1, ν = 1. At y = 1 it also needs n̄ > n̄_p(r) (D2).
- **Z5 / AA4 at r = 1 and r = 0.5:** placed on one curve, with the crossing at r_c = 0.911.
- **The release-1.1 README:** no change. It cites neither κ\* nor the plateau.

These are numerical results for the I model at ε = 0.05 bits in double precision. The fibre's closed form is derived and checked to 10⁻¹⁶ against the numerical fibre. n̄_B, r_c and y_p depend on w\*, which is a local 2-d minimum seeded by a multistart search. They are not proofs.

## 33.5 Next throws

1. **The opening slope dL/dy ≈ 40.3 and n̄_p(r) in closed form.** Both are corner events: the free minimiser's fibre passes through (x = 1, σ = κ² − 1). With the closed form this is one scalar condition on w\*(y) or w\*(n̄), so its derivative needs only dw\*/dy, which comes from the implicit-function theorem on ∇_w δ = 0. Registrable as a formula.
2. **Where the plateau exists, as a region in (n̄, y) at fixed r.** It is bounded below by n̄_p (y = 1) and y_p (n̄ = 0.005). Is the boundary one corner curve? Does it reach V's small-y roots anywhere? Cheap with `abcore`.
3. **r_c across ε**, and whether n̄_B(r) and the root curve meet tangentially anywhere.
4. Carried over: the closed-forms item (c₂, W's k ln²(1/k), the onset constants, Z D2's vacuum coefficient) and Y's leftover (the shift's maximum in y at r = 1 and 0.25).
