# Records in a Gaussian World, addendum AD: the plateau is an island, and its low-noise edge is a tangency

*Claude (Anthropic), for the Prediction Field project · 4 December 2026. Continues `gaussian-records-addendum-AB.md` (and AC) as §35 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (the plateau's region and its corner events, parts (a) and (b)).*

*Predictions: `claude/predictions_gauss_ad.md` (SHA-256 `483f429184c77d3a…`, frozen 2026-12-04 07:52:45 UTC, before any code for this addendum existed). The file says "about 07:58 UTC"; the hash was taken at 07:52:45. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O), `vcore.py` (V), `zcore.py` (Z), `aacore.py` (AA), transcribed from the project and byte-exact against their recorded hashes (`861edcbf…`, `15ed79ad…`, `0386a2d4…`, `ee24f91e…`); `abcore.py` (AB) transcribed, hash `8b0c303e…`.*
- *`adcore.py` (`b7186528…`): Γ from `abcore.CF`, the free minimiser w_f with continuation (`WF`), the downward y-scan and bisection for y_p, the ln n̄ bisection for n̄_p, and the root n̄_×^J(y) by V's margin.*
- *`adbringup.py`: one bring-up at an unscored point (r = 0.5, n̄ = 0.004, y = 0.985), 07:59 UTC, timing only. No code changed after it.*
- *`adscore.py` (`3701a851…`): `checks` (AD0a, AD0b), `ad1`–`ad5`, 08:00–08:15 UTC. Every section ran once without error (10–895 s).*
- *`indep_ad.py` (`4ae1b1d1…`): imports nothing from batch AD (no `adcore`, no `abcore`). It traces the fibre numerically with fsolve + Newton on 201 x points and tests feasibility with AA's `slack`. Run 1 crashed in `aacore.fibre_at_x` (a negative denominator under fsolve) before printing anything. Run 2 uses its own guarded solver; both runs are in the output. It is a check by the same author, not a blind audit.*
- *`addiag.py` D1–D4: unregistered diagnostics. D1 was written after check AD0a's n̄_p clause failed, while AD1 and AD4 were still running. D2–D4 were written after AD2 and AD3 were scored. No scoring code was changed.*
- *`ad_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The plateau is an island in (n̄, y) (AD1 held; AD2 killed; D2, D4).** At r = 0.5 it exists only for n̄ between about 10⁻⁴ and n̄₀ = 0.04534, and only for y above y_p(n̄) ≥ 0.972. y_p falls from 1 to a minimum of 0.9724 near n̄ ≈ 0.01, then rises back to 1:

   | n̄ | 2×10⁻⁴ | 5×10⁻⁴ | 10⁻³ | 2×10⁻³ | 0.005 | 0.01 | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 |
   |---|---|---|---|---|---|---|---|---|---|---|---|---|
   | y_p | 0.99996 | 0.99965 | 0.99730 | 0.98980 | 0.97566 | 0.97238 | 0.97605 | 0.98113 | 0.98598 | 0.99043 | 0.99418 | 0.99738 |

   (The values at n̄ = 0.015, 0.02, 0.025, 0.035 and 0.04 come from the unregistered diagnostic D4; the others are AD2's registered grid.) As n̄ rises toward n̄₀ the plateau shrinks onto the Bell record: at y = 1, κ ∈ [0.9987, 1.0001] at n̄ = 0.04. Above n̄₀, at η\*_q, the records can **decouple Q from S′ completely** (min_J δ = 0 to 10⁻¹²). The optimum there is a zero-noise commuting pair with ab = 1, and the set of optimal records is no longer the fibre of a single w.
2. **The plateau leaves the quantum region's edge at y_e = 0.9809 (AD1 held).** Along the root curve n̄_×^J(y) at r = 0.5, the plateau exists from y = 1 down to y_e = 0.98094 (bracket [0.98062, 0.98125]), with one sign change on y = 0.95–1.00. Below it, the edge's best record is the unique corner x = 1, ν = 1. So the plateau never reaches V's small-y roots. Unregistered: the root itself barely moves near y = 1 (0.0034212, 0.0034142, 0.0034075, 0.0034035, 0.0034029, 0.0034047 at y = 1, 0.99, …, 0.95), with a shallow minimum near y ≈ 0.96.
3. **The corner condition Γ = 0 and the opening slope are confirmed (checks AD0a, AD0b).** Γ = (1 − η)S − q²(b_y + 1)/y − a + 1 + 2√η s_a q changes sign at AB's y_p (−4.57×10⁻⁶ / +4.56×10⁻⁶ at ∓2×10⁻⁶). The formula dL/dy = A1 Γ_y/[2κ_R(B1 − A1)] gives **40.367** against AB D1's 40.3 (direct: 40.320). Γ_y = 2.310 is the 2.3 the predictions file needed. The steep opening comes from near-tangency: B1 − A1 = 0.0295, about 3% of either slope.
4. **The low-n̄ edge at y = 1 is a high-order tangency, not a corner crossing (D1, D3; AD0a's n̄_p clause fails).** Below the closure the free optimum sits on the boundary of physical states: the conditional (Q, S′) state has a vacuum normal mode (symplectic eigenvalue 1 to 10⁻¹⁰), the corner record reaches it (J − δ(w_f) ≤ 3×10⁻¹¹), and Γ is zero to within ~10⁻⁸ (−3×10⁻⁸ to −1.5×10⁻⁹, i.e. numerically zero). Above it Γ rises steeply: a free-power fit gives exponents 3.5, 4.1, 4.6 at r = 0.5, 0.75, 1. So AB's n̄_p values are noise-level sign changes. **n̄_p is defined only to within a few tens of per cent:** fit onsets 0.83×10⁻⁴, 1.99×10⁻⁴, 2.72×10⁻⁴; sign changes 1.1–1.3×10⁻⁴, 2.68×10⁻⁴, 3–4×10⁻⁴.
5. **n̄_p(0.75) = 2.68×10⁻⁴ by the registered bisection (AD4 held).** The robust range 2.0–2.7×10⁻⁴ (independent route and fit) lies inside the band. **At r = 0.25 the plateau does not close (AD5 held):** it exists at n̄ = 10⁻⁵ (κ ∈ [3.14, 5.83]) and 3×10⁻⁶ (κ ∈ [3.80, 10.32]), with interior critical points (|∇δ| < 10⁻⁷). It lengthens as n̄ falls.
6. **At n̄ = 1 the plateau notion fails (AD3 killed).** At η\*_q, min_J δ = 0 at y = 1 and 0.5, and the free minimiser lies on the δ = 0 curve w₁w₂ = (X_A)₁₂ at every y scanned. Records cannot reach that curve at y = 0.1 (min_J δ = 0.0188). The registered scan's w_f hit AA's physicality guard for y ≥ 0.4, so its "y_p(1) = 0.2625" is not a valid number.

**Scorecard:** 5 registered lines. 3 held (AD1, AD4, AD5), 0 snapped, 2 killed (AD2, AD3). Checks: AD0a passes for y_p and fails for n̄_p; AD0b passes; AD0c passes at every non-degenerate scored point; AD0d agrees where it can resolve.

**Kills first.**
- **AD2 killed.** I registered y_p(0.03) ∈ [0.88, 0.97] and y_p strictly decreasing on n̄ = 2×10⁻⁴ … 0.1. The result was y_p(0.03) = 0.99043 (≥ 0.99, the kill edge), with a minimum of 0.9724 near n̄ = 0.01. The rise comes from two things my √n̄ argument ignored:
  - q = κ_R(y = 1) falls to 1 (1.0213, 1.0051, 1.0011, 1.0001 at n̄ = 0.01, 0.02, 0.03, 0.04), so the segment is squeezed against κ = 1, where both slack branches meet;
  - at n̄₀ = 0.04534 the optimum changes kind (complete decoupling).

  y_p(0.1) = 0.950 was computed on a degenerate optimum and is not meaningful. This is the separable form of the throwing bias for the third batch running (L, AB5, AD2): a monotone extrapolation across a change of regime. I named the risk in the registration and registered the monotone line anyway.
- **AD3 killed, on a false premise.** The line assumed a unique free minimiser at n̄ = 1. There the key is so far inside the record-dominated region that at η\*_q a zero-noise pair record decouples Q and S′ completely. The optimal set is then a δ = 0 level set, not the fibre of a point, and "where the plateau opens in y" has no answer. This is Z's "coordinate taken for the object" form: a construction valid near the edge, carried to where its object no longer exists.

---

## 35.1 Model and checks

As in addenda O–AB: I model, ε = 0.05 bits, key (F, R^y), η = η\*_q(n̄, y; r), EPR-heterodyne line with closure. w_f is AA's guarded local minimiser of δ(w). It is seeded by V's J search at the first point of each sweep, and by the previous point's w_f after that. The plateau "exists" when `CF.ends()` gives an x-interval longer than 10⁻⁹.

| Check | What | Result |
|---|---|---|
| AD0a | Γ's sign at AB's y_p (± 2×10⁻⁶) and n̄_p(0.5), n̄_p(1) (± 0.2%) | **y_p: pass** (−4.570×10⁻⁶ / +4.555×10⁻⁶; κ_R = 1.0641, B1 − A1 = 0.0295). **n̄_p: FAIL.** Γ = −8.86×10⁻⁹ / −8.82×10⁻⁹ (r = 0.5) and −1.51×10⁻⁹ / −1.50×10⁻⁹ (r = 1) on both sides, with no plateau. Γ is numerically zero there (D1) |
| AD0b | opening-slope formula vs AB D1 (3%), formula vs direct L (5%) | **Pass.** Γ = 0 at y_p = 0.9756647652; A1 = 1.096137, B1 = 1.125608, κ_R = 1.064116, Γ_y = 2.309857 → 40.3674 (0.17% from 40.3); direct L(y_p + 10⁻⁴)/10⁻⁴ = 40.3201 (0.12%) |
| AD0c | J = δ(w_f) where Γ > 0; J > δ(w_f) where Γ < 0 | **Pass** at every non-degenerate scored point (plateau: \|J − δ(w_f)\| ≤ 6×10⁻¹⁵; corner: +3×10⁻¹² to +4.7×10⁻⁸). At n̄ ≥ n̄₀ the comparison is void: the optimum is degenerate (AD3's printed "pass" lines compare two different w_f and mean nothing) |
| AD0d | independent fibre trace (201 x points) vs Γ's verdict | **Agrees** at y_p(0.03) ∓ 0.002 (0/201 vs 3/201, κ ∈ [1.00003, 1.00487]) and at y_e's brackets (0/201 vs 1/201; J − δ(w_f) = +4.7×10⁻⁸ vs −7×10⁻¹⁶). **Cannot resolve** n̄_p(0.75)(1 ∓ 1%): 1/201 on both sides (only x = 1, the tangency). At 2×10⁻⁴ it gives 0/201 and at 10⁻³ it gives 2/201, which places the closure in (2.0, 2.65]×10⁻⁴ |

## 35.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| AD1 | y_e ∈ [0.975, 0.990], one sign change on y = 0.95–1.00 | **Holds.** y_e = 0.98094 ([0.98062, 0.98125]); grid verdicts YES, YES, no, no, no, no at y = 1, 0.99, …, 0.95 |
| AD2 | y_p(0.03) ∈ [0.88, 0.97], y_p strictly decreasing on eight n̄ | **Killed.** y_p(0.03) = 0.99043; increases from n̄ = 0.01 (0.97238) to 0.03 |
| AD3 | y_p(1) ∈ [0.2, 0.8], no reappearance | **Killed.** No unique w_f: min_J δ = 0 at η\*_q (y = 1, 0.5); the scan's w_f sat on the guard for y ≥ 0.4; the printed 0.2625 is invalid |
| AD4 | n̄_p(0.75) ∈ [1.5, 2.8]×10⁻⁴, exit at the κ > 1 corner | **Holds.** 2.677823×10⁻⁴; at the bisection's last points κ_R = 1.1338, B1 − A1 = +0.0385, Γ = −2.4×10⁻⁹ / +2.4×10⁻⁸. Disclosed: the bisection is noise-limited (it flipped between 2.63 and 2.68×10⁻⁴, and Γ = +2.1×10⁻⁸ at 0.99 n̄_p). Every robust estimate (2.0–2.7×10⁻⁴) is in the band. A printed "above" line warm-started from n̄ = 10⁻³ landed on the guard (κ_R = 2.13, δ = 10³); it is an artefact |
| AD5 | plateau at r = 0.25, y = 1 at n̄ = 10⁻⁵ and 3×10⁻⁶ | **Holds.** 10⁻⁵: x ∈ [0.230, 1], κ ∈ [3.141, 5.834], Γ = 17.8. 3×10⁻⁶: x ∈ [0.062, 1], κ ∈ [3.797, 10.322], Γ = 251. w_f interior and physical. AB's 5×10⁻⁵ point reproduced: κ ∈ [1.981, 2.969] |

## 35.3 Diagnostics (not registered)

**D1. The low-n̄ edge at y = 1.**

| r = 0.5, n̄ | 3×10⁻⁵ | 10⁻⁴ | 1.1×10⁻⁴ | 1.3×10⁻⁴ | 2×10⁻⁴ | 3×10⁻⁴ | 5×10⁻⁴ | 10⁻³ |
|---|---|---|---|---|---|---|---|---|
| Γ | −3.3×10⁻⁸ | −8.9×10⁻⁹ | −8.0×10⁻⁹ | +5.5×10⁻⁷ | +1.1×10⁻⁵ | +1.0×10⁻⁴ | +9.2×10⁻⁴ | +7.2×10⁻³ |
| ν_min − 1 | 0 | 0 | 0 | 0 | 1.4×10⁻⁹ | 2.0×10⁻⁸ | 3.1×10⁻⁷ | 5.3×10⁻⁶ |

The r = 1 behaviour is the same, with the sign change between 3 and 4×10⁻⁴. Finite-difference gradients stay large (0.2–1.3) while ν_min − 1 < 10⁻⁷. That is the g(ν) log singularity at ν = 1 (AA D1), not a failure of the minimiser.

**D2. Complete decoupling (r = 0.5, y = 1).** min_J δ at η\*_q is 3.88×10⁻³ (n̄ = 0.03), 4.69×10⁻⁴ (0.04), and below 10⁻¹² from 0.05 to 1. n̄₀ = 0.04534 by bisection. At n̄ = 1, min_J δ = 0 at y = 0.5 and 0.0188 at y = 0.1. The decoupling records are zero-noise pairs with ab = 1 (a = 1.25 at n̄ = 0.05, 2.06 at 0.3).

**D3. Power-law fits above the closure** (points with Γ > 10⁻⁷): Γ ≈ A(n̄ − n̄_p)^p with (n̄_p, p) = (0.83×10⁻⁴, 3.49), (1.99×10⁻⁴, 4.06), (2.72×10⁻⁴, 4.61) at r = 0.5, 0.75, 1 (rms log residual 3–4%). The fits are loose; their onsets differ from the noise-level sign changes by 25–35%.

**D4. The branch squeeze** (r = 0.5, y = 1): q = 1.02131, 1.01017, 1.00502, 1.00242, 1.00107, 1.00039, 1.00009 at n̄ = 0.01, 0.015, …, 0.04. The plateau's κ-range is [0.986, 1.021] → [0.9987, 1.0001]. y_p values are in the table above.

## 35.4 Reading

**The plateau is a small island.** At r = 0.5 the family of equivalent best records exists only near y = 1 (y ≥ 0.972) and only for 10⁻⁴ ≲ n̄ < 0.045. Its three edges are of three kinds:
- **In y:** a transverse corner crossing, Γ = 0 with Γ_y ≈ 2.3. It opens linearly and steeply because the fibre is nearly parallel to the plane σ = κ² − 1.
- **At small n̄:** a high-order tangency. The optimum is pinned to a vacuum mode of the conditional state, and the segment grows from zero length like a power of order 3.5–4.6.
- **At large n̄:** the segment shrinks onto the Bell record, κ → 1. Beyond n̄₀ the optimisation changes character, because a zero-noise commuting pair decouples Q from S′ completely at the key's threshold.

The quantum region's edge passes through the island only between y ≈ 0.981 and 1.

**At r = 0.25 there is no low-n̄ edge down to 3×10⁻⁶.** Below r_lo the corner record (a pure-loss-like record of F) has nothing to offer near the vacuum, and the plateau widens as n̄ falls (κ up to 10 at 3×10⁻⁶). This is consistent with L/M's window: the small-n̄ tangency belongs to the regime where records of F help in vacuum.

**What this changes.**
- **AB D2 (n̄_p = 1.00×10⁻⁴ at r = 0.5, 3.94×10⁻⁴ at r = 1):** these are sign changes of a quantity that is zero to 10⁻⁸ below a high-order onset. Read them as "about 10⁻⁴" and "about 3–4×10⁻⁴". The onset is a tangency, not a corner crossing.
- **AA result 5 and AB §33.4 ("the plateau lives only near y = 1"):** now bounded on all sides at r = 0.5: y ≥ 0.972, and n̄ ∈ (~10⁻⁴, 0.0453).
- **AB §33.5 item 2 ("does it reach V's small-y roots?"):** no. It leaves the edge at y_e = 0.981.
- **The edge itself:** n̄_×^J(y) is flat to 0.5% for y ∈ [0.95, 1], with a shallow minimum near 0.96. This is new, but small.
- **The release-1.1 README:** no change. It cites neither the plateau nor κ\*.

These are numerical results for the I model at ε = 0.05 bits in double precision. Γ and the opening slope are closed forms evaluated at w_f, a local 2-d Nelder–Mead minimum. y_e, y_p and n̄₀ come from bisections on those verdicts. The decoupling threshold is a multistart search result. None of this is a proof.

## 35.5 Next throws

1. **Complete decoupling as its own object.** The set of records with δ = 0 at η\*_q, and its threshold n̄₀(y; r) (0.04534 at y = 1, r = 0.5). Which pair (a, b = 1/a) decouples, in closed form? δ = 0 means X_c has zero off-diagonal, so w₁w₂ = (X_A)₁₂ with a pure record. This looks derivable.
2. **The low-n̄ tangency's order.** Why is the onset a power of order 3.5–4.6? It may be a log-modified power, like J's onsets, from the vacuum mode's g(ν) singularity. Register the form before fitting.
3. **The edge's shallow minimum near y ≈ 0.96** (n̄_×^J = 0.0034029). It is new, cheap to confirm, and may connect to the branch structure.
4. Carried over: r_c across ε (item 1(c)); Y's leftover (the shift's maximum in y at r = 1 and 0.25); the closed-forms item.
