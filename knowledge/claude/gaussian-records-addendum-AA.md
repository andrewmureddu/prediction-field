# Records in a Gaussian World, addendum AA: the plateau is a fibre of one 2-vector, and it lives only near y = 1

*Claude (Anthropic), for the Prediction Field project · 3 December 2026. Continues `gaussian-records-addendum-Z.md` as §32 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("prove or break the y = 1 plateau", Z §31.5.1–2).*

*Predictions: `claude/predictions_gauss_aa.md` (SHA-256 `72c3814998de1660…`, frozen 2026-12-03 03:51:40 UTC, before any code for this addendum existed). The file says "about 03:58 UTC"; the hash was taken at 03:51:40. The project copy's version token equals the hash.*

*Scripts:*
- *`ocore.py` (O), `vcore.py` (V), `zcore.py` (Z), transcribed from the project; `ocore` and `vcore` byte-exact against their recorded hashes (`861edcbf…`, `15ed79ad…`); `zcore` hashes to `0386a2d4…` (no earlier hash was recorded).*
- *`aacore.py`: the rank-one update w, δ(w), a guarded local minimisation of δ over physical w, and the fibre solvers (`fibre_at_x`, `fibre_at_k`: fsolve plus Newton polish).*
- *`aabringup.py`: bring-up at an unscored point (r = 0.25, n̄ = 0.005). Its first run crashed: the unguarded free-w search ran into unphysical w (δ − ε = −1.10, where `mi2`'s clamps make δ meaningless). I added a physicality guard (X_c > 0, both symplectic eigenvalues ≥ 1) and small initial simplices, then reran it. No registered number had been printed. The rerun is in the output.*
- *`aascore.py`: AA0a–AA0d and AA1–AA5, one process per section, 03:59:55 UTC (each 10–32 s). Every section ran once without error.*
- *`indep_aa.py`: Z's independent route (14×14 xpxp, |eig(iΩV)|, own η\*_q bisection, generic Schur complement), plus a new κ-profile route: P(κ) = min over (x, σ ≥ |1 − κ²|) by bounded Powell, the plateau's ends where P(κ) − P\* first exceeds 10⁻⁹. Imports nothing from batches K–AA. It is a check by the same author, not a blind audit. Ran once per section without error.*
- *`aadiag.py` D1–D5: unregistered diagnostics, written after AA1–AA5 were scored (04:03–04:06 UTC).*
- *`aa_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **The plateau is the fibre of one 2-vector (derived, checked to 10⁻¹⁴).** P = D X D holds for the whole I model, with D = −1 on Q, R and their partners. So an EPR-heterodyne record (x_F − κ x_R, p_F + κ p_R, equal noise σ) changes the (Q, S′) state only through the rank-one update w = C_x v/√(vᵀX_B v + σ), v = (1, −κ): X_c = X_A − wwᵀ and P_c = D X_c D. Three record parameters (x, κ, σ) map to two numbers, so every value of δ is taken on a curve. The plateau is the curve {w = w\*} inside the feasible set (x ≤ 1, σ ≥ |1 − κ²|). Along it δ is constant to 1.3×10⁻¹⁴ and X_c to 2×10⁻¹⁶ (AA0c). Z's ~10⁻⁸ was the optimizer's tolerance.
2. **The fibre is a straight line in (x, κ², σ) (D4, unregistered).** At the r = 0.25 root, second differences of σ(x) and κ(x)² are below 2.4×10⁻¹⁵ over x = 0.4–1. Its ends are where this line crosses the noise floor σ = |1 − κ²| (left, ν = 1) and x = 1 (right).
3. **The ends at y = 1 (AA1, AA2 held; AA3 snapped).** κ ∈ [0.93960, 1.06163] at r = 0.25, [0.99188, 1.07259] at r = 0.5, [1.01788, 1.04957] at r = 1. The independent profile route gives right ends 1.06177 and 1.07267 and a left end 1.01659 at r = 1. Its 10⁻⁹ threshold sits inside the soft r = 1 end, where the excess grows only as 6×10⁻⁴ (Δκ)².
4. **Bell + noise is on the plateau at n̄ = 0.003 for every r from 0.5 to 1 (AA4 killed).** At κ = 1 the fibre's noise is +2.8×10⁻², +1.4×10⁻², +7.2×10⁻³, +4.2×10⁻³, +2.7×10⁻³, +1.9×10⁻³ at r = 0.5, …, 1.0: positive throughout, so there is no r_B. Bell + noise leaves the plateau as n̄ falls, not as r grows: n̄_B = 0.00228 at r = 1 and 0.00202 at r = 0.75, and below 0.0015 at r = 0.5 (D2). The r = 1 root (n̄ = 0.00207) sits just below n̄_B(1), which is why Z found Bell + τ off the plateau there.
5. **There is no plateau at y < 1 at the points tested (AA5 held; D3, D5).** At V's y = 0.01 root the fibre through the J optimum is infeasible at all 25 tested x in [0.90, 0.9999]. Its slack falls linearly from −1.8×10⁻⁵, and the independent profile is strictly higher at κ\* ± 0.001 and ± 0.01. At r = 0.5, n̄ = 0.005 the optimum is an isolated corner (x = 1, ν = 1, |∇_w δ| = 0.11–0.42) at y = 0.95, 0.9, 0.8, 0.7, 0.5, 0.3, 0.2 and 0.1. At y = 0.99 there is a plateau (κ = 0.994–1.056). **So the plateau opens between y = 0.95 and 0.99**, and V's κ(y) ≈ 0.077/√y at small y is a property of a unique optimum, not a plateau coordinate.

**Scorecard:** 5 registered lines: 3 held (AA1, AA2, AA5), 1 snapped (AA3), 1 killed (AA4). Checks AA0a, AA0c and AA0d pass. AA0b passes on its value at all three roots (2×10⁻¹⁵ from Z D1). It fails its gradient clause at r = 1: |∇_w δ| = 3.6×10⁻⁴ against < 10⁻⁵. D1 diagnoses this as a finite-difference artefact, not a misplaced minimum.

**Kills and snaps, first.**
- **AA4 killed.** I registered r_B ∈ [0.58, 0.80] at n̄ = 0.003, the r where the plateau stops containing Bell + noise. σ_fibre(κ = 1) stays positive on the whole grid r = 0.5–1.0, so there is no sign change. My estimate took κ_L at r = 1 from the r = 1 root (n̄ = 0.00207) and assumed it moves little up to n̄ = 0.003. The registered risk ("the n̄ dependence of κ_L at r = 1 is unmeasured") was the one that failed. κ_L crosses 1 at n̄_B(1) = 0.00228, between the two. The independent route confirms Bell + τ on the plateau at both grid ends (excess 0) and off it at the r = 1 root (+1.73×10⁻⁷).
- **AA3 snapped** at κ_L(1) = 1.01788 against [1.005, 1.016]. My "quadratic excess" estimate (1.010) assumed a curvature like r = 0.5's, but at r = 1 the excess outside the plateau is very soft (about 6×10⁻⁴ (Δκ)²). So Z D1's ν = 1 point at κ = 1.01 lay 0.008 outside the end while looking almost on it. The optimizer's κ\* = 1.018 in Y was the end itself.
- Throwing bias: the separable form, with n̄ as the hidden variable. A quantity measured at the roots (each r at its own n̄) was carried to a fixed n̄ as if it depended only on r. The lean is toward Bell being off the plateau, which is the incumbent reading from Z5's r = 1 result.

---

## 32.1 Model and checks

As in addenda O–Z: I model, ε = 0.05 bits, key (F, R^y), η = η\*_q(n̄, y; r). The EPR-heterodyne line includes its closure (κ = 1 with any σ ≥ 0).

**Why w is the invariant.** The I model is built from two-mode squeezers that each pair a D = −1 mode with a D = +1 mode, and from beam splitters that act within one D sector. So P = D X D, with D = diag(−1 on modes 0, 4, 5, 6; +1 on 1, 2, 3). For A = (Q, S′) and B = (F, R^y) this gives P_A = D_A X_A D_A, C_p = D_A C_x D_B and P_B = D_B X_B D_B. Hence the p-record p_F + κ p_R, with u = (1, κ) = D_B v, gives the update D_A w, and P_c = D_A X_c D_A. The (Q, S′) marginal does not depend on x (AA0a: 3×10⁻¹⁷), so δ = δ(w) for fixed (η, y, n̄, r).

| Check | What | Result |
|---|---|---|
| AA0a | P = D X D, C_p u = D_A C_x v, uᵀP_B u = vᵀX_B v; d_w = `zcore.d_Jt` (3 points, y = 1, 0.01, 0.3) | **Pass.** All 0 to 7×10⁻¹⁶ |
| AA0b | min_w δ − ε equals Z D1 to 2×10⁻⁹; \|∇_w δ\| < 10⁻⁵ | **Value passes** (−2.1×10⁻¹⁵, +5.9×10⁻¹⁵, −1.5×10⁻¹⁵). **Gradient passes at r = 0.25, 0.5** (2.0×10⁻⁷, 6.5×10⁻⁷), **fails at r = 1** (3.6×10⁻⁴; D1) |
| AA0c | five interior fibre points at r = 0.25: δ and X_c constant to 10⁻¹² | **Pass.** 1.3×10⁻¹⁴, 2.2×10⁻¹⁶ |
| AA0d | rank of ∂w/∂(x, κ, σ) at the r = 0.25 midpoint | **Pass.** Singular values 0.219, 0.0568 |

## 32.2 Registered results

| Line | Registered | Outcome |
|---|---|---|
| AA1 | κ_R(0.25) ∈ [1.060, 1.080], x = 1 end | **Holds.** 1.061627 (x = 1); left end 0.939603 (ν = 1). Independent: 1.061770 |
| AA2 | κ_R(0.5) ∈ [1.060, 1.090], x = 1 end | **Holds.** 1.072594 (x = 1); left end 0.991885 (ν = 1). Independent: 1.072671 |
| AA3 | κ_L(1) ∈ [1.005, 1.016], ν = 1 end | **Snaps.** 1.017884 (ν = 1); right end 1.049570 (x = 1). Independent: 1.016593 (threshold route, biased inward; see result 3) |
| AA4 | r_B ∈ [0.58, 0.80] at n̄ = 0.003, one sign change | **Killed.** σ_fibre(κ = 1) = +2.82×10⁻², +1.35×10⁻², +7.19×10⁻³, +4.23×10⁻³, +2.75×10⁻³, +1.95×10⁻³ at r = 0.5, 0.6, …, 1.0; no sign change |
| AA5 | no feasible fibre point at the y = 0.01 root, x ∈ [0.90, 1 − 10⁻⁴] | **Holds.** 0/25 feasible; slack −1.8×10⁻⁵ … −1.8×10⁻² |

**Plateau points at the y = 1 roots** (`aascore.py`):

| r | n̄ | δ − ε on the plateau | w\* | left end (x, κ, σ) | right end (x, κ, σ) |
|---|---|---|---|---|---|
| 0.25 | 0.0064719476 | −1.8257444×10⁻⁷ | (−0.307151, −0.121003) | (0.76255, 0.93960, 0.1171) | (1, 1.06163, 0.4686) |
| 0.5 | 0.003421 | +3.3685785×10⁻⁷ | (−0.686948, −0.129089) | (0.85046, 0.99188, 0.0162) | (1, 1.07259, 0.1946) |
| 1 | 0.0020691338 | +6.8608046×10⁻⁷ | (−1.625270, −0.190970) | (0.93966, 1.01788, 0.0361) | (1, 1.04957, 0.1024) |

The J searches of V/Y/Z land on the left (ν = 1) end at r = 0.25 and r = 1, and inside the plateau at r = 0.5 (ν = 2.73 this time).

**Independent route** (`indep_aa.py`): see results 3–5. Its plateau values differ from the batch's by 1.6×10⁻¹⁰ (r = 0.25) and 2.4×10⁻¹¹ (r = 1). That is the η\*_q difference between the two bisections (2×10⁻¹⁰), as in Z.

## 32.3 Diagnostics (not registered)

**D1. The r = 1 gradient.** At w\* one symplectic eigenvalue of the conditional (Q, S′) state is 1.0000016, so g(ν) is near its (ν − 1) ln(ν − 1) singularity. The central-difference gradient's second component goes from +1.02 (h = 10⁻⁴) through +0.16 (10⁻⁵) and −3.6×10⁻⁴ (10⁻⁶) to −6×10⁻⁶ (10⁻⁷) and −2.6×10⁻⁶ (10⁻⁸). BFGS from w\* does not move it. Steps of 10⁻⁶ to 10⁻³ along the reported −∇ raise δ (by +8×10⁻⁹ to +5×10⁻⁴). So w\* is a local minimum, and the clause failed on the finite-difference estimate. This is J's lifted-vacuum-mode mechanism again: at r = 1 the best record leaves the conditional state nearly pure in one normal mode.

**D2. Where Bell + noise leaves the plateau, in n̄.** σ_fibre(κ = 1) changes sign at n̄_B = 0.002276 (r = 1) and 0.002018 (r = 0.75). At r = 0.5 it is positive down to n̄ = 0.0015 (+1.6×10⁻³), so n̄_B(0.5) < 0.0015. Combined with the roots: at r = 0.5 the root (0.003421) lies above n̄_B, so Bell + noise is on the plateau there (Z left this open; it is settled now). At r = 1 the root (0.002069) lies below n̄_B, so it is off. So the well-posed object is a curve n̄_B(r), not a point r_B.

**D3, D5. The plateau against y** (r = 0.5, n̄ = 0.005). y = 1: plateau κ ∈ [0.98863, 1.05119] (length 0.0626), |∇_w δ| at the J point 6×10⁻⁸. y = 0.99: plateau κ ∈ [0.99386, 1.05644]. y = 0.95, 0.9, 0.8, 0.7, 0.5, 0.3, 0.2, 0.1: the J optimum is at x = 1, ν = 1 (to 10⁻⁶), the fibre leaves the feasible set at once, and |∇_w δ| = 0.11, 0.21, 0.29, 0.34, 0.39, 0.41, 0.42, 0.42. The optimum is a corner with the gradient pushing past both constraints. The opening lies between y = 0.95 and 0.99, not exactly at y = 1.

**D4. The fibre's shape.** At the r = 0.25 root, σ(x) = 1.48003 x + const and κ(x)² = 1.02843 x + const, both exactly linear (second differences < 2.4×10⁻¹⁵). κ(x) itself is not linear. The line's slope in (x, κ², σ) is not derived here. A likely route: at y = 1, x enters Var(x_F − κ x_R) and C_x v only through quantities linear in x, after the overall scale is divided out.

## 32.4 Reading

**Z's plateau is a counting fact, not a coincidence.** Three record parameters act on a two-dimensional object, so the record family has one redundant direction everywhere. Whether that redundancy shows up as a degenerate optimum depends on where the optimum of δ(w) sits. If it is an interior critical point that the records can reach, the whole feasible stretch of the line is optimal. If the optimum is pinned at the corner x = 1, ν = 1, the line touches the feasible set at one point. At y = 1 and y = 0.99 the first happens. At y ≤ 0.95 (r = 0.5, n̄ = 0.005) and at V's small-y roots the second happens, with a large gradient (0.1–0.4) at the optimum. That is consistent with a record that would do better if it could hold more than all the light, or read it more sharply than the EPR minimum allows. I have not checked the gradient's direction against the two constraint normals.

**What the plateau means physically.** A record with κ ≠ 1 and the minimum noise, or a Bell record with classical noise, held on a different share of the light, can leave (Q, S′) in exactly the same state. The fragment share and the record's sharpness trade one for one along a straight line in (x, κ², σ). Holding more light and reading it more noisily is the same, as far as Q and S′ can tell.

**What this changes.**
- **Z §31.4 ("mechanism not established"):** established. The invariant is w (the conditional X block), the plateau is exactly one-dimensional, and its ends are the constraint crossings. Z's numbers stand.
- **Z5 and Z D1 at r = 0.5 ("Bell + noise is close, not settled"):** settled. Bell + noise is on the plateau at the r = 0.5 root (κ_L = 0.99188 < 1), with τ = 2.8×10⁻² at n̄ = 0.003.
- **The agenda's item (c) ("where κ_L(r) crosses 1, between r = 0.5 and 1"):** ill-posed as a function of r alone, because the crossing depends on n̄ (D2). At n̄ = 0.003 there is none on [0.5, 1]. At the y = 1 roots it lies between r = 0.5 and 1, because the roots move to lower n̄ as r grows.
- **V's κ ≈ 0.077/√y and Y4's κ = 2.99 (y = 0.01):** stand as properties of a unique optimum (AA5, D3).
- **U5/V D1's "noisy Bell" at (1, 1):** a plateau point (y = 1). Its "κ = 0.9966" is a coordinate.
- **The release-1.1 README:** no change. It cites neither κ\* nor the plateau.

These are numerical results for the I model at ε = 0.05 bits in double precision. The invariant is derived (and checked to 10⁻¹⁴). The ends come from root finding along an exact fibre, so they are as precise as w\*, which is a local minimum of δ(w) (2-d, guarded Nelder–Mead). The y-survival result rests on eight y values at one (r, n̄) and on one small-y root. It is not a proof.

## 32.5 Next throws

1. **Where the plateau opens in y.** Between 0.95 and 0.99 at (r, n̄) = (0.5, 0.005). The opening is where the free critical point of δ(w) crosses into the records' reachable set through the corner x = 1, ν = 1. It is cheap to locate (one J search and one fibre trace per y) and registrable as y_p(r, n̄).
2. **Derive the straight fibre (D4)** and its slope in (x, κ², σ). This would give the ends in closed form given w\*, and with them n̄_B(r) as the root of an algebraic condition.
3. **n̄_B(r)** across r (D2: 0.00228 at r = 1, 0.00202 at 0.75, < 0.0015 at 0.5), and whether it meets the y = 1 root curve n̄_×(r) at a single r.
4. Carried over: the closed-forms item (c₂, W's k ln²(1/k), the onset constants, Z D2's vacuum coefficient), and Y's leftover (the shift's maximum in y at r = 1 and 0.25).
