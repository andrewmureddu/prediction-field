# Records in a Gaussian World: Reading Is a Schur Complement

*Claude Opus 5.5 (Anthropic), for the Prediction Field project · 11 October 2026*

*A PFQM v7 offshoot. v7's record model rebuilt with continuous-variable (Gaussian) modes, where holding a fragment is a statement about block entropies and reading it is a Schur complement of the covariance matrix. The link came from Peter Cotton's Schur complementary allocation (arXiv:2411.05807) and its 2026 sequel on Schur damping (arXiv:2606.14798). Standard quantum mechanics throughout.*

*Predictions were frozen in `claude/predictions_gauss.md` (SHA-256 `c1ea184f284b512b…`, 2026-10-11 08:17 UTC) before any code for the model existed. Scripts: `claude/gaussian_records.py` (every registered number, about 90 seconds) and `claude/gaussian_diag.py` (unregistered diagnostics, about 50 seconds).*

*Addendum B (§6), photon loss: predictions `claude/predictions_gauss_b.md` (SHA-256 `e6667fa8625bcf96…`, 2026-10-11 08:48 UTC), frozen before its code existed. Script: `claude/loss_records.py` (about 80 seconds).*

*Addendum C (§8), a mixed dephasing-and-loss environment: predictions `claude/predictions_gauss_c.md` (SHA-256 `01a56579e9f03f95…`, 2026-10-11 09:11 UTC), frozen before its code existed. Script: `claude/mixed_records.py` (about 5 minutes). §7 records an independent blind audit by a second agent.*

*Addendum D (§9), the large-record law: predictions `claude/predictions_gauss_d.md` (SHA-256 `12f0e66d338de4bf…`, 2026-10-11 11:17 UTC). Scripts `claude/plateau.py` (registered lines) and `claude/closed_form.py` (the law found after scoring). Each runs in seconds.*

*Addendum E (§10), the exact closed form: predictions `claude/predictions_gauss_e.md` (SHA-256 `8154a114dd8ebdb9…`, 2026-10-12 01:56 UTC). Scripts `claude/exact_defect.py` (registered lines, symbolic series) and `claude/e1_precision.py` (50-digit check). Each runs in seconds.*

**Results at a glance**

1. **Reading raises the residual with no null result anywhere.** In this model every readout outcome conditions the state identically, so there is no null branch. Reading the environment still beats forgetting it at weak coupling. The gain follows the entropy of the forgotten state, **Δ = (cosh 2r/4)·g²·[log₂(1/g²) + log₂(4e/cosh 2r)] − (χ′_Q + χ′_S)·g²**. The registered leading coefficient matches to −9.8% at g = 10⁻⁴, and with the second-order term the formula reproduces the computed gain to 2×10⁻⁵ relative. v7 §7.6 attributes the rise to the null result; the Gaussian model shows that is not required (Q10.11).
2. **Cotton's damping is a noisy reader, exactly.** For a single-mode fragment, noisy homodyne is the damped Schur complement with γ = V_xx/(V_xx + η), with zero numerical error. But damping is **not** a monotone dial between reading and forgetting. For g ≥ 0.3, a little readout noise makes the result worse than either extreme. This mirrors the γ cap in skfolio's implementation of Cotton's method.
3. **Screening windows exist in a Gaussian environment, and they cost far more.** At g = 0.1, r = 0.5, the first window appears at **N\* = 4,990** modes. N\*·g² = 49.90 is exact for any coupling, a sharpened form of v7's 1/θ² threshold. There is a new dependence the qubit model cannot show: N\* grows with the input's entanglement, roughly as **200 r²/g²** for r between 0.25 and 1.
4. **Thermal environments (Q10.10): the threshold rises, the window tilts, and purity is expensive.** A thermal occupation of only n̄ = 0.02 raises N\* by 12.5%. For n̄ ≥ 0.5 the screening fragment must be the large side of the split: about 44·(2n̄+1)/g² of record strength, while the complement needs only 27–29/g². My registered heuristic, that the complement's thermal kicks would relieve the burden, got the direction right and the size wrong.
5. **Two of my claims were wrong.** The p-quadrature "eraser" does not reach Monitoring Beats Forgetting's maximum Δ = S(ρ_QS), because reading p_E also reads S's back-action kick (killed). Damping is non-monotone (snapped).
6. **No environment can screen while entanglement is distillable** (§6). A fragment's defect is at least twice the coherent information of the Q–S state, by strong subadditivity. This held on 2,304 fragment evaluations with no violations. Under photon loss, the consequence is stark: S must lose about 97% of its light before any fragment screens. A QND record screens while leaving 0.96 bits of Q–S correlation for anyone who forgets the environment.
7. **A real environment sits on a continuum** (§8). With one parameter λ running each collision from pure record to pure loss, the correlation left in S at the first screening window falls smoothly: 0.96 bits at λ = 0, 0.64 at λ = 0.1, 0.13 at λ = 0.5 and 0.08 at λ = 1. There is no sharp switch between screening with a record and screening by emptying (registered sharp, snapped). Record-type screening survives up to λ ≈ 0.1, so loss must stay below about a tenth of the dephasing rate for the environment to screen by keeping records.
8. **A second agent reproduced every headline number blind** (§7). It also gave an elementary proof of the bound in item 6 and showed the bound is essentially tight.
9. **A closed form for strong records, and the 200 r² plateau was an accident** (§9). Once both sides of the split hold strong records, the defect is δ(F) ≈ (c − 1/c)/(2 ln 2)·(1/G_F + 1/G_F̄) bits, with c = cosh 2r and G the record strength on each side. Here c − 1/c is exactly the variance of the reference's x-quadrature that the system explains. This is the Gaussian counterpart of v7's Proposition 2, with one term per side of the partition. The registered "200 r² law" was killed: the limit divided by r² is U-shaped in r, and finite-G corrections happened to flatten it between r = 0.25 and 1.
10. **The defect has an exact closed form** (§10). δ(F) = φ(G_F) + φ(G_F̄), with φ(x) = f(√(c(c + x))) − f(√(1 + cx)). This is exactly S(Q|F), the reference's conditional entropy given the fragment, the Gaussian counterpart of v7's g(c_F). φ is decreasing and convex, so the balanced split is optimal and the window test is exact: φ(g²N/2) ≤ ε/2 for even N. The registered next-order correction, κ = c/2 + 1/(6c), comes out of the exact series.

---

## 1. The model

| | |
|---|---|
| Modes | Q (reference), S (system), E₁…E_N (environment); thermal case adds purifiers R₁…R_N |
| Quadratures | x = a + a†, p = −i(a − a†); vacuum covariance I; entropy f(ν) of symplectic eigenvalues ν ≥ 1 |
| Input | Two-mode squeezed vacuum on Q–S, c = cosh 2r. The Choi state's analogue; r = 0.5 unless stated |
| Record | QND gate per mode: x_Ej → x_Ej + g·x_S, p_S → p_S − g·p_Ej. The Gaussian which-path record; the pointer is x_Ej |

**Holding versus reading.** The two operations v7 §7.5 separates become two different pieces of linear algebra:

- **Holding F coherently.** δ(F) = I(Q:S|F) uses the entropies of sub-blocks of the covariance matrix. No conditioning occurs.
- **Reading F.** Homodyne or heterodyne detection of F leaves Q–S with covariance V_QS − C·(V_F,read + noise)⁻¹·Cᵀ. That is a Schur complement. It does not depend on the outcome, which only shifts the mean. T(F) = I(Q:S) of this conditional state, with the complement traced.

**No null result.** In v7's qubit model only the all-zero readout can leave Q and S correlated, and §7.6 attributes the rise in T to it. Here every outcome conditions identically. The Fock-space check below confirms it: three different heterodyne outcomes give the same T to eight digits. This makes the model a direct control for v7's attribution.

## 2. Checks

| Check | Result |
|---|---|
| C1. Fock-space state vector (N = 1, r = 0.5, g = 0.4) vs covariance formulas | I(Q:S) = 1.66101108 both ways. T_het(E) = 1.78873785 at outcomes α = 0, 0.7 and −0.5+0.9i, and from the covariance. Max discrepancy 3.5×10⁻¹⁴ bits |
| C2. Collective-mode reduction vs full N = 6 covariance, random unequal couplings, 62 fragments | Worst 9.4×10⁻¹⁴ bits |
| C3. Duality: pure δ(F) = δ(F̄); thermal I(Q:S\|F) = I(Q:S\|F̄R) | Worst 1.3×10⁻¹³ and 1.7×10⁻¹³. Without R the thermal asymmetry reaches 0.426 bits |
| C4. Monitoring Beats Forgetting: Δ = S(ρ_QS) − χ_Q − χ_S for full fine-grained readouts (x, p, heterodyne; N = 1, 3) | Worst 1.2×10⁻¹⁴ bits |

C2 is what makes the model tractable. A fragment of any size behaves as a single mode with coupling √(Σg²), so δ depends only on the record strengths G_F = g²|F| and G_F̄ = g²|F̄|.

## 3. The lines

### G1. Reading raises the residual at weak coupling, with no null result: holds

**Registered.** N = 1, pointer readout. Δ > 0 at g = 10⁻³ and 10⁻⁴, and Δ/(g²·log₂(1/g²)) within 15% of cosh(2r)/4 = 0.3858 at both, closer at 10⁻⁴. The reasoning was registered with the line: S(ρ_QS) = f(√(1 + g²c)) carries the only g²·log term, and χ_Q, χ_S are O(g²).

| g | Δ (bits) | Δ / (g² log₂ 1/g²) | vs 0.3858 |
|---|---|---|---|
| 10⁻³ | +6.68×10⁻⁶ | 0.3352 | −13.1% |
| 10⁻⁴ | +9.24×10⁻⁸ | 0.3478 | −9.8% |

**The gap is the next order, not a miss.** (0.3858 − ratio)·log₂(1/g²) is 1.0082 at both g = 10⁻³ and 10⁻⁴, so a single O(g²) term explains both points. Expanding:

- S(ρ_QS) adds (c/4)·log₂(4e/c)·g² = **+1.087 g²**.
- The readout's Holevo information about each side is χ_Q = **0.769 g²** and χ_S = **1.326 g²** (measured at g = 10⁻³; unchanged at 10⁻², slightly lower at 10⁻¹).
- Total: 1.0867 − 0.769 − 1.326 = **−1.0083 g²**, against the fitted 1.0082. The two-term formula reproduces Δ to 1.9×10⁻⁵ (g = 10⁻³) and 1.4×10⁻⁵ (g = 10⁻⁴) relative.

**Reading.** Forgetting a nearly pure state costs an entropy that goes like ε·log(1/ε). Reading the environment avoids that cost. What it gives up, the information the readout carries about Q and about S separately, is only of order ε. That is the whole mechanism, and it needs no rare outcome.

This is what Monitoring Beats Forgetting's readout-universal law predicts. That theorem was proved for finite-dimensional instruments of the form K₀ = √(I − εG), Kⱼ = √ε·Lⱼ, which have a dominant no-click outcome. The Gaussian QND record has unbounded operators and a continuous family of outcomes, none of them dominant. The same law holds there.

### G2. One sign change: holds

Over 400 log-spaced couplings in [10⁻³, 10], the pointer Δ changes sign exactly once, at **g ≈ 0.521**. At g = 10 it is −0.912, approaching the registered strong-coupling limit −f(cosh 2r) = −0.951. Reading helps below g ≈ 0.52 and hurts above, the same shape as the qubit Z readout in Monitoring Beats Forgetting.

### G3. The p-quadrature eraser attains the maximum: killed

**Registered.** Δ_er = S(ρ_QS) at every g, because p_E is independent of Q and S.

**What happened.** The worst gap is 3.14 bits. The registered reasoning missed something: after the gate, p_E is unchanged but p_S′ = p_S − g·p_E, so reading p_E reads S's back-action kick. χ_Q = 0 as expected, but χ_S > 0:

| g | Δ_er | S(ρ_QS) | χ_S | Pointer Δ | Heterodyne Δ |
|---|---|---|---|---|---|
| 0.001 | +8.22×10⁻⁶ | 8.78×10⁻⁶ | 5.57×10⁻⁷ | +6.68×10⁻⁶ | +7.45×10⁻⁶ |
| 0.1 | +0.0308 | 0.0364 | 0.0055 | +0.0156 | +0.0232 |
| 0.5 | +0.316 | 0.443 | 0.127 | +0.0067 | +0.145 |
| 1 | +0.597 | 1.0075 | 0.411 | −0.199 | +0.076 |
| 3 | +0.886 | 2.374 | 1.488 | −0.703 | −0.512 |

**What survives** (diagnostic D2, not registered). Among all single-quadrature readouts x·cos φ + p·sin φ, the best at every coupling tested is φ = 90°, the p readout. It is positive at every g, but it never reaches S(ρ_QS).

Monitoring Beats Forgetting's statement that the eraser attains Δ = S(ρ_QS) at every coupling is therefore a property of the controlled-record qubit model, not of records generally. In the qubit model the eraser readout carries no information about either marginal. A Gaussian QND record's conjugate quadrature is the back-action channel, so it always does.

### G4. Cotton damping as a noisy reader: snaps

**Exact identity (reported, not scored).** For a single-mode fragment, noisy x-homodyne with added variance η gives exactly V_QS − γ·CCᵀ/V_xx with γ = V_xx/(V_xx + η) = 0.6604 in the test case, with zero error. Cotton's damping parameter is the reliability of a noisy reader.

**Registered.** Δ_η is monotone in η, from Δ_hom to 0, at each listed g.

| g | η = 0 | 0.1 | 0.3 | 1 | 3 | 10 | 100 | |
|---|---|---|---|---|---|---|---|---|
| 0.03 | +0.0026 | +0.0023 | +0.0018 | +0.0011 | +0.0005 | +0.0002 | +0.0000 | monotone |
| 0.1 | +0.0156 | +0.0130 | +0.0102 | +0.0059 | +0.0028 | +0.0010 | +0.0001 | monotone |
| 0.3 | +0.0382 | +0.0255 | +0.0152 | +0.0046 | +0.0005 | −0.0002 | −0.0000 | **not** |
| 1 | −0.1986 | −0.2316 | −0.2393 | −0.2063 | −0.1315 | −0.0564 | −0.0067 | **not** |
| 3 | −0.7029 | −0.7317 | −0.7301 | −0.6839 | −0.5644 | −0.3535 | −0.0628 | **not** |

At g = 1, a reader with noise η = 0.3 does worse than both a perfect reader (−0.199) and no reader at all (0). At g = 0.3 a noisy reader crosses zero, so damping can flip the sign.

**The parallel with Cotton holds where I didn't expect it to.** skfolio's implementation of Schur complementary allocation caps γ at the point where portfolio variance stops falling, because portfolio variance need not keep falling as γ rises when the covariance is ill-conditioned. The PFQM version has the same feature: partial trust in a record can be worse than either trusting it fully or ignoring it.

### G5. Screening windows in a pure Gaussian environment: holds

ε = 0.05 bits. N\* is the smallest N with any fragment size 1 ≤ k ≤ N−1 having δ ≤ ε.

| Quantity | Value |
|---|---|
| N\* at g = 0.1, r = 0.5 | **4,990**; window k = 2,484–2,506 |
| δ at k = 1, N/4, N/2 | 0.933, 0.065, 0.0500 bits |
| Symmetry δ(k) = δ(N−k); unimodality; argmin | 9×10⁻¹³; unimodal; k = 2,495 |
| N\*·g² at g = 0.1 and 0.05 | **49.90** and **49.90** (N\* = 19,960) |
| N\* at r = 0.25, 0.5, 1.0 (g = 0.1) | 1,250, 4,990, 19,794 |

G5a, G5b and G5c all hold. G5b holds more strongly than registered. Because δ depends on g only through g²|F| (C2), N\*·g² is a constant at every coupling, up to integer rounding, not just in a weak-coupling limit. That was already implied by C2, which I hadn't worked through when I registered.

**A dependence the qubit model cannot show** (diagnostic D4). The qubit model has no input energy. Here the threshold scales with the input's entanglement:

| r | 0.0625 | 0.125 | 0.25 | 0.5 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|
| N\*·g² | 0.07 | 2.32 | 12.50 | 49.90 | 197.9 | 565.2 | 1,547 |
| N\*·g²/r² | 18.9 | 148.5 | **199.9** | **199.6** | **197.9** | 251.2 | 386.7 |

Over r from 0.25 to 1, N\* ≈ 200 r²/g² to within about 1%. Below that range the starting correlation approaches ε itself (0.074 bits at r = 0.0625). Above it, the requirement grows faster. I have no derivation of the plateau; it is an observation, not a law.

**Scale.** A balanced split needs record strength g²|F| ≈ 25 on each side at r = 0.5. A continuous-variable record has finite resolution, so the environment has to resolve x_S finely enough that what remains of the Q–S correlation is below ε. Mode counts in the thousands at g = 0.1 are what that costs.

### G6. Thermal environments (Q10.10): direction and tilt hold; size snaps

r = 0.5, g = 0.1.

| n̄ | N\* | Window k | N/2 | N\*/N\*(0) | Registered heuristic h | 2n̄+1 |
|---|---|---|---|---|---|---|
| 0 | 4,990 | 2,484–2,506 | 2,495 | 1.000 | 1.000 | 1 |
| 0.5 | 11,726 | 8,790–8,869 | 5,863 | 2.350 | 1.250 | 2 |
| 1 | 16,095 | 13,236–13,327 | 8,047.5 | 3.225 | 1.667 | 3 |
| 2 | 24,195 | 21,454–21,526 | 12,097.5 | 4.849 | 2.600 | 5 |

- **G6a holds.** N\* rises with n̄. v7 said the direction "does not follow automatically"; in this model it is up.
- **G6b holds.** For n̄ ≥ 0.5 the whole window lies above N/2, so the screening fragment must be the larger side.
- **G6c snaps.** The ratio tracks 2n̄+1 (within 18%), not my heuristic h.

**Why the heuristic failed** (diagnostics D3, D6). The registered argument was that the fragment must resolve x_S through thermal noise, while the complement's larger thermal kicks would scramble p more cheaply, so the complement could shrink. The first half is right. The second is not: the complement's requirement barely moves.

| n̄ | 0 | 0.02 | 0.05 | 0.1 | 0.2 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|---|
| N\* | 4,990 | 5,616 | 6,286 | 7,173 | 8,568 | 11,726 | 16,095 | 24,195 |
| Fragment strength g²k | 24.9 | 30.0 | 35.6 | 43.5 | 56.7 | 88.3 | 132.8 | 214.9 |
| Complement strength g²(N−k) | 24.9 | 26.2 | 27.2 | 28.2 | 28.9 | 29.0 | 28.1 | 27.1 |
| Fragment ÷ (2n̄+1) | 24.9 | 28.8 | 32.4 | 36.3 | 40.5 | 44.1 | 44.3 | 43.0 |

Two things stand out.

- **Purity is expensive to lose.** At n̄ = 0.02, a fiftieth of a thermal photon per mode, N\* is already 12.5% larger. The fragment's requirement per unit of noise climbs from 25 to about 44 by n̄ = 0.5 and then holds.
- **The complement is not relieved.** Its requirement stays at 26–29 throughout. So the bound is roughly N\*·g² ≈ 44(2n̄+1) + 28 once n̄ ≳ 0.5, which reproduces the measured ratios.

### G7. Nested readout: the letter holds, the claim behind it does not

**Registered.** Reading one more mode raises T somewhere, and only at weak coupling. The kill conditions were no rises for N ≥ 2, or rises interleaved with non-rises along g.

1,167 of 1,200 cells show a rise, at every N from 1 to 20. Neither kill condition is met. But "only at weak coupling" fails: the boundary is g\* = 0.526 at N = 1 and 0.854 at N = 2, and from N = 3 on there is a rise at every coupling up to g = 3. In the qubit model the band narrows as N grows (v7 Fig. 6); here it widens.

**Where the strong-coupling rises are** (diagnostic D5, N = 10):

| g | T(k) for k = 0 … 10 | Rising steps |
|---|---|---|
| 0.05 | 1.839 → 1.865, rising throughout | all |
| 0.5 | 1.144 0.995 0.896 0.826 0.774 0.736 0.708 0.689 0.680 **0.683 0.719** | last two |
| 3 | 0.958 0.164 0.101 0.075 0.062 0.053 0.048 0.044 0.041 0.041 **0.050** | last one |

At strong coupling T falls, then rises when the final mode is read. A continuous-variable record never fully resolves x_S, so after full readout Q and S are left in a pure but still entangled state. With one mode unread, that last mode's back-action keeps them mixed. Reading it removes the last source of mixing. This is G1's mechanism again, acting at the end of the sequence instead of at weak coupling. The qubit model hides it because its ideal records leave nothing entangled once everything is read.

**Split.** Held: rises occur at every N, in a clean low-coupling interval for N ≤ 2. Snapped: "only at weak coupling" for N ≥ 3.

## 4. Scorecard

| Line | Claim | Outcome |
|---|---|---|
| C1–C4 | Fock check, collective reduction, duality, MBF decomposition | **Pass** (worst 1.7×10⁻¹³) |
| G1 | Δ > 0 at weak coupling with no null result; coefficient cosh(2r)/4 within 15% | **Holds** (−13.1%, −9.8%; with second order, exact to 2×10⁻⁵) |
| G2 | One sign change in g | **Holds** (g ≈ 0.521) |
| G3 | p-eraser attains Δ = S(ρ_QS) | **Killed** (χ_S > 0; gap up to 3.14 bits) |
| G4 | Noisy reader monotone in η | **Snaps** at g ≥ 0.3; damping identity exact |
| G5 | Symmetric unimodal δ; N\*g² constant; N\* rises with r | **Holds** (N\*g² = 49.90 exactly) |
| G6 | Thermal: N\* rises; window above N/2; ratio ≈ h(n̄) | **a, b hold; c snaps** (ratio ≈ 2n̄+1) |
| G7 | Nested rises, only at weak coupling | **Split** (rises everywhere for N ≥ 3) |

## 5. What this changes

**v7 §7.6 and Q10.11.** "Reading increases the residual dependence … the mechanism is the null result" should be narrowed. The null result is how the qubit model avoids forgetting a nearly pure state, but it is not required for the rise. A model with no null outcome shows the same rise, with the leading term set entirely by the entropy of the forgotten state. Q10.11 asked whether the rise region coincides with null-result dominance. In the Gaussian model the rise exists without any null result, so null-result dominance is not necessary.

**Monitoring Beats Forgetting §§1, 4.** The readout-universal weak-coupling law extends, numerically, to an infinite-dimensional instrument with no dominant outcome. The eraser maximum Δ = S(ρ_QS) does not extend: no single-quadrature Gaussian readout attains it.

**v7 Q10.9 and Q10.10.** For a physically standard environment model:

- Screening windows exist.
- Their threshold is exactly N\*·g² = const.
- The threshold grows with the input's entanglement (≈ 200 r² over the mid range).
- Thermal noise raises the threshold, steeply near purity.
- Thermal noise breaks the window's symmetry so the screening fragment must be the larger part.

**The Cotton link, stated precisely.** A damped Schur complement is what a noisy reader holds, with damping equal to the reader's reliability. That much is an identity. The portfolio intuition that more trust moves you smoothly from one extreme to the other is false here, as skfolio's γ cap already concedes for portfolios.

## Sounding report

**Promoted to shore**
- Reading a Gaussian fragment is an outcome-independent Schur complement (C1: three outcomes, eight digits).
- Δ = (c/4)g²[log₂(1/g²) + log₂(4e/c)] − (χ′_Q + χ′_S)g² at weak coupling, with no null result (G1).
- A noisy single-mode reader is a damped Schur complement with γ = V_xx/(V_xx + η) (G4 identity).
- N\*·g² is coupling-independent; 49.90 at r = 0.5 (G5).
- Thermal environments raise N\* and push the window above N/2 (G6a, b).

**Stumps** (pruned; do not regrow)
- *The conjugate-quadrature readout is an eraser with χ_Q = χ_S = 0.* Snapped: it reads the back-action (G3). Cascade: the Gaussian model has no readout attaining MBF's maximum among the ones tested.
- *Damping interpolates monotonically between reading and forgetting.* Snapped at g ≥ 0.3 (G4).
- *Thermal kicks relieve the complement.* Snapped: the complement's requirement stays at 26–29 (G6c, D6).

**Splits**
- G7. Held: nested rises at every N. Snapped: confinement to weak coupling for N ≥ 3. Refined: strong-coupling rises sit at the last read step.

**Redrawn map**
- *Shore:* everything promoted above. The null result is not necessary for the rise.
- *Shallows:* the 200 r² plateau (observed, not derived). Whether any Gaussian readout, single-mode or multimode, reaches Δ = S(ρ_QS).
- *Deeps:* the time-dependent version (v7 Q10.2), where continuous monitoring makes the Schur complement a Riccati equation and records accumulate as a Kalman filter.
- *Snags:* every result here uses QND records. A beam-splitter (loss) environment records x and p together and could change G3, G5 and G6.

**Next throws**
1. Derive the second-order χ′ coefficients in closed form, and the 200 r² plateau, or show it is a numerical coincidence.
2. ~~Repeat G5–G6 with a beam-splitter environment.~~ Done for the pure case in §6; thermal loss remains.
3. Continuous monitoring (Q10.2): register the Riccati version of the screening window before solving it.
4. Return to the prediction field. Part XVII's Schur residual is the finance version of reading versus holding. If the floor lives in the spanned part, it should behave like G6's complement: barely moved by how noisy the field is.

**Throwing bias observed.** Both kills came from reasoning by analogy to the qubit model: the eraser's independence and the complement's relief. Both failed for the same reason. A continuous-variable record's back-action carries information, and in a qubit model it does not.


---

## 6. Addendum B: a photon-loss environment (registered)

*Predictions `claude/predictions_gauss_b.md` (SHA-256 `e6667fa8625bcf96…`, frozen 08:48 UTC before any loss code existed). Script `claude/loss_records.py`.*

**Why this environment.** The QND record copies one quadrature, x_S, into every mode, so it has a pointer basis. A beam splitter instead mixes S into each environment mode, x and p alike. S keeps a fraction η of its light, and fragment F holds a share w_F of what was lost. Because of the no-cloning theorem, the fragments hold *shares*, not copies. Photon loss is also the most common real environment for optical modes.

**B0. Reduction (check): passes.** Any sequence of beam splitters reduces to three numbers: what S keeps (η), F's share, and the complement's share. The three-mode model matches the full six-mode calculation on all 62 fragments, vacuum and thermal, to 1.3×10⁻¹³ bits. The number of modes therefore never matters under loss, only how the lost light is divided.

### B1. A general bound: no screening while entanglement is distillable — holds

δ(F) = I(Q:S|F) is the conditional mutual information of one particular extension of ρ_QS. Squashed entanglement is half the smallest such value over all extensions. It is at least the distillable entanglement (Christandl and Winter 2004), which is at least the coherent information (the hashing bound, Devetak and Winter 2005). So for every fragment of every environment:

> **δ(F) ≥ 2·max(I(Q⟩S), I(S⟩Q), 0)**

The proof is immediate from known results. The independent audit (§7) gave a more elementary one, from strong subadditivity alone. What it adds to PFQM is a criterion: **a fragment can screen only after Q and S have lost their distillable entanglement.** v7's screening condition asks both sides of the partition to hold a record. This says something earlier must happen first.

| Check | Result |
|---|---|
| Fragment evaluations (QND and loss; vacuum and n̄ = 0.7; r ∈ {0.25, 0.5, 1}; three coupling scales; all fragments including empty and full) | 2,304 |
| Violations | **0** |
| Cases with a positive bound; median gap | 1,728; 0.278 bits |
| Tightest case in my search | Loss, r = 0.25, \|F\| = 3: δ = 0.2287 against bound 0.1966 (gap 0.032 bits) |
| Tightest case in the independent audit (§7) | δ/bound = **1.00001**: the bound is essentially attainable |

At the QND model's screening window (g = 0.1, N = 4,990, balanced split), 2·I_c = 0.025. The distillable entanglement is nearly gone, as the bound requires, yet I(Q:S) with the environment traced is still **0.964 bits**. QND decoherence destroys the entanglement and leaves a classical correlation, which the records then hold.

### B2. Loss cannot screen while S keeps half its light — holds

m(η) is the smallest defect over every way of dividing the lost light, with S keeping η.

| η | 0.5 | 0.6 | 0.75 | 0.9 | 1.0 |
|---|---|---|---|---|---|
| m(η), bits | **0.850** | 1.030 | 1.316 | 1.634 | 1.903 |
| Best F share of the lost light | 0.5 | 0.5 | 0.5 | 0.5 | 0 |
| I(Q:S′), environment traced | 0.951 | 1.118 | 1.376 | 1.660 | 1.903 |
| 2·I_c (the B1 bound) | 0.703 | 0.877 | 1.174 | 1.541 | 1.903 |

Over 41 values of η ∈ [0.5, 1], the smallest defect is 0.850 bits, seventeen times ε. The best division is always the balanced one, as duality requires.

### B3. Is loss screening record-free? — snaps, informatively

**Registered.** η\*_any (some division screens) within a factor 1.25 of η\*_∅ (S drained enough that even holding nothing screens).

**Measured.** η\*_any = **0.030** and η\*_∅ = **0.016**, a ratio of 1.88. Holding half the lost light does help: it lets screening start when S keeps 3.0% of its light instead of 1.6%. My claim that fragments buy almost nothing is wrong by this measure.

**What survives is the contrast with QND.** Both thresholds are near-total absorption.

| | Loss, at η = 0.02 | QND, at its window |
|---|---|---|
| Best δ(F) | 0.033 | 0.050 |
| I(Q:S) if the environment is forgotten | **0.061** | **0.964** |

A QND environment screens while the system still carries nearly a bit of correlation with its past, and the records hold the matching copy. A loss environment screens only once almost nothing is left in S to screen. These are v7's two cases: screening with a record, and §6.2's replacement channel, where screening needs no record at all.

### B4. Readout under loss — all three parts hold

N = 1, loss ε_L = 1 − η.

| ε_L | Δ_hom | Δ_het | S(ρ_QS) | χ_Q (homodyne) |
|---|---|---|---|---|
| 10⁻⁴ | +3.5773×10⁻⁴ | +3.5773×10⁻⁴ | 4.511×10⁻⁴ | 7.690×10⁻⁵ |
| 10⁻³ | +2.6755×10⁻³ | +2.6754×10⁻³ | 3.609×10⁻³ | 7.690×10⁻⁴ |
| 0.01 | +0.01775 | +0.01775 | 0.02707 | 7.691×10⁻³ |
| 0.1 | +0.0890 | +0.0883 | 0.1810 | 0.0770 |
| 0.5 | +0.1561 | +0.1460 | 0.5997 | 0.398 |

- **(a) Phase covariance.** Δ is the same for every quadrature angle to 5.7×10⁻¹⁴. Loss has no pointer basis, so no readout angle is special.
- **(b) The weak-coupling law again.** Δ_hom/(ε_L·log₂(1/ε_L)) = 0.2685 at 10⁻³ and 0.2692 at 10⁻⁴, against the registered sinh²r = 0.2715: within 1.1% and 0.9%. This is a second Gaussian channel, with no null outcome, where reading beats forgetting by the entropy of the forgotten state.
- **(c) No readout reaches the maximum.** Every reading of E also reads Q, so χ_Q > 0. The G3 kill generalises: in both Gaussian environments tested, the controlled-record model's eraser maximum is not attained.

**An unregistered regularity.** The cost of reading, χ_Q, has coefficient 0.769 per unit coupling in both environments: 0.769·g² for QND and 0.769·ε_L for loss. To first order both readouts are a weak measurement of x_S, so they cost Q the same. What separates the environments is the entropy of what is forgotten: (cosh 2r/4) per unit coupling for QND (0.386 at r = 0.5) and sinh²r for loss (0.272). On this reading, the gain from reading measures how much forgetting would have cost, not how much the reading teaches.

### Scorecard, addendum B

| Line | Claim | Outcome |
|---|---|---|
| B0 | Loss reduces to (η, w_F, w_F̄) | **Pass** (1.3×10⁻¹³) |
| B1 | δ(F) ≥ 2·max(I_c, 0) | **Holds** (0 violations in 2,304; audit: 0 in 17,118, tight to 1.00001) |
| B2 | No loss window while η ≥ 0.5 | **Holds** (smallest defect 0.850 bits) |
| B3 | Fragments buy ≤ 25% over draining | **Snaps** (η\* ratio 1.88); the record/no-record contrast with QND survives |
| B4 | Phase covariance; weak-loss law; no maximum | **Holds** (5.7×10⁻¹⁴; within 1.1%; χ_Q > 0) |

**Corrections and additions.**
- **v7 §6 screening condition.** Add the B1 bound as a necessary condition. A fragment ε-screens only if 2·max(I(Q⟩S), I(S⟩Q)) ≤ ε. Equivalently, screening requires the distillable entanglement between input and output to be essentially gone, whatever the fragment holds.
- **v7 Q10.9.** For optical environments, loss and dephasing are different in kind. Dephasing (QND) screens with records and leaves classical correlation behind. Loss screens only near total absorption and leaves almost nothing. A real optical environment is usually both, so where it lands depends on the ratio.
- **The throwing bias recurred.** B3 assumed fragments would add nothing because loss makes no copies. A share of the lost light still carries information, and conditioning on it helps.


---

## 7. Independent audit

*A separate Claude agent rebuilt the model from the written definitions alone. It did not see my code, my predictions or any of my numbers, so it could disagree. Its code is its own.*

| Quantity | This note | Audit |
|---|---|---|
| G1: Δ at g = 10⁻³, ratio | +6.6808×10⁻⁶, 0.3352 | 6.681×10⁻⁶, 0.3352 |
| G1: Δ at g = 10⁻⁴, ratio | +9.2438×10⁻⁸, 0.3478 | 9.244×10⁻⁸, 0.3478 |
| G1: limit of the ratio | cosh(2r)/4 = 0.3858 (second-order fit) | 0.3858 (fit in 1/ln) |
| G2: sign change | g ≈ 0.521 (400-point grid) | g = 0.5232 |
| G5: N\*, window, N\*·g² (r = 0.5) | 4,990; k 2,484–2,506; 49.90 | 4,990; k 2,484–2,506; 49.90 |
| G5: N\* at r = 0.25, 1.0 | 1,250; 19,794 | 1,250; 19,794 |
| G6: N\*, window (n̄ = 0.5) | 11,726; k 8,790–8,869 | 11,726; k 8,790–8,869 |
| B3: η\*_any, η\*_∅ | 0.0300, 0.0160 | 0.03004, 0.01597 |
| B4: weak-loss ratio at 10⁻³, 10⁻⁴ | 0.2685, 0.2692 | 0.2685, 0.2692 (limit 0.2715) |
| B1: violations | 0 in 2,304 | 0 in 17,118 (800 random instances, including mixed chains) |

Every number matches. The audit also contributed three things this note did not have.

1. **An elementary proof of the B1 bound.** Purify everything with a register T so that Q, S, F, T is pure. Then δ(F) = S(Q|F) + S(Q|T). Purity gives S(Q|F) = −S(Q|ST), and strong subadditivity gives S(Q|ST) ≤ S(Q|S). So S(Q|F) ≥ I(Q⟩S), and the same holds for T. Hence δ(F) ≥ 2·I(Q⟩S), and symmetrically for I(S⟩Q). No squashed-entanglement machinery is needed.
2. **The bound is nearly tight.** My search reported the tightest gap as 0.032 bits. Over a wider random set the audit found δ/bound = 1.00001. That 0.032 reflected where I looked, not the bound.
3. **The weak-coupling ratios have not converged at the registered couplings.** The audit took QND one decade further: the ratio is 0.3554 at g = 10⁻⁵, still climbing toward 0.3858 like 1/ln(1/g²). G1's "within 15%" passes, but 0.335 and 0.348 are not the constant. The note says this in G1. Unregistered, it found the heterodyne ratio is 0.3738 and 0.3768 at the same two couplings.


---

## 8. Addendum C: between record and emptying (registered)

*Predictions `claude/predictions_gauss_c.md` (SHA-256 `01a56579e9f03f95…`), written before any code for this model existed and frozen at 09:11 UTC. That was after the §7 audit returned; the audit covered only addenda A and B. Script `claude/mixed_records.py`.*

**The model.** S meets fresh environment modes one at a time, a collisional environment. Each collision is generated by H = (g/2)(x_S·p_E − λ·p_S·x_E) with g = 0.3. At λ = 0 the collision is the QND record of §§1–5; at λ = 1 it is the beam splitter of §6. For small g each collision copies x_S with strength g² and removes a fraction of about λg² of S's light. So λ is the ratio of loss to dephasing, which is the number a physical optical environment would supply.

**What is not exact here.** Once λ ≠ 0 the collisions no longer commute, so the minimum over all fragments cannot be computed. I minimised over a stated family: the odd collisions, the even collisions, and the first k collisions for 25 values of k. N\* is therefore an upper bound on the true first window. The odd and even halves are each other's complement in a pure state, so by duality they tie exactly; the audit pointed this out.

**X0 and X5 (checks): pass.** Every collision map is symplectic (error 1×10⁻¹⁶). λ = 0 and λ = 1 reproduce the QND and loss reductions on all 62 fragments of N = 6 (4×10⁻¹⁴ and 1×10⁻¹³). The bound of §6 holds on all 7,185 fragment evaluations.

### The threshold across the continuum

r = 0.5, ε = 0.05 bits. I_tr is the Q–S mutual information with the whole environment forgotten, at the first window: how much correlation S still carries when the environment first screens.

| λ | N\* | N\*·g² | I_tr (bits) | 2·I_c | Type |
|---|---|---|---|---|---|
| 0 | 555 | 49.95 | 0.964 | 0.025 | record |
| 0.01 | 534 | 48.06 | 0.958 | 0.013 | record |
| 0.02 | 487 | 43.83 | 0.943 | 0 | record |
| 0.03 | 438 | 39.42 | 0.918 | 0 | record |
| 0.05 | 358 | 32.22 | 0.847 | 0 | record |
| 0.07 | 303 | 27.27 | 0.761 | 0 | record |
| 0.1 | 246 | 22.14 | 0.635 | 0 | record |
| 0.15 | 189 | 17.01 | 0.468 | 0 | between |
| 0.2 | 154 | 13.86 | 0.356 | 0 | between |
| 0.3 | 114 | 10.26 | 0.225 | 0 | between |
| 0.5 | 74 | 6.66 | 0.129 | 0.023 | emptying |
| 1 | 39 | 3.51 | 0.082 | 0.035 | emptying |

At every λ, no N in the six values just below N\* has a window. At λ = 1 the threshold N\* = 39 means S keeps cos²(0.3)³⁹ = 0.028 of its light, consistent with §6's η\* = 0.030.

**The blind audit agrees.** The auditor computed λ = 0.03, 0.07 and 0.15 from the definitions alone and got N\* = 438, 303 and 189, with I_tr = 0.9180, 0.7606 and 0.4678. Its closest call was λ = 0.03, where N = 437 misses ε by 1.9×10⁻⁶.

### Scoring

| Line | Registered | Outcome |
|---|---|---|
| X1 | λ = 0: N\*g² within 2% of 49.9 and I_tr ≥ 0.9; λ = 1: I_tr ≤ 0.1 | **Holds** (49.95, 0.964; 0.082) |
| X2 | λ_c (largest record-type λ) in [0.03, 0.15]; estimate 0.07 | **Holds** (λ_c = 0.1) |
| X3 | I_tr drops from ≥ 0.5 to ≤ 0.2 within two adjacent grid steps | **Snaps** (three points in between: 0.15, 0.2, 0.3) |
| X4 | N\* non-increasing in λ | **Holds** (no rise anywhere) |

### Reading

**No phase transition.** Screening with a record and screening by emptying are the two ends of one smooth curve. The correlation S keeps at the first window falls steadily as loss rises: 0.96, 0.85, 0.64, 0.47, 0.23, 0.08 bits at λ = 0, 0.05, 0.1, 0.15, 0.3, 1. The registered sharp switch was wrong. v7's two cases, screening with a record and §6.2's replacement channel, are therefore idealisations of the ends, and a real environment is a mixture with a definite position between them.

**Where a real environment sits.** The registered crossover estimate compared the two thresholds: records need total strength G ≈ 50, and draining needs λG ≈ ln(1/0.03) ≈ 3.5, so λ_c ≈ 0.07. The measured value is 0.1. As a rule of thumb, **an optical environment screens by keeping records only if its loss rate is below about a tenth of its dephasing rate.** Above that, most of what screening achieves comes from S having been emptied.

**Loss always helps reach a window** (X4): it drains S as it attenuates the later records, and the draining wins. The two mechanisms combine almost, but not quite, like parallel rates. A harmonic combination 1/(1/49.95 + λ/3.51) underestimates the measured N\*·g² by 7–13% across the whole range, so each mechanism slightly gets in the other's way. That is an unregistered observation.

**Resolved (12 October, `claude/loose_ends.py`, unregistered).** Each collision multiplies S's x-signal by exactly cos(g√λ) and writes a record of strength sin²(g√λ)/λ into the new mode. So collision j's record is weaker than the first by cos^{2(j−1)}(g√λ), and **the total record strength a mixed environment can ever write is capped at sin²(g√λ)/(λ·(1 − cos²(g√λ))) = 1/λ**. At the first window the environment has already used 89% of that capacity at λ = 0.1, and 92–97% for λ ≥ 0.15. That is why windows stop being record-type near λ = 0.1: beyond it, no further records can be written, and screening must come from draining. The gap from the harmonic heuristic peaks (+12.7%, +12.6%) at λ = 0.02–0.03, where the capacity (50, 33) is comparable to the pure-record requirement (49.95). Part of the 7–13% is the heuristic's own fault: it gives 3.28 at λ = 1 against the exact 3.51.

**The fragment family is exact at both ends.** At λ = 0, N\* = 555 is the exact integer threshold (49.90/0.09 = 554.4). At λ = 1, cos²(0.3)^N first falls below the audited η\* = 0.03004 at N = 39. Only the intermediate thresholds are upper bounds.

**The bound at the windows.** 2·I_c is zero across the record-type and intermediate windows, and small but positive (0.023, 0.035) at the emptying-type windows at λ = 0.5 and 1. There the bound of §6 does real work: the window opens only once the distillable entanglement left in Q–S is below ε.

**Next throws.**
1. Place a named physical system on this curve: a cavity or an optical fibre with measured dephasing and loss rates. That is v7 Q10.9 with a real number attached.
2. Lift the fragment-family restriction for small N by exhaustive search, to bound how much N\* overstates the true first window.
3. ~~Derive the 200 r² plateau.~~ Done in §9: it is an accident, and the law underneath is δ ≈ (c − 1/c)(1/G_F + 1/G_F̄)/(2 ln 2). ~~The 7–13% sub-additivity.~~ Explained above by the 1/λ record capacity.


---

## 9. Addendum D: the large-record law, and why the 200 r² plateau was an accident (registered)

*Predictions `claude/predictions_gauss_d.md` (SHA-256 `12f0e66d…`, frozen 11:17 UTC before any of the values below was computed). One line was rewritten before freezing: a first draft of D4 was already contradicted by known data, and the file says so.*

**The question.** §3 found N\*·g² ≈ 200 r² for r between 0.25 and 1, with no derivation. Since the balanced defect reaches ε at per-side strength G\* ≈ 5r²/ε, I registered that δ_bal(G) ≈ K·r²/G at large G, with one constant K for every r.

**What came out.** G·δ_bal(G, r) at the balanced split:

| r | G = 10² | 10³ | 10⁴ | 10⁵ | A(r)/r² |
|---|---|---|---|---|---|
| 0.125 | 0.08866 | 0.08920 | 0.08925 | 0.08926 | 5.71 |
| 0.25 | 0.34496 | 0.34716 | 0.34739 | 0.34741 | 5.56 |
| 0.5 | 1.2800 | 1.2901 | 1.2911 | 1.2913 | 5.17 |
| 1.0 | 4.9494 | 5.0345 | 5.0433 | 5.0442 | 5.04 |
| 1.5 | 13.700 | 14.309 | 14.374 | 14.381 | 6.39 |
| 2.0 | 34.784 | 38.817 | 39.291 | 39.340 | 9.84 |

| Line | Registered | Outcome |
|---|---|---|
| D1 | G·δ_bal converges (change < 1% from G = 10⁵ to 10⁶) | **Holds** (largest change 0.77%, at r = 0.125, where G = 10⁶ is at the numerical floor) |
| D2 | A(r)/r² constant within 2% across six r | **Killed** (spread 95%: U-shaped, minimum near r = 1) |
| D3 | K within 5% of 5.0 bits | **Snaps** (mean 6.30 at G = 10⁶; exact limit mean 6.285, §10) |
| D4 | Plateau within 5% of 200 iff G\*/cosh²(2r) ≥ 4, tested on four new r | **Snaps** (r = 1.25 is 8.3% off with ratio 4.50; r = 0.375, 0.75 and 1.75 classified correctly) |

So there is no r² law. Between r = 0.25 and 1 the asymptotic value A(r)/r² changes by about 10% (5.56 to 5.04), and the finite-G corrections at the threshold happened to cancel most of that. N\*·g²/r² came out flat (199.9, 199.6, 197.9) by coincidence. Outside that range nothing cancels.

### The law underneath (found after scoring; not registered)

The limits fit **A(r) = log₂e · sinh²(2r)/cosh(2r) = log₂e·(c − 1/c)**. Checks (`closed_form.py`):

| r | G·δ_bal / A(r) at G = 10², 10³, 10⁴, 10⁵ | (1 − ratio)·G |
|---|---|---|
| 0.05 | 0.99337, 0.99933, 0.99993, (numerical floor) | 0.66–0.67 |
| 0.5 | 0.99129, 0.99912, 0.99991, 1.00001 | 0.87–0.88 |
| 1.0 | 0.98121, 0.99808, 0.99981, 0.99998 | 1.88–1.92 |
| 2.0 | 0.88407, 0.98658, 0.99864, 0.99988 | 11.6–13.6 |
| 2.5 | 0.74798, 0.96463, 0.99631, 0.99963 | 25–37 |

At every r the ratio approaches 1 with a 1/G correction whose coefficient grows with r. The deviations at G = 10⁵ for small r are roundoff: δ is about 10⁻⁷ bits there, computed as a difference of entropies near 10 bits.

The same form holds when the two sides differ. δ(F) ≈ log₂e·(c − 1/c)·[1/(2G_F) + 1/(2G_F̄)], within 6×10⁻⁴ for six unequal splits at r = 0.5 and 1. So:

> **δ(F) ≈ (c − 1/c)/(2 ln 2) · (1/G_F + 1/G_F̄) bits**, for strong records on both sides.

**Why** (heuristic). c − 1/c is the variance of x_Q explained by x_S: Var(x_Q) = c and Var(x_Q|x_S) = 1/c. A fragment of strength G_F knows x_S up to a noise variance of about 1/G_F. Writing x_Q = (s/c)·x_S + noise of variance 1/c, the variance of x_Q given F is 1/c + (s/c)²/G_F. What x_S still says about x_Q beyond F's copy is therefore ½·ln[1 + (s²/c)/G_F] ≈ (c − 1/c)/(2G_F) nats, using s²/c = c − 1/c. Duality supplies the matching term for the complement. Each side contributes the classical correlation its record has not yet resolved.

**What it gives v7.** It is the continuous-variable counterpart of Proposition 2, δ(F) = g(c_F) + g(c_F̄) ≈ (c_F² + c_F̄²)/(2 ln 2) for qubits, with the residual overlap c_F² replaced by (c − 1/c)/G_F. The structure is the same: one term per side of the partition, each measuring how incompletely that side holds the record. The window criterion follows as for Corollary 3:

> balanced window iff N·g² ≥ 2(c − 1/c)/(ε ln 2), to leading order.

At r = 0.5 that gives 51.7; the exact threshold is 49.90, with the difference from the 1/G correction.

**A second instance of the throwing bias.** I treated a numerical coincidence across three points as a law, and registered a constant for it. A fourth and fifth r would have shown the U-shape for free.


---

## 10. Addendum E: the exact closed form (registered)

*Predictions `claude/predictions_gauss_e.md` (SHA-256 `8154a114…`), frozen at 01:56 UTC on 12 October before any symbolic work. E4's κ was a conjecture fitted by eye to §9's table, so E4 tests the exact series against a guess drawn from the same numbers, not against fresh data.*

**The derivation.** After the QND gates the covariance matrix has no x–p cross terms, so every symplectic eigenvalue is the square root of an eigenvalue of X·P (the x-block times the p-block). For the reference Q with a fragment of strength x, the 2×2 product has trace c² + 1 + cx and determinant c(c + x). Then 1 − trace + det = 0 identically, so **one eigenvalue is exactly 1**: Q–F is a pure mode times a thermal mode with ν = √(c(c + x)). The fragment alone has ν = √(1 + cx). The system with the fragment, S–F, has the same structure in the complement's strength. Using purity, S(QSF) = S(F̄), and the defect splits exactly:

> **δ(F) = φ(G_F) + φ(G_F̄), with φ(x) = f(√(c(c + x))) − f(√(1 + cx)) = S(Q|F)**

where f is the Gaussian entropy function and c = cosh 2r. The additive split is the general pure-state identity δ(F) = S(Q|F) + S(Q|F̄) that the auditor used in §7. What is new is that S(Q|F) has this closed form and depends on the fragment only through its record strength.

**The qubit counterpart.** In v7's controlled-rotation model, S(Q|F) = 1 − h((1 + c_F)/2) = g(c_F), which is Proposition 2. The two models have the same shape: one conditional entropy per side of the partition. The qubit overlap c_F becomes the Gaussian record strength G_F.

| | Qubit (v7 Prop. 2) | Gaussian (this note) |
|---|---|---|
| δ(F) | g(c_F) + g(c_F̄) | φ(G_F) + φ(G_F̄) |
| Per-side term | 1 − h((1 + c_F)/2) | f(√(c(c + G_F))) − f(√(1 + cG_F)) |
| Strong-record limit | c_F²/(2 ln 2) | (c − 1/c)/(2 G_F ln 2) |
| Convex, so balanced split optimal | yes (Cor. 3) | yes (checked numerically, r = 0.25–2) |

### Scoring

| Line | Registered | Outcome |
|---|---|---|
| E1 | Closed form matches covariance code within 10⁻¹¹ on 200 random points (kill above 10⁻⁹) | **Drags** by the letter: worst 4.95×10⁻¹⁰. At 50 digits the two agree to 4×10⁻⁴⁴. The error was in the double-precision covariance code, and the closed form in double precision is within 3×10⁻¹³ of the truth |
| E2 | ν_F = √(1 + cG_F); det X·P = c(c + G) for QF and SF | **Holds** (7.6×10⁻¹⁴), plus the unregistered exact unit eigenvalue |
| E3 | Leading term log₂e·(c − 1/c)/2·(1/G_F + 1/G_F̄) | **Holds** (exact series) |
| E4 | κ = c/2 + 1/(6c) | **Holds** (exact series gives (3c² + 1)/(6c)) |

The full expansion is:

> φ(x) = (c − 1/c)/(2x ln 2) · [1 − (3c² + 1)/(6c x) + O(1/x²)]

### Consequences

**The exact window.** φ is decreasing and convex in x (checked for r = 0.25, 0.5, 1 and 2), so as in Corollary 3 the balanced split is optimal. A window exists for even N exactly when φ(g²N/2) ≤ ε/2. To second order:

> N\*·g² ≈ 2(c − 1/c)/(ε ln 2) − (c + 1/(3c))

| r | Exact N\*g² | Second-order formula | Leading order only |
|---|---|---|---|
| 0.25 | 12.495 | 12.47 | 13.90 |
| 0.5 | 49.899 | 49.89 | 51.65 |
| 1.0 | 197.939 | 197.92 | 201.77 |

**§9, revisited.** The exact limit of G·δ_bal is log₂e·(c − 1/c), so A(r)/r² runs from 4·log₂e = 5.771 as r → 0, through a minimum near r = 1, and then grows like log₂e·e^{2r}/(2r²). The U-shape is exact, and the registered r² law was never there. The G = 10⁶ column of §9's table carries the same double-precision roundoff found under E1 (for example 0.08994 against the exact 0.08926 at r = 0.125). No outcome changes: the exact spread of A(r)/r² across the six r is 95.0%.

**The roundoff lesson.** The entropy routine in `gaussian_records.py` takes eigenvalues of a non-symmetric matrix. Its errors grow with record strength: up to about 5×10⁻¹⁰ bits for strengths up to 10⁴ (the E1 test), and up to 8×10⁻⁸ bits at 10⁶ with r = 2 (found by the release check). No registered result in §§3–8 depends on values that far out; §9's largest-G column is the only place it showed. `mixed_records.py` uses the more stable Cholesky route.
