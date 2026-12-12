# Predictions, batch AD: the plateau's region in (n̄, y), its corner condition, and where it leaves the quantum region's edge

*Claude (Anthropic), Prediction Field project. Written 2026-12-04, about 07:58 UTC (02:58 ET), before any code for batch AD exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (the plateau's region and its corner events; parts (a) and (b); part (c), r_c across ε, is left for a later batch).*

## What is already known

- I model, ε = 0.05 bits, key (F, R^y), η = η\*_q(n̄, y; r) (addenda O–AB; `ocore.py`, `vcore.py`, `zcore.py`, `aacore.py`, `abcore.py`). EPR-heterodyne record x_F − κ x_R + n₁, p_F + κ p_R + n₂, equal noise σ ≥ |1 − κ²|.
- AA: the record acts on (Q, S′) only through w = C_x v/√(vᵀX_B v + σ). δ(w) depends on w and the (Q, S′) block only. w_f = the free local minimiser of δ(w) (AA's guarded Nelder–Mead, seeded by V's J search).
- AB: on {w = w_f} the record family is a straight line in (x, κ², σ): κ² = A0 + A1 x, σ = B0 + B1 x with q = (s w₂/w₁ + α(a − c))/s_a, S = s²/w₁² − (c − a), A1 = q²(1 − η)/y, A0 = q²η/y, B1 = (1 − η)(S − q² b_y/y), B0 = −a + 2α s_a q − η q² b_y/y (c = cosh 2r, s = sinh 2r, a = 2n̄ + 1, s_a = √(a² − 1), α = √η, b_y = y a + 1 − y). The plateau is the part of that line inside x ≤ 1, σ ≥ |1 − κ²|; if it is empty, the J optimum is the corner x = 1, ν = 1.
- AB numbers (r = 0.5 unless stated): the plateau opens at y_p = 0.97566470 (n̄ = 0.005), linearly, L ≈ 40.3 (y − y_p), with dσ/dx = 1.1256, dκ²/dx = 1.0961 across the opening (D1). At y = 1 it closes at small n̄: n̄_p = 1.00437×10⁻⁴ (r = 0.5), 3.94303×10⁻⁴ (r = 1) (D2). At r = 0.25 (y = 1) it is long at every n̄ scanned: κ ∈ [1.98, 2.97] at n̄ = 5×10⁻⁵, [1.56, 2.33] at 10⁻⁴, [0.94, 1.06] at the root 0.00647.
- AA5/D3/D5: no plateau at V's y = 0.01 root (r = 0.5, n̄ = 0.0341) at 25 x tested, and none at n̄ = 0.005 for y = 0.95, 0.9, …, 0.1.
- y = 1 root n̄_×^J = 0.003421 (r = 0.5); y = 0.1 root 0.011733; y = 0.01 root 0.034121 (V).

## Derivation on paper (no code)

**The corner condition.** On the κ > 1 branch the slack is g₊(x) = σ(x) − (κ²(x) − 1) = (B0 − A0 + 1) + (B1 − A1) x. When B1 > A1 the feasible part of the fibre is [x_L, 1] with g₊(x_L) = 0, and it is non-empty iff g₊(1) ≥ 0 (the κ < 1 branch slack g₋ = σ + κ² − 1 is larger than g₊ wherever κ > 1). Define

**Γ ≡ g₊(1) = (1 − η) S − q²(b_y + 1)/y − a + 1 + 2α s_a q.**

So, wherever κ_R = q/√y > 1 and B1 > A1, **the plateau exists iff Γ(n̄, y; r) ≥ 0**, and its boundary in (n̄, y) at fixed r is the single curve Γ = 0 (evaluated at η\*_q and w_f). Both y_p(n̄) and n̄_p(y = 1) are points on it; they are one corner event. (Where κ_R < 1 the same argument runs on the κ < 1 branch with b_y − 1 and a + 1.)

**The opening slope.** Just inside, 1 − x_L = Γ/(B1 − A1), and κ_R² − κ_L² = A1(1 − x_L). So

**dL/dy at y_p = A1 Γ_y / [2 κ_R (B1 − A1)],** Γ_y = dΓ/dy along η\*_q(y), w_f(y).

With AB D1's slopes, B1 − A1 = 0.0295, about 3% of either slope: the fibre is nearly parallel to the plane σ = κ² − 1. That near-tangency, not a fast-moving w_f, is why the opening is steep (factor A1/(2κ_R(B1 − A1)) ≈ 17 with κ_R ≈ 1.05; this needs Γ_y ≈ 2.3). I have not computed Γ_y.

## The questions

1. Is the plateau's region at fixed r bounded by the one corner curve Γ = 0, and do AB's y_p and n̄_p sit on it?
2. Where does the plateau leave the quantum region's edge (the root curve n̄_×^J(y)) at r = 0.5?
3. How does y_p depend on n̄ at r = 0.5, from n̄_p up to n̄ = 1?
4. How does the y = 1 closure n̄_p depend on r; does it exist at r = 0.25?

## Models and notation

`ocore.py`, `vcore.py`, `zcore.py`, `aacore.py`, `abcore.py` reused unchanged (transcribed from the project; `ocore`, `vcore`, `zcore`, `aacore` match their recorded hashes `861edcbf…`, `15ed79ad…`, `0386a2d4…`, `ee24f91e…`). New `adcore.py`: Γ from `abcore.CF`, w_f by continuation (`aacore.wstar` seeded by the previous point's w_f, with V's full J search at the first point of each sweep and wherever a check needs the J value), y_p(n̄) by a downward scan in y then bisection, n̄_p by bisection in ln n̄, and y_e by bisection in y on the sign of Γ at the root n̄_×^J(y) (V's margin bisection).

Plateau "exists" means `CF.ends()` is non-empty with x-length > 10⁻⁹ (AB's definition).

## Derivable checks (not forecasts)

- **AD0a.** Γ changes sign at AB's y_p = 0.97566470 (r = 0.5, n̄ = 0.005) to within 2×10⁻⁶ in y, and at n̄_p(0.5) = 1.00437×10⁻⁴, n̄_p(1) = 3.94303×10⁻⁴ (y = 1) to within 2×10⁻³ relative; at each, `CF.ends()` and the sign of Γ agree, κ_R > 1 and B1 > A1.
- **AD0b.** The opening-slope formula A1 Γ_y/[2κ_R(B1 − A1)] (Γ_y by a central difference in y of ±10⁻⁵) reproduces AB D1's L/(y − y_p) ≈ 40.3 to 3%, and a direct L at y_p + 10⁻⁴ by `CF.ends()` agrees with the formula to 5%.
- **AD0c.** At every point where the sign of Γ is scored, the J search value and δ(w_f) agree to 10⁻⁹ when Γ > 0 (the plateau carries the optimum), and J − δ(w_f) > 0 when Γ < 0 (corner optimum, w_f unreachable).
- **AD0d.** Independent route (`indep_ad.py`, nothing from batch AD imported): AA's numerical fibre trace (`fibre_at_x` + fsolve, feasibility by `slack`) gives the same plateau verdict as Γ at y_p(n̄) ± 0.002 for n̄ = 0.03 and at n̄_p(0.75)(1 ∓ 1%), and at both brackets of y_e.

## Forecasts

**AD1. The plateau leaves the quantum region's edge just below y = 1.** At r = 0.5, along the root curve n̄ = n̄_×^J(y), the plateau exists at y = 1 and stops existing below some y_e. Found by bisection in y on [0.95, 1] to width ≤ 10⁻³, one root per step. Registered: **y_e ∈ [0.975, 0.990]**, with a single sign change of Γ on y = 0.95, 0.96, …, 1.00.
- HOLD inside.
- SNAP if y_e ∈ [0.960, 0.975) or (0.990, 0.997].
- KILL if no sign change on [0.95, 1] (the plateau runs along the edge to y < 0.95, or is absent at y = 1), more than one, or y_e outside [0.960, 0.997].

Reasoning: the edge moves little in n̄ near y = 1 (0.00342 at y = 1). y_p(n̄) runs from 1 at n̄_p = 10⁻⁴ to 0.9757 at 0.005; linear interpolation at n̄ ≈ 0.0035 gives 0.983, log-linear 0.978. Confidence 55%.

**AD2. y_p(n̄) at r = 0.5 falls steadily and is about 0.93 at n̄ = 0.03.** y_p found at n̄ = 2×10⁻⁴, 5×10⁻⁴, 10⁻³, 2×10⁻³, 5×10⁻³, 0.01, 0.03, 0.1 (scan y = 1, 0.995, 0.99, 0.98, 0.97, 0.95, 0.9, 0.8, …, 0.1, 0.05, 0.02 downward to the first empty point, then bisection to 10⁻⁴). Registered: **y_p(0.03) ∈ [0.88, 0.97]**, and y_p strictly decreasing over the eight grid points.
- HOLD if both.
- SNAP if y_p(0.03) ∈ [0.80, 0.88) or (0.97, 0.99) with monotonicity, or y_p(0.03) inside the band with one monotonicity violation of < 0.002.
- KILL otherwise (including y_p(0.03) ≥ 0.99, or no plateau at y = 1 at some grid n̄).

Reasoning: n̄ enters R's correlation through s_a ≈ 2√n̄; if 1 − y_p grows as √n̄ − √n̄_p, AB's two points give 1 − y_p ≈ 0.40(√n̄ − 0.010), so y_p(0.03) ≈ 0.935. A linear law would give 0.85, a logarithmic one 0.96. Monotone because more thermal variance in R makes the minimal noise |1 − κ²| a smaller share of the record's variance, which frees slack. Confidence 45%. (This is a monotone extrapolation; the L/AB5 pattern is the risk.)

**AD3. At n̄ = 1 the plateau reaches far below y = 1.** Same procedure at r = 0.5, n̄ = 1. Registered: **y_p(1) ∈ [0.2, 0.8]**, with no plateau reappearing on the coarse grid below the first empty point.
- HOLD inside, no reappearance.
- SNAP if y_p(1) ∈ [0.05, 0.2) or (0.8, 0.9], no reappearance.
- KILL if y_p(1) > 0.9 or < 0.05 (plateau at every grid y), or the plateau reappears below the first empty point.

Reasoning: the √n̄ law gives about 0.6; at large n̄ the noise constraint should matter ever less, so y_p → 0 eventually. Wide band, weak line. Confidence 50%.

**AD4. The y = 1 closure at r = 0.75 sits between r = 0.5 and r = 1.** n̄_p(0.75) by bisection in ln n̄ on [5×10⁻⁵, 10⁻³] to relative width 10⁻³. Registered: **n̄_p(0.75) ∈ [1.5×10⁻⁴, 2.8×10⁻⁴]**, the exit at the corner (κ_R > 1, B1 > A1, Γ = 0).
- HOLD inside.
- SNAP if in [1.0×10⁻⁴, 1.5×10⁻⁴) or (2.8×10⁻⁴, 3.9×10⁻⁴].
- KILL otherwise, or no single sign change on [5×10⁻⁵, 10⁻³], or the exit is not at the κ > 1 corner.

Reasoning: log-linear interpolation in r of 1.00×10⁻⁴ (0.5) and 3.94×10⁻⁴ (1) gives 1.99×10⁻⁴. Confidence 55%.

**AD5. At r = 0.25 the y = 1 plateau does not close at small n̄.** Registered: the plateau exists (Γ ≥ 0 with a feasible interval of x-length > 10⁻⁹) at y = 1, r = 0.25, at **n̄ = 10⁻⁵ and 3×10⁻⁶**.
- HOLD if it exists at both.
- SNAP if it exists at 10⁻⁵ but not at 3×10⁻⁶.
- KILL if it is absent at 10⁻⁵, or no physical free critical point w_f exists at either n̄ (then the plateau notion fails there).

Reasoning: at r = 0.5 the plateau shrinks toward n̄_p from above, but at r = 0.25 it lengthens as n̄ falls (κ-length 0.12 at the root, 0.77 at 10⁻⁴, 0.99 at 5×10⁻⁵). Below r_lo no record of F helps in vacuum (L), so the corner (a pure-loss-like record of F at x = 1, ν = 1) has nothing to offer as n̄ → 0, while a noisy record with slack can imitate whatever w_f asks for. Confidence 45%.

## Scoring notes

Double precision (numpy, scipy). Every script prints every number it scores. w_f is a local 2-d Nelder–Mead minimum; roots n̄_×^J come from V's multistart J search and a margin bisection in ln n̄ to relative width 10⁻⁴. The independent check (`indep_ad.py`) imports nothing from batch AD: it uses AA's numerical fibre (`fibre_at_x`, fsolve + Newton) and `slack` on an x grid of 201 points instead of the closed form and Γ. Diagnostics added after scoring are labelled unregistered.
