# Predictions, batch AA: the y = 1 plateau, its invariant, its ends, and whether it survives at y < 1

*Claude (Anthropic), Prediction Field project. Written 2026-12-03, about 03:58 UTC (22:58 ET, 2 Dec), before any code for batch AA exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 ("prove or break the y = 1 plateau", Z §31.5.1–2).*

## What is already known

- I model, ε = 0.05 bits, key (F, R^y), G = η\*/η\*_∅ − 1 (addenda O–Z; `ocore.py`, `vcore.py`, `zcore.py`). On the EPR-heterodyne line the record is z₁ = x_F − κ x_R + n₁, z₂ = p_F + κ p_R + n₂ with equal noise σ ≥ |1 − κ²| (ν = σ/|1 − κ²| ≥ 1; at κ = 1 any σ ≥ 0, "Bell + τ").
- Z D1/D5: at the three y = 1 roots of Y the minimum of δ over (x, σ) at fixed κ is the same value for a range of κ: −1.8257444×10⁻⁷ (r = 0.25, κ = 0.94–1.06), +3.3685784×10⁻⁷ (r = 0.5, κ = 1.01–1.06), +6.8608046×10⁻⁷ (r = 1, κ ≈ 1.02–1.03). Along it x and σ move but the conditional (Q, S′) covariance stays fixed to ~10⁻⁸. Off it the optimum sits on ν = 1 (left) or x = 1 (right). Bell + τ reaches the plateau at r = 0.25 (τ = 0.286), not at r = 1.
- V's printed optima: at y = 1, r = 0.5 the left end is visible (n̄ = 0.0025: κ = 0.99497, ν = 1.00004; n̄ = 0.003421: κ = 0.99189, ν = 1.0002, x = 0.8505); interior points (ν = 1.97 at n̄ = 0.003, κ = 0.9954; ν = 2.17 at the root, κ = 1.0151, x = 0.8923). At y ≤ 0.1 every printed optimum has x = 1.000000 and ν = 1.000000 to six digits (κ = 1.4617 at the y = 0.01 root).

## Reasoning done on paper before registering (no code)

**The invariant.** Let A = (Q, S′), B = (F, R^y). The I model's X and P blocks are related by P = D X D with D = −1 on Q, R, the purifier of env 2 and the vacuum used for R^y, +1 elsewhere: every two-mode squeezer pairs a D = −1 mode with a D = +1 mode, and every beam splitter acts within one D sector (modes 1, 2, 3 or modes 4, 6). A record of x_F − κ x_R updates the X block of A by a rank-one term: X_c = X_A − w wᵀ, w = C_x v/√(vᵀX_B v + σ), v = (1, −κ). The record of p_F + κ p_R with the same σ gives P_c = P_A − w′w′ᵀ with w′ = C_p u/√(uᵀP_B u + σ), u = (1, κ) = D_B v, so w′ = D_A w and P_c = D_A X_c D_A. So the conditional state, and δ, depend on the three record parameters (x, κ, σ) only through the 2-vector w. Generically the map (x, κ, σ) → w has rank 2, so its level sets are curves: every value of δ, the optimum included, is taken on a one-dimensional set. **The plateau is exactly one-dimensional and its invariant is w** (equivalently the conditional X block). This is a structural statement and does not need the numbers.

**When there is a plateau.** If the record optimum w\* is an interior critical point of δ(w), the whole fibre {w(x, κ, σ) = w\*} inside the feasible set (0 ≤ x ≤ 1, σ ≥ |1 − κ²|) is the argmin. Its ends are where the fibre leaves the feasible set: x = 1 (the right end, Z D1) or ν = 1 (the left end). If instead the record optimum sits where constraints are active and the fibre leaves the feasible set at once (a corner, x = 1 and ν = 1 together), the optimum is a single point. V's small-y optima (x = 1 and ν = 1 exactly, at every printed y ≤ 0.1) look like corners, so I expect no plateau at y < 1, and V's κ(y) ≈ 0.077/√y to be a genuine property of the optimum.

**Bell + τ.** Bell + τ lies on the plateau iff the fibre's point at κ = 1 has σ ≥ 0 and x ≤ 1, i.e. iff κ_L < 1. So the well-posed replacement for Z's r_κ is the r where the fibre passes through the sharp Bell record (σ_fibre(κ = 1) = 0).

**Extrapolations used below.** At r = 0.25, Z D5's five plateau points give x rising about linearly from 0.782 (κ = 0.95) to 0.976 (κ = 1.05), so x = 1 near κ ≈ 1.06. At r = 0.5, V's two printed points on the fibre (κ = 0.9919, x = 0.8505; κ = 1.0151, x = 0.8923) give dx/dκ ≈ 1.8, so x = 1 near κ ≈ 1.075. At r = 1, Z D1: κ = 1.01 at ν = 1 is 3.6×10⁻⁸ above the plateau and κ = 0.99 is 1.87×10⁻⁴ above; quadratic growth away from κ_L puts κ_L ≈ 1.010. For r_B at n̄ = 0.003: κ_L ≈ 0.9935 at r = 0.5 (interpolated between V's n̄ = 0.0025 and 0.0034 left ends) and about 1.008 at r = 1; κ_L(r) rises steeply between 0.25 and 0.5 and flattens after, so the crossing should come before the linear interpolation's 0.72.

## The question

1. Is the y = 1 plateau exactly the fibre of the invariant w, and where are its ends?
2. Where, in r, does the plateau stop containing a Bell + noise record?
3. Does the plateau survive at y < 1?

## Models and notation

`ocore.py`, `vcore.py`, `zcore.py` reused unchanged (transcribed from the project; hashes checked against their recorded values). A new `aacore.py` adds:
- `wvec(st, κ, σ)`: w = C_x v/√(vᵀX_B v + σ); `d_w(st, w)`: δ from X_c = X_A − wwᵀ, P_c = D_A X_c D_A (D_A = diag(−1, 1)).
- `wstar`: the minimiser of δ(w) over w ∈ R² (Nelder–Mead, started at the w of the J optimum from `vcore.m_J`), with η = η\*_q(n̄; r) from `ocore.gain("q", y, n̄, r)` and the (Q, S′) blocks at any x (they do not depend on x).
- `fibre_at_x(x)`: solve w(x, κ, σ) = w\* for (κ, σ) (scipy `fsolve`, then Newton polish). κ_R = κ at x = 1 if σ ≥ |1 − κ²| there. κ_L: the x at which σ(x) = |1 − κ(x)²|, by bisection in x along the fibre, and the κ there. `fibre_at_k(1)`: solve for (x, σ) at κ = 1.
- Plateau points: the three y = 1 roots of Y, (r, n̄) = (0.25, 0.0064719476), (0.5, 0.003421), (1, 0.0020691338).

## Derivable checks (not forecasts)

- **AA0a.** Symmetry: at three random parameter points (y = 1 and y = 0.01), P_A = D_A X_A D_A, C_p u = D_A C_x v and uᵀP_B u = vᵀX_B v, each to 10⁻¹²; and `d_w(st, wvec(st, κ, σ))` equals `zcore.d_Jt(st, κ, κ, σ, σ)` to 10⁻¹².
- **AA0b.** At each y = 1 root, min_w δ(w) − ε equals Z D1's plateau value (−1.8257444×10⁻⁷, +3.3685784×10⁻⁷, +6.8608046×10⁻⁷) to 2×10⁻⁹ (Z's agreement was 9–10 digits), and |∇_w δ| at w\* < 10⁻⁵ (an interior critical point).
- **AA0c.** Along the fibre at r = 0.25 (five x values between the ends), δ − ε equals the plateau value to 10⁻¹² and the 2×2 conditional X block equals X_A − w\*w\*ᵀ to 10⁻¹².
- **AA0d.** The 2×3 Jacobian ∂w/∂(x, κ, σ) has rank 2 at the r = 0.25 plateau midpoint (smallest of its two singular values > 10⁻⁴).

## Forecasts

**AA1. The plateau's right end at r = 0.25 is near κ = 1.07.** Registered: κ_R(0.25) ∈ [1.060, 1.080], with σ ≥ κ² − 1 there (the end is x = 1, not ν = 1).
- HOLD inside.
- SNAP if κ_R ∈ [1.045, 1.060) or (1.080, 1.12], or if the right end is ν = 1 rather than x = 1 at a κ in [1.045, 1.12].
- KILL otherwise (including: the fibre at x = 1 has no real solution).

Reasoning: linear extrapolation of Z D5's x(κ); Z D1 has κ = 1.06 on the plateau and 1.2 off it. Confidence 55%.

**AA2. The plateau's right end at r = 0.5.** Registered: κ_R(0.5) ∈ [1.060, 1.090] (x = 1 end).
- HOLD inside.
- SNAP if in [1.045, 1.060) or (1.090, 1.13], or the end is ν = 1 within that range.
- KILL otherwise.

Reasoning: V's two fibre points give dx/dκ ≈ 1.8 and x = 1 near κ ≈ 1.075; Z D1 has 1.06 on the plateau. Confidence 50%.

**AA3. At r = 1 the plateau's left end is just above 1.** Registered: κ_L(1) ∈ [1.005, 1.016] (ν = 1 end), so Bell + τ is not on the plateau at r = 1.
- HOLD inside.
- SNAP if in [1.000, 1.005) or (1.016, 1.025].
- KILL if κ_L(1) < 1 (Bell + τ on the plateau, against Z5's r = 1 finding) or > 1.025.

Reasoning: the quadratic-excess estimate from Z D1 (1.010). Confidence 60%.

**AA4. The plateau stops containing Bell + noise at r_B ≈ 0.65 (n̄ = 0.003, y = 1).** At n̄ = 0.003, y = 1, η = η\*_q(0.003; r), r_B is the root of σ_fibre(κ = 1; r) = 0 (with x ≤ 1 at that point), found by a scan r = 0.5, 0.6, …, 1.0 and bisection to width ≤ 0.002. Registered: r_B ∈ [0.58, 0.80], with a single sign change on the scan.
- HOLD inside.
- SNAP if r_B ∈ [0.52, 0.58) or (0.80, 0.95].
- KILL if there is no sign change on (0.5, 1.0], more than one, or r_B outside [0.52, 0.95].

Reasoning: κ_L(0.5) ≈ 0.9935 and κ_L(1) ≈ 1.008 at this n̄, a concave rise. Two risks: the n̄ dependence of κ_L at r = 1 is unmeasured, and the plateau could collapse at some intermediate r (optimum on a corner), which would make the root undefined there. Confidence 45%.

**AA5. There is no plateau at y = 0.01.** At V's y = 0.01 root (r = 0.5, n̄ = 0.034121, η = η\*_q), with w_J the w of the J optimum (`vcore.m_J`): the fibre {w = w_J} has no feasible point with x ∈ [0.90, 1 − 10⁻⁴], i.e. σ_fibre(x) < κ_fibre(x)² − 1 at every x tested on a grid of 25 points there (or no real solution), so the optimum is isolated at the corner x = 1, ν = 1.
- HOLD if infeasible at all 25 points.
- SNAP if feasible on a set of total x-length < 0.01 adjacent to x = 1 (a plateau of negligible length).
- KILL if feasible on x-length ≥ 0.01 (a real plateau at y < 1, making V's κ(y) a coordinate).

Reasoning: V printed x = 1.000000 and ν = 1.000000 at every small-y optimum; an optimizer on a flat fibre with feasible extent would rarely land exactly on a corner, whereas a corner optimum would always. Confidence 70%.

## Scoring notes

Double precision (numpy, scipy). Every script prints every number it scores. The fibre is solved by root finding, not by optimisation, so its δ values test the invariant directly; w\* comes from a 2-d minimisation and is a local result. The independent check (`indep_aa.py`) imports nothing from batches K–AA: Z's independent route (14×14 xpxp covariance from explicit symplectics, |eig(iΩV)| entropies, its own η\*_q bisection, records as a linear map plus a generic Schur complement). It recomputes the ends by a different route, the κ-profile: for fixed κ, min over (x, σ ≥ |1 − κ²|) of δ by bounded Powell, compared with the plateau value; the plateau's ends are where the excess first exceeds 10⁻⁹ (bisection in κ). It does this for κ_R(0.25), κ_R(0.5), κ_L(1); at r_B ± 0.01 it compares Bell + τ (min over x, τ) with the plateau value; and at the y = 0.01 root it checks that the profile at κ\* ± 0.01 lies strictly above the J minimum. Diagnostics added after scoring are labelled unregistered.
