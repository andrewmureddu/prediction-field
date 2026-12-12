# Part XV registered predictions — Omens by the base rate, the Kramers clock, the quantum commons

Written 2026-10-10 (local), before any code that tests them exists. Sources: the brainstorm of Part XIV
(theorist #7 and its round-2 notes; outsider's "omen class from marginals" and yield-curve finding; theorist #2's
quantum-commons line). Definitions of I, L, F as in Part XII: I = E i(D), L = E ℓ(D), F = −ln E e^{−ℓ(D)},
i(d) = KL(P_{Y|d} ‖ P_Y), ℓ(d) = KL(P_Y ‖ P_{Y|d}).

## X1 — The omen region of a binary flag on a binary outcome

Table: p = P(Y = 1), q = P(D = 1), association c = P(D = 1, Y = 1) − pq. A(t) = 1/t² − 1/(1 − t)².

X1.1 Leading-order rule (from Part XII's series): I − L = (c³/6)·A(p)·A(q) + O(c⁴), so for weak association
     sign(I − L) = sign(c·(1 − 2p)·(1 − 2q)): a positively associated flag is an omen when flag and outcome are on
     the same side of ½ (both rare or both common), exclusion when on opposite sides; never an omen at p = ½.
     Test: 200,000 random tables with p, q ∈ [0.02, 0.35] ∪ [0.65, 0.98] and max |x| ≤ 0.1
     (x = P(y,d)/(P(y)P(d)) − 1). HIT: sign rule correct in ≥ 99% and |exact − third-order| ≤ 25% of |exact|
     in ≥ 90%. KILL: sign rule correct in < 90%.
X1.2 F ≤ L for every table (Jensen). Hence L < I implies F < I. HIT: 0 violations above 1e−12 in 10⁶ tables of any
     strength. KILL: any violation.
X1.3 Strong association, rare outcome (p < ½), positive association c > 0:
     (a) if the flag is no commoner than the outcome (q ≤ p), the proxy is F-omen (F < I) at every strength.
     (b) if the flag is commoner (p < q < ½), it is F-omen at weak association but exclusion (F > I) at the
         maximal association c = p(1 − q) (flag silence rules the outcome out).
     Test grid: p ∈ {0.02, 0.05, 0.1, 0.2, 0.3}, q on a 60-point grid in (0, ½), c on a 400-point grid in
     (0, c_max]. HIT: (a) no violation above 1e−12 and (b) holds at every grid q with q ≥ 1.1p.
     KILL: any violation of (a) above 1e−9.
X1.4 Yield-curve null (FRED T10Y3M < 0 as the flag, USREC within the next 12 months as the outcome, monthly,
     1982-01 to the latest available month). Prediction: the actual table's F/I is higher than the F/I of the
     same-marginals table with half its association c, i.e. the real proxy is less omen-like than a weaker flag
     with the same base rates would be, because its omen class is set by the marginals. HIT: true. KILL: false.
     (Run only if FRED can be reached.)

## X2 — The Kramers clock for the Great Silence

Model: §30 continuation field, N = 3, exponential back-action, rates ¼ per target, a = 0, K = 0.05, quadratic onset,
reduced to the symmetric 1-D flow ds = b(s)dt + σ dW with b(s) = S·H²/(H² + K²) − s, H(s) = ln(1 + x s),
x = ¼e^{−1} (common noise; reflecting at s = 0). Potential V(s) = −∫₀ˢ b, D = σ²/2. S_sn = saddle-node (§30: 1.1146).
Maxwell point S_M: V(s_live) = V(0).

X2.1 Barrier near the edge: ΔV_live(S) = V(s_saddle) − V(s_live) ∝ (S − S_sn)^{3/2}. Fitted exponent over
     S − S_sn ∈ [1e−4, 1e−2]: HIT 1.50 ± 0.05. KILL outside [1.3, 1.7].
X2.2 The Maxwell point lies inside §30's lean window, S_sn < S_M < 1.1903 (the one-seizer threshold), so a field at
     its own coin-flip point is also one a single seizer extinguishes. HIT: inside. KILL: S_M ≥ 1.1903 or none exists.
X2.3 Kramers check: at three (S, σ) with ΔV_live/D ∈ {4, 5, 6}, the simulated mean live→dark escape time (≥ 200
     escapes each, Euler–Maruyama dt = 0.01) matches τ = 2π/√(|b′(s_live)|·|b′(s_saddle)|)·e^{ΔV/D} within a factor
     1.5. KILL: any off by more than 3×.
X2.4 Where the coin flip is: with σ set so that ΔV_live/D = 5 at S_M, the stationary P(alive) (mass above the saddle)
     is < 0.05 at S = 1.01·S_sn and in [0.35, 0.65] at S_M. HIT both. KILL: P(alive) ≥ 0.35 at 1.01·S_sn.

## X3 — The quantum Zeno commons

Model: qubit, H = (Ω/2)σ_x, Ω = 1. n observers each continuously measure σ_z with strength gᵢ (L = √gᵢ σ_z) and
read only their own record; the others' measurements act on observer i's state as unread dephasing. Observer i's
conditional state is filtered with exact Gaussian Kraus updates for its own record, dephasing e^{−2(G − gᵢ)dt}
on coherences, G = Σ gⱼ, and the Hamiltonian step. Harvest (§17): Hᵢ = 2gᵢ·E[1 − ⟨σ_z⟩²ᵢ] (time average).
h(g, G₋) tabulated on a grid by Monte Carlo; Nash = symmetric fixed point of best responses on the interpolated
table; social optimum = argmax over symmetric profiles of the total. Θ = G_Nash/G_social.

X3.0 Reproduction of §17 (n = 1): H(g = Ω) = 0.39 ± 0.02 and the argmax g* ∈ [0.7, 1.4]Ω.
X3.1 (theorist) Θ(2) > 2: worse than the exponential commons. HIT Θ(2) ≥ 2.2. KILL Θ(2) ≤ 2.0; between: drag.
X3.2 n = 3: Θ(3) ≥ 3.3, or no finite symmetric Nash point on the grid. KILL: Θ(3) ≤ 3.0.
