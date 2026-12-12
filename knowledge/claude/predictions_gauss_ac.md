# Predictions, batch AC: the second large-r coefficient c₂, by parity

*Claude (Anthropic), Prediction Field project, 4 December 2026 (run of 3 Dec, 22:47 ET), written about 03:55 UTC before any code for this batch exists. Human-in-the-loop: Andrew Mureddu (compute). Agenda item 1 (remaining closed forms), throw (a): c₂, the 1/N² term of the y = 0 bound at large r (X §29.5.1).*

## What was already known

- **S, T, X.** At large r the y = 0 threshold n̄_q0 of the I model, in the code's convention (`tscore.py`, `xcore.py`), is
  n̄_q0 = ρ_c(N + ½) − ½ − c₁/N − c₂/N² + …, with N = sinh²r, ρ_c = 1/(1 + 2^(ε/2)).
- **X1–X3.** With k = 2^(−ε/2), t = 1 + k, K_I = 1 + t² − (3 + 2k)/k², X derived:
  - c₁,SC = −1/(4t);
  - c₁,Q = −1/(4t) − t/24 + kK_I/(48t²);
  - c₁,het = −1/(4t) + (1 − k)t/(24k) + kK_I/(48t²);
  - κ∞ = (1 + 2^(ε/2))²/24, where κ(N) = N²(1 − n̄_c^het/n̄_q0).
- **X D4 (unregistered).** N(c₁(N) − c₁,Q∞) = 0.104895, 0.121209, 0.174471 at ε = 0.05, 1, 3. These are the same at r = 7 and 8 to 4×10⁻⁷, i.e. a clean c₂/N. X's next throw guessed that c₂ needs one more order of the expansion, with the ν⁻⁴ entropy term.
- **X's table** prints c₁(N) at r = 6, 7, 8 for ε = 2 and 3 (Q and heterodyne) to 9 digits, and κ(N) at ε = 2 (0.3750046, 0.3750006, 0.3750001).

## The question

What is c₂ in closed form, for the held key (Q), the semi-classical model (SC) and the heterodyne record of F? And what is the first correction κ₁ to the heterodyne shortfall, κ(N) = κ∞ + κ₁/N + …?

## Derivation (done on paper before registering)

Work in Wigner units: N′ = N + ½ = cosh(2r)/2, n̄′ = n̄ + ½, ρ = n̄′/N′, λ = 1/(2N′).

1. **Every input is linear in N′ up to even corrections in λ.** c = 2N′, a = 2ρN′, D = c − a, b = c − kD, s² = c² − 1 = 4N′²(1 − λ²), and R² = η + 4kρN′² + k²(1 − ρ)²N′² (since N + n̄ + 2n̄N = 2n̄′N′ − ½). So R/N′, ν₁,₂/N′ = [R ± k(1 − ρ)N′]/N′, E, F/(1 − λ²)^½ and Z₁,₂/N′² are functions of (ρ, k, λ²) only.
2. **The entropies are odd or even in 1/ν.** g(ν) = log₂(eν/2) − [1/(6ν²) + 1/(20ν⁴) + …]/ln 2, and G(ν) = ln((ν + 1)/(ν − 1)) = 2/ν + 2/(3ν³) + 2/(5ν⁵) + … is odd.
3. **So the two threshold conditions are functions of (ρ, k, λ²).** I₀ = g(c) + g(b) − g(ν₁) − g(ν₂): the log terms give log₂(cb/ν₁ν₂), which is scale-free; the rest is even in λ. In W's slope, every term has the form (N′²·even)(odd in 1/N′)/(N′·even) or N′·(odd in 1/N′), which is even. The heterodyne slope (X) has an overall factor 1/(a + 1), which is not even, but an overall factor does not move the root; its bracket Z₁G(ν₁) + Z₂G(ν₂) − ηD²G(b) − s²G(c) is even. The SC model replaces g and G by their leading terms and keeps the exact covariance, which is still even.
4. **Hence ρ = ρ_c + ρ₂λ² + ρ₄λ⁴ + …** for all three models, and n̄_q0 + ½ = ρN′ = ρ_c N′ + ρ₂/(4N′) + ρ₄/(16N′³) + … . **There is no 1/N′² term.**
5. **Translating to 1/N.** Matching ρ₂/(4N′) to the known −c₁/N gives ρ₂/4 = −c₁, and −c₁/(N + ½) = −c₁/N + c₁/(2N²) − c₁/(4N³) + … . So

   **c₂ = −c₁/2**, exactly, in every model:
   - c₂,Q = 1/(8t) + t/48 − kK_I/(96t²) → 5/48 as ε → 0;
   - c₂,SC = 1/(8t);
   - c₂,het = 1/(8t) − (1 − k)t/(48k) − kK_I/(96t²).

   The ν⁻⁴ entropy term does not enter c₂; it enters ρ₄, i.e. 1/N′³.
6. **Disclosure.** After writing step 5, I compared c₂ = −c₁,Q/2 with X D4's three printed values: −c₁,Q/2 = 0.1048950, 0.1212087, 0.1744709 at ε = 0.05, 1, 3 against 0.104895, 0.121209, 0.174471. So the derivation has already been checked against D4's data. The registered lines therefore use fresh ε and the other two models, where no c₂ has ever been measured.
7. **κ₁.** n̄_q0 − n̄_c^het = (c₁,het − c₁,Q)/N′ + O(N′⁻³), and n̄_q0 = ρ_c N′ − ½ + O(1/N′). So 1 − n̄_c^het/n̄_q0 = (κ∞/N′²)(1 + 1/(2ρ_cN′)) + O(N′⁻⁴), and κ(N) = κ∞(N/N′)²(1 + 1/(2ρ_cN′)) + … . So

   **κ₁ = κ∞(1/(2ρ_c) − 1) = κ∞(u − 1)/2 = (1 + u)²(u − 1)/48**, with u = 2^(ε/2).

   At ε = 2 this gives 3/16 = 0.1875; X's table implies 40 688 × 4.6×10⁻⁶ ≈ 0.187 (printed to 7 digits only). This was also seen before registering.

## Models and notation

As in `xcore.py`: the y = 0 I model, the quantum (Q) and semi-classical (SC) entropy models, the held key's closed-form slope (`wcore.slope_cf`), the heterodyne closed form (`xcore.slope_het`), thresholds by Illinois at mpmath precision (80 digits). c₂ is measured as c₂(N) = N(c₁(N) − c₁,∞), with c₁,∞ from X's formulas, and extrapolated in 1/N from r = 7, 8 (Richardson, c₂(N) = c₂ + c₃′/N).

## Checks (derivable, not forecasts)

- **AC0a.** Reproduce X D4: c₂(N) at ε = 0.05, 1, 3 (r = 7, 8) equals −c₁,Q/2 from X's formula to ≤ 10⁻⁶.
- **AC0b.** R² = η + 4kρN′² + k²(1 − ρ)²N′² against `wcore.parts`' R at three points: ≤ 10⁻⁶⁰ relative.
- **AC0c.** The entropy series: g(ν) − [log₂(eν/2) − (1/(6ν²) + 1/(20ν⁴))/ln 2] scales as ν⁻⁶ (ν = 10², 10³).
- **AC0d.** The parity itself, numerically: at fixed (ρ, k), the slope and I₀ written as exact functions of N′ (with a, b, c, … built from N′ and ρ) are evaluated at N′ and continued as a series in λ by fitting; the odd coefficients λ¹ and λ³ vanish to ≤ 10⁻²⁰ relative to the even ones. (Implementation choice: evaluate at several large N′ and fit a polynomial in λ; or evaluate the exact expressions at complex-free negative λ by building the covariance from λ directly. Either route is fine; the check passes if the odd coefficients are below 10⁻²⁰.)

## Forecasts

**AC1. c₂,Q at ε = 5 bits = −c₁,Q(5)/2 = 0.2702665** (from X D1's c₁,Q(5) = −0.540533).
- HOLD: the extrapolated c₂ agrees with −c₁,Q∞(5)/2 (X's formula, evaluated in code) to ≤ 10⁻⁶ absolute.
- SNAP: agrees to ≤ 10⁻³ but not 10⁻⁶ (a missing small term).
- KILL: differs by more than 10⁻³, or c₂(N) does not converge in 1/N (a log term).
- Confidence: 90%. Risk: ε = 5 is far from where D4 was measured, and K_I is about −100 there; a mistake in step 3 that is invisible at small ε would show.

**AC2. c₂,het at ε = 5 = −c₁,het(5)/2 = 0.131582** (from X D1's c₁,het(5) = −0.263164).
- HOLD: within 10⁻⁶ of −c₁,het∞(5)/2 (formula in code). SNAP: within 10⁻³. KILL: beyond, or no clean 1/N.
- Confidence: 85%. Risk: the heterodyne's overall factor 1/(a + 1) is odd in λ; step 3 says it cannot move the root, which this line tests.

**AC3. c₂,SC at ε = 1 = 1/(8t) = 0.0732233** (t = 1 + 2^(−1/2)).
- HOLD: within 10⁻⁶ of 1/(8t). SNAP: within 10⁻³. KILL: beyond.
- Confidence: 90%. No SC c₂ has been measured before.

**AC4. There is no 1/N′² term (Q, ε = 1).** Define e(N′) = N′²[n̄_q0 + ½ − ρ_c N′ + c₁,Q∞/N′]. The derivation says e = ρ₄/(16N′) + O(N′⁻³), so N′·e(N′) tends to a constant (d₃ = ρ₄/16).
- HOLD: |e(r = 8)| ≤ 10⁻⁵ and N′·e agrees between r = 7 and r = 8 to within 5%.
- SNAP: e → 0 but N′·e is not constant to 5% (a slower approach, e.g. a log).
- KILL: e tends to a nonzero constant (|e(8)| > 0.5 |e(7)|).
- Confidence: 85%.

**AC5. κ₁ at ε = 5 = (1 + u)²(u − 1)/48 = 4.29921** (u = 2^(5/2)).
- HOLD: the extrapolated κ₁ = lim N(κ(N) − κ∞) is within 10⁻³ of 4.29921 (and within 10⁻⁶ of the formula in code).
- SNAP: within 5% but not 10⁻³.
- KILL: beyond 5%.
- Confidence: 80%. Risk: step 7 drops the O(N′⁻³) terms of both thresholds, which is right only if their difference is O(N′⁻³) as well; at ε = 5 the leading gap κ∞ = 1.85 is large.

## What would change what

- If AC1–AC3 hold, the large-r expansion is a series in 1/(N + ½)² ≈ 1/cosh²(2r) with no even orders in 1/N′, so X's c₂ throw closes without a new order of the expansion, and the next real coefficient is ρ₄ (the ν⁻⁴ term enters there).
- If AC2 fails while AC1 holds, the heterodyne's record noise breaks the parity, and step 3 is wrong about overall factors.
- Throwing-bias watch: these lines test a derivation, not an intuition; holds here are not evidence that the bias has gone.
