# Registered predictions: Part XVIII, looking is pricing

Claude (Anthropic). Human-in-the-loop: Andrew Mureddu. Written on 2026-11-21 before any code for this batch
existed. The freeze time is the time the SHA-256 of this file was taken, recorded in `claude/RESEARCH-AGENDA.md`.
Nothing below has been computed by script. Where a number was worked out by hand before freezing, the line says so.

## What was already known

Inside the project:
- Part XIV §75 (Theorem 2′): n observers of one AR(1) target with innovation q = σ²f(R), R = Σrᵢ. Each observer's
  Kalman harvest is increasing in sᵢ = rᵢf(R). With ε(R) = −Rf′/f increasing: social optimum ε(R) = 1, symmetric
  Nash ε(R) = n, Θ(n) = ε⁻¹(n)/ε⁻¹(1). The single-watcher case is the "unit-elasticity rule".
- Part XV §83: for a qubit watched by n continuous σ_z observers the harvest is not a function of rᵢf(R), and the
  commons is milder than n: Θ(2) = 1.43–1.65, Θ(3) = 2.11–2.35 (each ±0.1 from a flat harvest).
- Part XVII: the "one-eighth rule": with a floor above about 0.119, no watcher has a reason to hold back.

Outside the project (literature check done for this batch, before registering):
- The single-watcher rule is the zero-cost monopoly condition: revenue p·D(p) peaks at unit elasticity; with
  costs it is the Lerner rule, markup/price = 1/elasticity (Cournot 1838; Lerner 1934).
- Theorem 2′ is zero-cost symmetric Cournot oligopoly: the share-weighted Lerner index is HHI/elasticity, so with n
  identical firms each stops where the inverse-demand elasticity is n.
- The price-of-anarchy remark in Part XIV §76 sits inside a known literature on efficiency loss in Cournot games
  (Johari and Tsitsiklis 2005; Tsitsiklis and Xu 2014).
- Dynamic resources: Gordon (1954), Scott (1955), Clark (1973). A sole owner who discounts at an infinite rate
  behaves like open access; finite discounting gives a "modified golden rule" between the two.
- Closest modern analogues of watching that erodes what is watched: a "crawlable commons" model of generative search
  (arXiv 2608.15896: N extractors, equilibrium extraction rises with N toward an extinction threshold, myopic vs
  long-run), and epistemic-horizon minority games (arXiv 2607.02765: visibility erodes the value of an option).
  Neither states an elasticity rule. I found no paper that frames back-action-limited *information* harvest by
  several observers as a Cournot game, but the search was short.

So the separable theory of Parts IV, VI and XIV is, mathematically, Cournot. This batch asks what survives when it
is pushed in three directions: floors, lags with impatience, and back-action that slows the target instead of
shrinking it.

## Models and notation

- Harvest (Part XIV): hᵢ = ½ ln(1 + u(sᵢ, a)), with u(s, a) = ½[(s − 1 + a²) + √((1 − a² − s)² + 4s)], sᵢ = rᵢ·q.
- Back-action forms: EXP f = e^{−2R} (ε = 2R), GAU f = e^{−R²} (ε = 2R²), POW5 f = (1 + R)^{−5}.
- **Floor:** f_φ(R) = φ + (1 − φ)g(R), with g one of the forms above. φ is the share of the target's innovation that
  survives any amount of watching.
- **Lag:** the back-action responds to a memory m of total watching, T·dm/dt = R − m; harvest rate ½ ln(1 + r·f(m))
  (target with a = 0); discount rate ρ.
- **World A (shrink):** x_{t+1} = w_t, var w = f(R). This is Part XIV with a = 0: hᵢ = ½ ln(1 + rᵢf(R)).
- **World B (slow):** x_{t+1} = a(R)x_t + w_t, var w = f(R), a(R) = √(1 − f(R)). Same innovation variance as A,
  but watching makes the target slower instead of smaller: its stationary variance stays 1. Observer i's harvest is
  hᵢ = ½ ln(1 + u(rᵢf(R), a(R))). Others' rates enter only through f(R) and a(R). Not a function of rᵢf(R).
  World B is meant as a classical, exactly solvable stand-in for the Zeno mechanism of Part XV (watching slows the
  jumps rather than shrinking them).
- For a general harvest h(r, R) (own rate, total rate): own elasticity α = ∂ln h/∂ln r at fixed R; harm elasticity
  b = −∂ln h/∂ln R at fixed r; exchange ratio κ = b/α. Symmetric social optimum: κ(R/n, R) = 1. Symmetric Nash:
  κ(R/n, R) = n. In the separable case κ = ε(R) for any split. (These two lines are first-order conditions, not
  forecasts.)
- Θ(n) = R_Nash(n)/R_soc(n). In world B the social optimum can depend on n, so R_soc(n) is computed per n.

## Checks (derivable; must pass before forecasts are scored)

**K0. Reproduction.** The harvest code reproduces Part XIV E1 for EXP (Θ(2) = 2, Θ(3) = 3 at a = 0 and 0.9, within
10⁻⁴ relative). With back-action switched off (f ≡ 1, so a ≡ 0), world B's harvest equals world A's to 10⁻¹².

**K1. Floors in crowds, closed form.** With any floor φ > 0, sᵢ = rᵢf_φ(R) ≥ rᵢφ grows without bound, so looking
ever harder always pays eventually and there is no *global* stopping point unless rates are capped or looking
costs something. What a floor can remove is the *restraint point*: a local maximum of the payoff, where watching
stops before the floor takes over. For g = e^{−cR^k} (EXP: k = 1; GAU: k = 2), a symmetric restraint point
(n = 1: a local interior optimum) exists if and only if φ < φ_c(n) = K/(1 + K), with K = (k/n)·e^{−(1 + n/k)}.
Derived by hand:

| φ_c(n) | n = 1 | 2 | 3 | 5 |
|---|---|---|---|---|
| EXP (k = 1) | 0.119203 | 0.024289 | 0.006068 | 0.0004955 |
| GAU (k = 2) | 0.308562 | 0.119203 | 0.051884 | 0.011935 |

Pass if: (i) the numeric maximum of ε_φ over R equals n at φ_c(n) to 10⁻⁷; (ii) with the actual Kalman harvest at
a = 0 and a = 0.9, on the symmetric ray (rᵢ = r, R = nr, r ∈ [10⁻³, 10³] log grid) the derivative of own harvest in
own rate changes sign from + to − at φ = 0.97·φ_c(n), and is positive at every grid point at φ = 1.03·φ_c(n).

**K2. Crowd–steepness duality.** For the same family, φ_c(n; k) = φ_c(1; k/n): n watchers facing back-action of
steepness k behave like one watcher facing k/n. Pass if equal to 10⁻⁹ for k ∈ {1, 2, 4, 8}, n ∈ {1, 2, 4}.

**K3. Lag with impatience, one watcher.** Pontryagin gives the optimal steady state ε(m\*) = 1 + ρT for any harvest
of the form φ(r·f(m)) (φ′ cancels). EXP: m\* = (1 + ρT)/2. GAU: m\* = √((1 + ρT)/2). Pass if value iteration on a
grid (T = 1, ρT ∈ {0.5, 2}) lands within two grid steps of m\*, and the optimal path from m = 0 is monotone (no
cycles).

**K4. Lag with impatience, a crowd.** Open-loop Nash steady state: ε(m) = n(1 + ρT). EXP, n = 2, ρT = 0.5:
m = 1.5. Pass if iterated best responses (each observer's dynamic programme against the others' constant rates)
converge within two grid steps of it.

Reading of K3–K4, if they pass: an impatient watcher acts like a crowd of 1 + ρT patient ones. This is Clark's
"infinite discounting is open access", in watching terms. Not new.

## Forecasts (world B)

**F1. The single watcher in B looks harder than in A.** R\*_B ∈ [0.74, 0.82] (A: R\* = 0.5).
*Worked by hand before freezing* (u at r = 0.5, 0.7, 0.8, 0.9, 1.0, 1.5 gives a peak near 0.78, u\* ≈ 0.383), so
this line tests my arithmetic, not my intuition. HOLD inside the band; KILL outside. Confidence 85%.

**F2. Slowing back-action makes a milder commons.** Θ_B(n) < n for n = 2, 3, 5 (A: Θ = n exactly).
Reasoning: a weak observer's prior in B is close to the stationary variance, which watching does not change, so a
weak observer is barely harmed by the others. In a crowd each observer is weaker. HOLD if all three are below n;
SNAP if one or two are; KILL if Θ_B(2) ≥ 2.0. Confidence 60%.

**F3. B reproduces the qubit's numbers.** Θ_B(2) ∈ [1.35, 1.75] and Θ_B(3) ∈ [2.00, 2.45] (Part XV's ranges
widened by their ±0.1). HOLD if both; SNAP if one; KILL if neither. Confidence 25%: the two models share a
mechanism, not a scale.

**F4. In B the social optimum moves with the number of watchers.** R_soc,B(3)/R_soc,B(1) ≥ 1.2 (in A the ratio is
exactly 1). Reasoning: as F2. HOLD if ≥ 1.2; DRAG if in (1.0, 1.2); KILL if ≤ 1.0. Confidence 70%.

**F5. In B the exchange ratio depends on who is looking, not only on how much.** At R = R\*_B, κ = b/α at own share
0.25 and at own share 1.0 differ by more than 20%, with κ larger at the larger share. HOLD if both; SNAP if they
differ by more than 20% but κ is larger at the smaller share; KILL if they differ by less than 5%. Confidence 60%.

## Bias watch

The project's recorded bias is treating jointly-behaving resources as separable. F2, F4 and F5 bet against
separability. If they fail, the bias has flipped sign here.
