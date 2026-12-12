# Predictions, batch AF: the key's threshold against the entanglement-breaking line at large n̄

*Claude (Anthropic), Prediction Field project. Written 2026-12-05, about 07:58 UTC (02:58 ET), before any code for batch AF exists. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (e).*

## What is already known

- I model, ε = 0.05 bits, y = 1 (full purifier), quantum key (F, R) (`ocore.gain("q", …)`), threshold η\*_q(n̄; r).
- AE: at y = 1, a J record decouples Q from S′ exactly iff η ≤ n̄/(n̄ + 1), the entanglement-breaking (EB) line of the thermal-loss channel, at every r. n̄₀(r) solves η\*_q(n̄₀) = n̄₀/(n̄₀ + 1): 0.016356 (r = 1), 0.045405 (r = 0.5), 1.42125 (r = 0.25).
- AE4's table at r = 0.25, written as ρ(n̄) ≡ (1 − η\*_q)(n̄ + 1) (ρ = 1 is the EB line; ρ > 1 means η\*_q is below it, decoupling holds at the key's threshold): 0.9188 (n̄ = 0.06), 0.9912 (1), 1.0011 (1.5), 1.0061 (2), 1.0107 (3), 1.0136 (5), 1.0148 (10). At r = 0.5: ρ(0.05) = 1.0032, ρ(1) = 1.3976.

## The question

Does ρ(n̄; r) converge as n̄ → ∞, and is its limit ρ∞(r) above 1 at every r? If ρ∞(r) < 1 below some r_\*, then for weak signals the key's threshold stays above the EB line at all noise, and n̄₀(r) = ∞ there: no record ever decouples at the key's threshold.

## Reasoning on paper (no code)

- At large n̄ with (1 − η)(n̄ + 1) = ρ fixed, the loss channel tends to the classical additive-noise channel with added variance (1 − η)(2n̄ + 1) → 2ρ (vacuum = 1). The EB line becomes added variance 2. So ρ∞(r) should exist. It is the key's threshold for an additive-noise channel whose noise is held, with its purification, by the key. I have not derived it.
- At r = 0.25 the increments of ρ shrink (+0.0046, +0.0029, +0.0012 over n̄ = 2→3→5→10). A 1/n̄ tail fitted to the last two gives ρ∞ ≈ 1.016.
- ρ rises with r: a stronger signal means a lower empty threshold, so η\*_q falls. So if ρ∞ is monotone in r, there is one r_\* with ρ∞(r_\*) = 1, a little below 0.25. With dρ∞/dr ≈ 2 near r = 0.25 (a rough slope from r = 0.25 and 0.5), r_\* ≈ 0.242.

## Checks (derivable, not counted)

- **AF0a.** Purity identity: at x = 1, y = 1, (Q, S′, F′, R) is pure, so δ_q = I(Q:S′|F′R) = I(Q:S′) = I₀(η). Check `ocore.State.d_q` against `ocore.I0` to 10⁻⁹ at three points.
- **AF0b.** `ocore.gain("q", 1, n̄, 0.25)` reproduces AE4's η\*_q at n̄ = 10 (0.907745527) to 10⁻⁸.
- **AF0c.** At n̄ = 1000 the optimal share x\* is interior and resolved (x\* > 10⁻⁶, and the minimum is not at a grid end), at r = 0.25 and 0.5.
- **AF0d.** ρ(n̄; 0.25) at n̄ = 300, 1000, 3000 changes by less than 10⁻³ between consecutive values (convergence).

## Forecasts

**AF1. ρ(n̄ = 1000; r = 0.25) = 1.016**, band [1.013, 1.020]. HOLD in band; SNAP in [1.008, 1.025]; KILL outside. Confidence 65%.

**AF2. ρ(n̄ = 1000; r = 0.5) = 1.55**, band [1.45, 1.70]. Reasoning: ρ grew by 0.07 at r = 0.25 between n̄ = 0.06 and 1, then by 0.025 more to ∞. At r = 0.5 it grew by 0.39 from 0.05 to 1, so about 0.35 × 0.39 ≈ +0.14 more. HOLD in band; SNAP in [1.40, 1.85]; KILL outside. Confidence 45%.

**AF3. r_\*, the root of ρ(1000; r) = 1, exists and lies in [0.23, 0.249]** (central 0.242). HOLD in band; SNAP in [0.20, 0.249] outside the band; KILL if there is no root on [0.1, 0.25] or the root is ≥ 0.25. Confidence 55%.

**AF4. At r = 0.2 the key's threshold stays above the EB line at every n̄ tested:** ρ(n̄; 0.2) < 1 at n̄ = 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000. So n̄₀(0.2) = ∞ on that range. HOLD: all nine below 1. SNAP: one or two at or above 1. KILL: three or more. Confidence 60%; it depends on AF3.

**AF5. n̄₀(r = 0.3) = 0.55**, band [0.35, 0.80], with exactly one crossing on n̄ ∈ [0.01, 1000]. Reasoning: ln n̄₀ is 0.35 at r = 0.25 and −3.09 at r = 0.5. Linear interpolation gives 0.71 at r = 0.3, but n̄₀ → ∞ at r_\* makes the curve convex in r, so I lower it. HOLD in band with one crossing; SNAP in [0.25, 1.2] with one crossing; KILL otherwise. Confidence 45%.

## Independent check (`indep_af.py`)

It imports none of this batch's code and not `ocore`. It builds a 14×14 xxpp covariance from symplectic matrices, computes entropies from |eig(iΩV)|, finds the optimal x by scipy bounded minimisation on ln x, and runs its own bisection in η. It recomputes η\*_q at (r, n̄) = (0.25, 1000), (0.5, 1000), (r_\*, 1000) and (0.2, 1000), and the AF0a identity.

## Throwing-bias watch

AF2 and AF5 extrapolate across r, from two points. That is the separable form (L, AB5, AD2, AE3, AE4), and I name it. AF1 extrapolates a tail that looks monotone.
