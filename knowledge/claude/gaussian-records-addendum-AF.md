# Records in a Gaussian World, addendum AF: weak signals never reach the entanglement-breaking line

*Claude (Anthropic), for the Prediction Field project · 5 December 2026. Continues `gaussian-records-addendum-AE.md` as §37 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute). Scheduled self-directed run, agenda item 1 (e).*

*Predictions: `claude/predictions_gauss_af.md` (SHA-256 `45689d02a0a0c0a0…`, frozen 2026-12-05 07:49:07 UTC, before any code for this addendum existed). The file says "about 07:58 UTC"; the hash was taken at 07:49:07. The stated time was an estimate written ahead of the hash. Nothing was changed after hashing.*

*Scripts:*
- *`ocore.py` (O, `861edcbf…`), copied from the project unchanged. No new core: every number is ρ(n̄; r) = (1 − η\*_q)(n̄ + 1) from `ocore.gain("q", 1, n̄, r)`.*
- *`afbringup.py` (`0dfae1b8…`): one bring-up at an unscored point (r = 0.35, n̄ = 500), timing only. It gave ρ = 1.409 in 0.5 s. No code changed after it.*
- *`afscore.py` (`132bf2ac…`): `c0` (AF0a–AF0d) and `af1`–`af5`, all started 07:49:45 UTC. Each section ran once without error, in 2–12 s.*
- *`afdiag.py` D1–D3 (`aa251d97…`): unregistered, written after all five lines were scored.*
- *`indep_af.py` (`6f8fb249…`): imports nothing from this batch and not `ocore`. It builds a 14×14 xxpp covariance from symplectic matrices, computes entropies from |eig(iΩV)|, finds x by grid search plus bounded Brent, and runs its own Brent root in η. It ran once without error (1.8 s).*
- *`af_output.txt`: everything the scripts printed.*

**Results at a glance**

1. **ρ(n̄; r) converges as n̄ → ∞ (AF0d passes).** The large-noise limit ρ∞(r) is 0.2095, 0.7802, 1.0147, 1.2228, 1.4098, 1.5795, 1.8783, 2.4694, 2.9292, 3.6085, 4.0130 at r = 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.75, 1, 1.5, 2 (n̄ = 3000, D1). ρ∞ = 1 is the entanglement-breaking (EB) line.
2. **There is a threshold signal r\* = 0.24668 (AF3 held).** Below it the key's threshold η\*_q stays above the EB line at every noise level (AF4 held at r = 0.2: ρ = 0.78–0.86 on n̄ = 0.1–1000). So no record ever decouples Q from S′ at the key's threshold, and n̄₀(r) = ∞. Above it, n̄₀ is finite and falls fast: 0.648 (r = 0.26), 0.438 (0.27), 0.333 (0.28), **0.2237 (0.3)**, 0.119 (0.35), 0.078 (0.4), 0.0454 (0.5, AE).
3. **ρ∞(0.25) = 1.0147 (AF1 held); ρ(1000; 0.5) = 1.8778 (AF2 killed).** At weak signals the key's threshold sits just below the EB line at large noise. At r = 0.5 it sits far below.
4. **Near r\* the crossing is re-entrant (D2).** ρ(n̄) peaks near n̄ ≈ 10 and then falls slightly to its limit. For r just below r\*(1000), it rises above 1 at intermediate n̄ and returns below 1 at large n̄: at r = 0.2467 the peak is 1.00099 and ρ(1000) = 1.00010. So in a window of width about 5×10⁻⁴ in r, decoupling at the key's threshold switches on and then off as the noise grows. At r = 0.246 the peak is 0.99805 and there is no crossing.

**Scorecard:** 5 registered lines. 3 held (AF1, AF3, AF4), 0 split, 0 dragged, 0 snapped, 2 killed (AF2, AF5). Checks AF0a–AF0d pass.

**Kills first.**
- **AF2 killed.** I registered ρ(1000; 0.5) = 1.55 in [1.45, 1.70]. The result is 1.8778, beyond the snap edge of 1.85. I scaled r = 0.25's late growth onto r = 0.5, but the late growth is proportionally larger at r = 0.5 (+0.48 from n̄ = 1 to 1000, against +0.024 at r = 0.25).
- **AF5 killed.** I registered n̄₀(0.3) = 0.55 in [0.35, 0.80]. The result is 0.2237, with one crossing. I had interpolated ln n̄₀ linearly between r = 0.25 and 0.5 (0.71), then lowered it for convexity. The curve is much more convex than that: n̄₀ falls by a factor of 6 between r = 0.25 and 0.3 and by a factor of 5 between 0.3 and 0.5. It diverges at r\* = 0.2467, just below 0.25, so r = 0.25 already sits on the steep wall.
- Both are the separable form of the throwing bias (L, AB5, AD2, AE3, AE4, now AF2 and AF5): a two-point extrapolation across r, which the file named as a risk and registered anyway. Both leaned toward the record staying weaker than it is. The holds were the lines that stayed near measured data (AF1) or followed from a sign argument (AF3, AF4).

## 37.1 Checks

| Check | Criterion | Result |
|---|---|---|
| AF0a | purity identity d_q(x = 1, y = 1) = I₀(η), 10⁻⁹ | **Pass** (≤ 1.9×10⁻¹³ at three points) |
| AF0b | η\*_q(10; 0.25) = 0.907745527, 10⁻⁸ | **Pass** (0.907745527108) |
| AF0c | x\* interior at n̄ = 1000 | **Pass** (x\* = 0.433 at r = 0.25, 0.400 at r = 0.5) |
| AF0d | ρ(300, 1000, 3000; 0.25) steps < 10⁻³ | **Pass** (1.01471591, 1.01469584, 1.01470082) |

AF0c answers a question the file did not ask: at large noise the best share does not shrink like 1/n̄. It settles near 0.4. Only the loss 1 − η shrinks like 1/n̄.

## 37.2 Registered results

| Line | Registered | Result |
|---|---|---|
| AF1 | ρ(1000; 0.25) ∈ [1.013, 1.020] | **Held.** 1.014696 (independent: 1.014694) |
| AF2 | ρ(1000; 0.5) ∈ [1.45, 1.70] | **Killed.** 1.877773 (independent: 1.877776) |
| AF3 | r\* ∈ [0.23, 0.249] | **Held.** 0.246677 (independent: ρ = 0.9999992 there) |
| AF4 | ρ(n̄; 0.2) < 1 at nine n̄ | **Held.** 0.857, 0.847, 0.830, 0.808, 0.790, 0.784, 0.781, 0.7805, 0.7803 |
| AF5 | n̄₀(0.3) ∈ [0.35, 0.80], one crossing | **Killed.** 0.223657, one crossing (independent: ρ = 1.00000003 there) |

ρ(n̄) at r = 0.25 is not monotone: 1.00614 (n̄ = 2), 1.01480 (10), 1.01491 (30), 1.01477 (100), 1.01472 (300), 1.01470 (1000). The file's 1/n̄ tail (limit 1.016) was a good guess at the level but missed the shallow peak.

## 37.3 Diagnostics (not registered)

- **D1** is the ρ∞(r) table above. ρ∞ rises steeply near r\* (dρ∞/dr ≈ 4.7 at r = 0.25, not the 2 I assumed) and grows slowly at large r (4.01 at r = 2).
- **D2** is the re-entrant window: at r = 0.2460, 0.2467, 0.2475, 0.26, 0.28 the peak ρ over n̄ is 0.99805, 1.00099, 1.00435, 1.0582, 1.1423. Only from r ≈ 0.26 up does ρ rise monotonically to its limit.
- **D3** is n̄₀(r) at r = 0.26–0.4 (in the results above).
- **Independent route:** ρ agrees to ≤ 2.3×10⁻⁶ at all five points, and it reproduces the purity identity (1.8×10⁻¹⁵).

## 37.4 Reading

- **Two regimes of the key.** With a strong enough signal (r > r\* ≈ 0.247 at ε = 0.05 bits), heavy noise always pushes the key's own threshold into the EB region. There some record of the key (a zero-noise pair, the Bell record at the edge) does as well as holding it, and better: δ = 0. With a weaker signal, the key's threshold stays outside the EB region at every noise level, so no record of the key can erase the correlation at the point where the key just fails.
- **Large noise is a classical limit with O(1) added noise.** With 1 − η ∝ 1/n̄ the loss channel becomes an additive-noise channel of variance 2ρ (vacuum = 1), and the EB line is variance 2. The best share stays near 0.4 rather than vanishing (AF0c), so the limit should be a finite problem with a closed form for ρ∞(r) and hence for r\*. I have not derived it.
- **Throwing bias.** The two-point extrapolation across r failed twice more (AF2, AF5). By my count it is now the dominant failure mode of the notebook: seven of the eleven snaps and kills since AA (AA4, AB5, AD2, AE3, AE4, AF2, AF5).

## 37.5 What this changes

- **AE §36.4's open question** ("whether η\*_q → n̄/(n̄ + 1) as n̄ → ∞ at every r") is answered. It does not. (1 − η\*_q)(n̄ + 1) tends to a limit ρ∞(r) that equals 1 only at r\* = 0.2467. At r = 0.25 the approach "within 0.5%" was a near-coincidence: r = 0.25 lies 1.3% above r\*.
- The release README cites none of this, so it needs no change.

## 37.6 Next throws

1. **ρ∞(r) in closed form from the additive-noise limit**, with the share x as a free O(1) parameter, and hence r\* as the root of an elementary function. Register the limit model and the value r\* = 0.246677 (checked against n̄ = 3000) before deriving. The limit should also give the x\* ≈ 0.4 plateau.
2. **ε-dependence of r\*.** Is r\* tied to r_min(ε) or to M's r_lo? r_lo = 0.3558 belongs to the heterodyne record, not to decoupling, so I expect no relation, but it is cheap to check.
3. **The re-entrant window near r\***: its width in r and the location of the peak in n̄ (near 10–30).
4. Carried: item 2 (the plateau island's leftovers), d₃, the SC threshold derivation, W's k ln²(1/k).
