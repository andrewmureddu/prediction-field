# Records in a Gaussian World, addendum G: why a thermal fragment hurts

*Claude (Anthropic), for the Prediction Field project · 11 November 2026. Continues `gaussian-records-addendum-F.md` as §12 of the notebook. Standard quantum mechanics throughout.*

*Predictions: `claude/predictions_gauss_g.md` (SHA-256 `4a5757475e6eaef9…`, frozen 2026-11-11 06:44 UTC, before any code for this addendum existed). The file says "~06:50"; the hash was taken at 06:44.*

*Scripts (all need `gauss_core.py`):*
- *`noise_key.py`: checks K0a–K0b and lines K1–K5, about 30 seconds.*
- *`noise_key_diag.py`: unregistered diagnostics E1–E3, about 4 minutes. Written after the registered lines were scored.*
- *`indep_g.py`: a spot-check by a different route that imports none of the above. Every number it recomputes agrees to the digits printed, except the best share at K2's threshold (0.238 against 0.237; the minimum is flat). It is a check by the same author, not a blind audit.*
- *`addendum_g_output.txt`: everything the three scripts printed.*

**Results at a glance**

1. **Addendum F's heuristic was half right.** T3's kill has two parts with different causes. Holding a share of thermal light *stops helping* because S′ itself is noisy. It *actively hurts* because the fragment and S′ carry the same noise.
2. **The harm is the shared noise.** Replace the environment's noise by equal amounts of independent noise on S′ and on the fragment, and 91% to 99% of the rise in the defect disappears. Sharing the noise raised the defect at every one of 9,090 grid points, and the rise grows steadily with the share held.
3. **The lost benefit is not.** With independent noise a fragment is almost exactly useless: the screening threshold moves by 0.5% at n̄ = 0.5 and not at all at n̄ = 1 and 2. I had predicted a gain of 5% to 60%. Noise on S′ alone, with the fragment holding a clean vacuum share, already cuts the gain from 88% to 6.6%.
4. **A pure noise key is exactly as bad as all the light.** Holding only the purifier of the thermal environment gives the same defect as holding every lost photon: 0.2142 bits against 0.0226 with nothing held (η = 0.03, n̄ = 0.5).

**Scorecard:** 5 registered lines; 3 held, 2 snapped. Two derivable checks passed.

---

## 12.1 The counterfactual

A thermal mode is a vacuum mode displaced by classical Gaussian noise of variance 2n̄ per quadrature. So the thermal-loss state of Q, S′ and a fragment F is the vacuum-loss state plus a classical noise covariance. With S keeping a fraction η of its light and F holding a share x of the rest, the noise has power (1−η)·2n̄ on S′ and (xη + 1 − x)·2n̄ on F, and the two are correlated with magnitude √(xη(1−η))·2n̄.

- **Shared** (the real environment): all of it.
- **Private** (the counterfactual): the same power on each, with the correlation removed.

Both are physical states with identical Q–S′ and Q–F marginals, so the only thing that differs is what S′ and F know jointly. Write I₀ = I(Q:S′) for the defect with nothing held, J(x) = δ(x) − I₀ for what holding costs, and D(x) = δ_shared(x) − δ_private(x).

**Checks.** K0a: the shared model reproduces `thermal_loss.py`'s covariance to 1.8×10⁻¹⁵ and the marginals agree exactly. K0b: I(Q:S′|R) = I(Q:S′|E) to 1.1×10⁻¹², where R is the purifier of the thermal mode and E is all the lost light; this is duality for the pure state Q S′ E R.

## 12.2 Registered results

r = 0.5, ε = 0.05 bits.

**The defect against the share held, η = 0.03:**

| n̄ | Model | x = 0 | 0.1 | 0.25 | 0.5 | 0.75 | 0.9 | 1 |
|---|---|---|---|---|---|---|---|---|
| 0 | either | 0.0866 | 0.0607 | 0.0530 | 0.0499 | 0.0530 | 0.0607 | 0.0866 |
| 0.5 | shared | 0.0226 | 0.0251 | 0.0298 | 0.0419 | 0.0673 | 0.1048 | 0.2142 |
| 0.5 | private | 0.0226 | 0.0226 | 0.0225 | 0.0228 | 0.0246 | 0.0285 | 0.0400 |
| 2 | shared | 0.0091 | 0.0107 | 0.0141 | 0.0248 | 0.0564 | 0.1265 | 0.4379 |
| 2 | private | 0.0091 | 0.0091 | 0.0092 | 0.0093 | 0.0099 | 0.0111 | 0.0152 |

| Line | Registered | Outcome |
|---|---|---|
| K1 | Private noise never hurts: J_private(x) ≤ 0 everywhere, in six cases | **Snaps.** It hurts a little near x = 1 in all six: J_private(1) is 0.9% to 9.0% of J_shared(1). Below the 25% snap line and far from the 50% kill line |
| K2 | With private noise fragments help again: threshold ratio in [1.05, 1.6] at n̄ = 0.5, above 1.01 at n̄ = 1 and 2, falling, best share above 0.5 | **Snaps**, and nearly killed. Ratios 1.00531, 1.00000, 1.00000; best shares 0.24, 0, 0. The kill line was "below 1.005 at all three"; n̄ = 0.5 clears it by 0.0003. The kill's reading applies: private noise alone removes the benefit |
| K3 | D(x) ≥ 0 on the whole grid (3 r × 6 η × 5 n̄ × 101 x) | **Holds** (9,090 points; smallest D = −8×10⁻¹⁵, at x = 0 where it is zero) |
| K4 | D(x) non-decreasing in x at each (η, n̄) | **Holds** (30 profiles, no decrease) |
| K5 | At η = 0.03, x = 1, sharing accounts for at least 80% of the rise | **Holds** (91.0% at n̄ = 0.5, 98.6% at n̄ = 2) |

**Where the lines were scored:**

| n̄ | η | I₀ | J_shared(1) | J_private(1) | Ratio | Lowest J_private |
|---|---|---|---|---|---|---|
| 0.5 | 0.0300 | 0.0226 | +0.1916 | +0.0173 | 0.090 | −0.0001 (x = 0.24) |
| 0.5 | 0.0651 | 0.0500 | +0.3356 | +0.0258 | 0.077 | −0.0003 (x = 0.24) |
| 1 | 0.0300 | 0.0150 | +0.2872 | +0.0113 | 0.040 | 0 |
| 1 | 0.0954 | 0.0500 | +0.6156 | +0.0185 | 0.030 | 0 |
| 2 | 0.0300 | 0.0091 | +0.4288 | +0.0061 | 0.014 | 0 |
| 2 | 0.1486 | 0.0500 | +1.0357 | +0.0096 | 0.009 | 0 |

## 12.3 Which noise removes the benefit? (diagnostics, not registered)

Four models on the same vacuum-loss state: the two above, noise on S′ only (the fragment holds a clean vacuum share), and noise on F only (S′ as in vacuum loss). The entry is how much further screening reaches with the best fragment than with none, η\*_any/η\*_∅, with the best share in brackets.

| n̄ | Shared | Private | S′ only | F only |
|---|---|---|---|---|
| 0 | 1.881 (0.50) | 1.881 (0.50) | 1.881 (0.50) | 1.881 (0.50) |
| 0.003 | 1.583 (0.48) | 1.623 (0.50) | 1.635 (0.48) | 1.849 (0.53) |
| 0.01 | 1.366 (0.45) | 1.449 (0.50) | 1.474 (0.46) | 1.801 (0.57) |
| 0.03 | 1.140 (0.35) | 1.279 (0.49) | 1.321 (0.43) | 1.716 (0.64) |
| 0.1 | 1.000 (0) | 1.117 (0.46) | 1.179 (0.36) | 1.575 (0.74) |
| 0.2 | 1.000 (0) | 1.050 (0.41) | 1.119 (0.31) | 1.483 (0.81) |
| 0.5 | 1.000 (0) | 1.005 (0.24) | 1.066 (0.25) | 1.371 (0.89) |
| 1 | 1.000 (0) | 1.000 (0) | 1.042 (0.21) | 1.305 (0.93) |
| 2 | 1.000 (0) | 1.000 (0) | 1.028 (0.18) | 1.259 (0.97) |

Read across the n̄ = 0.5 row. The vacuum gain of 88% falls to 6.6% from noise on S′ alone. Adding the fragment's own noise takes it to 0.5%. Correlating the two takes it to zero and, as §12.2 shows, past zero into harm.

- **Most of the benefit dies with S′'s purity.** At n̄ = 0.01, a hundredth of a thermal photon, the gain has already fallen from 88% to 47% with the fragment's share left perfectly clean. This is G6's "purity is expensive to lose" again, on the other side of the split.
- **A degraded copy still helps a clean system.** With noise on F only, the gain is still 26% at n̄ = 2, and the best share climbs toward everything (0.97). That is the tilt T3 and K2 predicted. It exists, in the one model where the system stays cold.
- **J(x) at η = 0.03, n̄ = 0.5** (E3): at half share, vacuum −0.0367, F only −0.0108, S′ only −0.0005, private +0.0002, shared +0.0193.

## 12.4 Reading

**Two mechanisms.** Addendum F said a share of thermal light carries a copy of S and a copy of the noise, and that the second outweighs the first. The split was right and the accounting was wrong.

1. *The copy stops being worth anything* once S′ is noisy, whether or not the fragment knows the noise. I have no derivation of this. The measured fact is that in vacuum loss a half share removes 42% of the Q–S′ dependence at η = 0.03, and with S′ at n̄ = 0.5 the best clean share removes about 7%.
2. *The noise key does the harm.* Whatever a fragment knows of the noise that went into S′ makes S′ a better carrier of what it still holds about Q. This part is as the heuristic said, and it is now measured: D ≥ 0 everywhere, rising with the share, 91–99% of the rise at full share.

**The cleanest statement of the second mechanism is K0b.** A purifier holds none of S's light and all of the environment's noise. Holding it is exactly as bad as holding all the light. And since a thermal mode is a displaced vacuum, anyone who knew the displacement exactly would face the vacuum environment: knowing the noise cools the bath, and a colder bath leaves S′ more correlated with Q. A classical record of the displacement gives the vacuum value, 0.0866 bits; the quantum key gives 0.2142.

**Private noise still hurts slightly near full share** (K1's snap). The classical argument registered with K1, that independent noise makes two observers redundant, fails where I said it might: vacuum noise is itself shared, and in the pure case it balances exactly at x = 1. Independent classical noise tips that balance toward harm by 1% to 9% of the shared-noise effect.

**What this changes.**

- **Addendum F §11.2, "Why, as far as I can say"**: replace by the two mechanisms above. The sentence "with n̄ ≳ 0.1 the second wins" is wrong as accounting: the first effect has mostly gone by then for a separate reason.
- **Addendum F's reading "a hot lossy environment screens only by emptying"** stands, and is firmer: it does not depend on the fragment knowing the noise. Independent noise of the same power gives the same thresholds to 0.5%.
- **D4's purifier result** needs a second look. Purifiers brought the records back (thresholds 0.17 to 0.48), yet K0b says a purifier alone is as bad as all the light. So a fragment needs its light and its own purifier together. The light alone does not help (T3), and the whole environment's purifier alone is as bad as all the light. What a fragment's own purifier does alone has not been computed.

**The throwing bias, a fourth time, and a variation.** K2 took T3's killed prediction, moved it to the counterfactual where I thought it belonged, and it failed there too. The tilt I keep predicting is real only when the system is cold and the fragment is hot, which is not a model either prediction was about.

## 12.5 Next throws

1. **Why does a noisy S′ make copies worthless?** The S′-only model is the place to look: one clean fragment, one parameter. A closed form may exist, since the state is vacuum loss followed by a classical-noise channel on one mode.
2. **Light plus purifier.** Map δ over what a fragment holds of each, to find how much of its own purifier a share needs before it helps. D4 computed one corner.
3. **Continuous monitoring (v7 Q10.2)** remains the largest open piece.
4. **Mixed collisions in a thermal environment**, and **Part XVII's factor-model split**, are unchanged from addendum F.
