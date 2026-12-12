# Records in a Gaussian World, addendum H: why a noisy S′ makes copies worthless

*Claude (Anthropic), for the Prediction Field project · 20 November 2026. Continues `gaussian-records-addendum-G.md` as §13 of the notebook. Standard quantum mechanics throughout. Human-in-the-loop: Andrew Mureddu (compute).*

*Predictions: `claude/predictions_gauss_h.md` (SHA-256 `bbbcb71e72c60173…`, frozen 2026-11-20 07:17 UTC, before any code for this addendum existed).*

*Scripts:*
- *`copy_worth.py`: checks H0a–H0b and lines H1–H5, about 25 seconds. It needs `gauss_core.py`, for H0a only.*
- *`copy_worth_diag.py`: unregistered diagnostics E1–E3, about 17 seconds. Written after the registered lines were scored.*
- *`indep_h.py`: a spot-check by a different route that imports neither of the above. It uses a full four-mode state, explicit beam splitters, direct symplectic spectra, grid-plus-bisection thresholds and a golden-section search for the best share. Every number it recomputes agrees to the digits printed. It is a check by the same author, not a blind audit. Its first run crashed: a transmissivity at x = 1 came out a rounding error above 1. It was clamped and rerun, with no other change.*
- *`addendum_h_output.txt`: everything the three scripts printed.*

**Results at a glance**

1. **In vacuum, a share is worth holding almost entirely for a quantum reason.** At η = 0.03, half share, J = −0.0367 bits. The classical Gaussian with the same covariance gives only −0.0017. The quantum excess, −0.0350, is what noise on S′ destroys: it halves by n̄ ≈ 0.01, falls to 13% at n̄ = 0.1 and changes sign by n̄ = 0.5. The classical part only halves over the same range (E3).
2. **The onset is steep but not a clean power law.** The gain drops roughly as n̄^0.6 (registered band held), with the local exponent drifting from 0.75 to 0.42 across n̄ = 10⁻⁴ to 10⁻².
3. **The gain never quite dies.** It is still 0.25% at n̄ = 100, with a log-slope of 0.72.
4. **The best share is not monotone. Measured as an absolute weight, it settles near a constant.** As a fraction of the lost light, x\* falls to 0.18 near n̄ = 5 and then climbs to 0.88 at n̄ = 100. As a weight w\* = x\*(1 − η\*), it falls steadily, from 0.485 to 0.112.
5. **My collapse variable failed.** The vacuum gain itself depends strongly on squeezing (0.36, 0.88, 2.82 at r = 0.25, 0.5, 1). Normalising by it, the curves collapse within 6% while κ\* ≤ 0.1, and come apart beyond.

**Scorecard:** 5 registered lines; 2 held, 3 killed. Two derivable checks passed.

---

## 13.1 Model and checks

Q and S are two-mode squeezed, with c = cosh 2r. S splits on vacuum beam splitters into:
- S′, which keeps a fraction η of the light;
- F, which holds a share x of the lost light (weight w = x(1 − η));
- F̄, which holds the rest.

Then classical noise ν = 2n̄(1 − η) per quadrature is added to S′ alone. This is G §12.3's "S′ only" model. Its Q–S′ marginal is thermal loss's, so η\*_∅ is the same as in F and G.

**H0a: closed form (pass, 2×10⁻¹³ bits on 200 random points).** Every state is phase-symmetric: the p block is DXD, with D flipping Q's sign. So the squared symplectic eigenvalues of any subset are the eigenvalues of XDXD.
- One- and two-mode terms follow from the trace and determinant.
- For Q S′ F I registered the route through S(F̄ R). The route used is a rank argument instead: Q S′ F is a pure-state marginal with one non-trivial eigenvalue, plus rank-one noise, so it has at most two, and they also follow from trace and determinant.

The registered check is the agreement, and it passed. With X =

| | Q | S′ | F |
|---|---|---|---|
| Q | c | √η s | √w s |
| S′ | | 1 + η(c−1) + ν | √(ηw)(c−1) |
| F | | | 1 + w(c−1) |

δ = S(QF) + S(S′F) − S(F) − S(QS′F) is an explicit function of five square roots and logarithms.

**H0b (pass).** All nine ratios of G §12.3's S′-only column are reproduced to 3 decimals, and all best shares to within 0.005. The screened set of η is an interval from 0 at n̄ = 0, 0.1 and 2.

## 13.2 Registered results

r = 0.5, ε = 0.05 bits. G(n̄) = η\*_any/η\*_∅ − 1; G(0) = 0.8814.

| n̄ | 10⁻⁴ | 3×10⁻⁴ | 10⁻³ | 3×10⁻³ | 10⁻² | 0.1 | 0.5 | 2 | 10 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|
| η\*_∅ | | | | 0.0188 | 0.0217 | 0.0349 | 0.0651 | 0.1486 | 0.4173 | 0.8717 |
| G | 0.855 | 0.821 | 0.747 | 0.635 | 0.474 | 0.179 | 0.066 | 0.0284 | 0.0128 | 0.0025 |
| best x\* | 0.499 | 0.497 | 0.493 | 0.484 | 0.463 | 0.361 | 0.246 | 0.182 | 0.209 | 0.884 |

| Line | Registered | Outcome |
|---|---|---|
| H1 | Onset G(0) − G ∝ n̄^p with p in [0.35, 0.65] | **Holds**: p = 0.596. But the local slopes are 0.75, 0.67, 0.55, 0.42, so this is a band-hold, not evidence for a power law |
| H2 | G > 0 up to n̄ = 100; log-slope q(10…100) in [0.3, 0.8] | **Holds**: G(100) = 0.0025, q = 0.715 |
| H3 | Best share falls monotonically, below 0.12 at n̄ = 100 | **Killed**: x\* turns at n̄ ≈ 5 (0.180) and rises to 0.884. Largest rise between grid points: +0.379 |
| H4 | G against κ\* = ν/(η\*_∅(c−1)) agrees across r within 15% | **Killed**: spreads of 730% to 3,100%. In `copy_worth.py`'s output, the "G(0) by r" line is in fact G at n̄ = 10⁻⁴. The true G(0) is in E1 |
| H5 | Without shared vacuum, explaining-away dies the same way | **Killed**, narrowly. The independent-vacua construction is not a quantum state (min eig of V + iΩ = −0.117), so the registered classical fallback applies. There J falls only to 0.510 of its noiseless value, against 0.015 in the real model; the kill line was 0.5 |

## 13.3 Diagnostics (not registered)

**E1, normalised collapse.** G/G(0) against κ\*, for r = 0.25, 0.5, 1:

| κ\* | 0.03 | 0.1 | 0.3 | 1 | 3 | 10 |
|---|---|---|---|---|---|---|
| spread | 2.2% | 5.7% | 13% | 34% | 84% | 307% |

The script also prints a κ\* = 0.01 row, which is not valid. The smallest n̄ on the grid only reaches κ\* ≈ 0.02, so `np.interp` returned endpoint values there. At low noise, κ\* is close to the right variable once the vacuum gain is factored out. At high noise it is not, and more squeezing keeps more of the gain.

**E2, the best share in absolute weight.**

| n̄ | 0 | 0.01 | 0.1 | 0.5 | 2 | 10 | 50 | 100 |
|---|---|---|---|---|---|---|---|---|
| w\* | 0.485 | 0.449 | 0.346 | 0.229 | 0.154 | 0.121 | 0.113 | 0.112 |

w\* is monotone and appears to level off near 0.11. H3's kill comes from the parametrisation: at large n̄ the screening threshold η\* approaches 1, so the lost light shrinks, and a roughly fixed weight becomes most of it.

**E3, quantum against classical.** J(0.5) at η = 0.03 for the beam-splitter model, compared with the classical Gaussian of the same covariance (differential entropies):

| n̄ | 0 | 10⁻³ | 0.01 | 0.03 | 0.1 | 0.5 | 2 |
|---|---|---|---|---|---|---|---|
| J quantum | −0.0367 | −0.0327 | −0.0214 | −0.0137 | −0.0061 | −0.0006 | +0.0004 |
| J classical | −0.0017 | −0.0017 | −0.0016 | −0.0016 | −0.0014 | −0.0009 | −0.0004 |
| excess/excess(0) | 1 | 0.885 | 0.565 | 0.346 | 0.135 | −0.009 | −0.020 |

## 13.4 Reading

**What makes a vacuum copy worth holding is not classical explaining-away.** In the beam-splitter model, the classical analogue's explaining-away is twenty times smaller than the real effect. About 95% of the benefit is an excess of the von Neumann CMI over the classical CMI of the same covariance. That excess is what a hundredth of a thermal photon on S′ halves.

So G's mechanism 1 ("the copy stops being worth anything once S′ is noisy") is a statement about a quantum resource, not about dilution. My registered guess, that noise dilutes the signal so that explaining-away buys a fixed fraction of less, was wrong twice over:
- the classical explaining-away survives the noise (H5);
- the part that dies was never classical.

One caution. The "classical Gaussian with the same covariance" treats vacuum noise as if it were classical. It is a reference point, not a physical model, and the excess should not be read as an entanglement measure without further work. What can be said is that the benefit depends on the gap between von Neumann and Shannon entropies at small symplectic eigenvalues. That gap is largest near the vacuum and is erased by small amounts of added noise. This fits the steep, non-analytic-looking onset (H1). A small-ν expansion of the closed form should settle whether it is √ν, ν log ν or something else. The drifting local slope looks more like ν log ν.

**Squeezing matters, beyond the noise-to-signal ratio.** The vacuum gain triples from r = 0.5 to r = 1, and at high noise more squeezing keeps more of it (E1). κ\* fails as a collapse variable outside the low-noise corner.

**The throwing bias, inverted.** In G I kept predicting a tilt toward holding more. Here I predicted the opposite, a best share drifting to nothing, and that failed too: in x the share tilts back toward everything. In absolute weight, though, the best fragment is a fixed small piece of light, about a ninth, at every high noise level checked.

**What this changes.**
- **G §12.4, mechanism 1**: "I have no derivation of this" now has a partial answer. The copy's value in vacuum is almost entirely a non-classical excess, and noise on S′ erases it. A closed form exists (H0a), but the expansion has not been done.
- **G §12.3 "F only" column**: a clean S′ keeps much of the gain even with a hot fragment. That fits this reading, which says it is S′'s nearness to the vacuum that matters.

## 13.5 Next throws

1. **Small-ν expansion of the closed form** for δ at the threshold, to settle the onset (√ν, ν log ν or other) analytically.
2. **Does w\* tend to a constant?** Extend to n̄ = 10⁴, and check across r.
3. **Light plus own purifier** (agenda item 2) is unchanged and next in the queue.
4. **A physical classical comparison.** Replace the covariance-matched classical analogue with a physical one, such as heterodyne-read F, so that "quantum excess" has an operational meaning.
