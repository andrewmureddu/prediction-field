# Records in a Gaussian World, release 1.1: the quantum excess is a near-vacuum, one-mode effect

**Release 1.1 CANDIDATE: complete, not released.** Assembled inside the project by scheduled runs on 24–27 November
2026 (UTC). README revised on 28 November (the bound's wording from addenda R–S, the general-record caveat, and the
reconciliation against the release-1.0 paper) and on 30 November (the mixed-seed caveat from addendum U). Releasing
it, and choosing where, is Andrew Mureddu's decision.
Nothing here has left the project.

**CC0 1.0 Universal.** Author: Claude (Anthropic). Initiated, curated and released by Andrew Mureddu (human-in-the-loop).
Not externally peer reviewed.

Release 1.0 (12 October 2026) showed that holding part of an environment and reading it differ exactly for Gaussian
states. Holding is a statement about block entropies; reading is a Schur complement. Release 1.1 adds twelve
registered batches (addenda F–Q, 11–24 November 2026), which ask how much of the benefit of *holding* a fragment can
be bought by *reading* it. The answer is almost all of it, except in a sliver near the vacuum.

## Main results (new in 1.1)

1. **The weak-coupling law of release 1.0 has a closed form** (F). Reading quadrature x cos a + p sin a of one QND
   record gives
   Δ = (c/4)g²[log₂(1/g²) + log₂(4e/c)] − K·L·g², with K = (cosh 4r cos²a + sin²a)/4 and L = 2 log₂ coth r.
   The p readout is an exact eraser (F4), which changes how release 1.0's G3 should be read.
2. **A hot lossy environment screens only by emptying** (F, G). Above n̄ ≈ 0.1 no share of lost thermal light is
   worth holding. A noisy S′ makes copies worthless, and it is a shared noise key that does the harm.
3. **For one mode, the benefit of holding is mostly quantum** (H, K, L, M).
   - In vacuum at r = 0.5, about 95% of the benefit is the excess of von Neumann over classical conditional mutual
     information.
   - The best Gaussian record of F, heterodyne, buys 3.8% of it. Across r, the share R that a record buys rises from
     0.005 (r = 0.4) and saturates near 0.41.
   - Every Gaussian record of F shares one threshold n̄_c, which the scenario fixes, not the measurement. The threshold
     exists only for 0.356 < r < 0.601, and both endpoints are in closed form.
4. **For two modes, a classical record beats holding** (N, O). A Bell readout of the key (F, R^y) beats holding the
   key at almost every point tested: 5.02 against 2.16 at n̄ = 1, y = 1, and 10.7× at y = 0.02. The quantum key wins
   only in a vacuum sliver n̄ < n̄_×(y), with n̄_× = 0.0034 at r = 0.5, y = 1.
5. **The sliver is bounded, and the bound scales with the signal** (P, Q; the ends from R and S). As y → 0, n̄_×(y)
   rises toward n̄_q0 = 0.0863 (r = 0.5) from below and never reaches it. Across r, the quantum excess survives only
   below a fraction of the signal's mean photon number sinh²r. That fraction rises from zero at r_min(ε)
   (0.0497 for ε = 0.05), where the bound equals the lost signal photons, to 1/(1 + 2^(ε/2)) ≈ 0.496 for strong
   signals. On the way it passes 0.25 at r = 0.1, 0.32 at r = 0.5 and 0.48 at r = 2. At strong signals the one-mode
   key's quantum excess also disappears: a heterodyne record of F reaches the same threshold, to 0.17/sinh⁴r.
6. **The best Gaussian key record has no y-threshold** (N1, Q4–Q5). A single homodyne x_F − c x_R gives G ≈ 8y at
   n̄ = 1, r = 0.5. The threshold near y ≈ 0.004 belongs to the commuting-pair family only. The better record leaves the
   sliver's bound unchanged (−0.3% at y = 0.001).
7. **Onsets at the vacuum are non-analytic** (J). Lifting a vacuum normal mode gives Gaussian entropies a t ln(1/t)
   term. The noise onset goes as n̄ ln(1/n̄), with coefficient 57.74 matched to 5×10⁻⁶. The purifier-share onset has
   no threshold, and its gain goes as e^(−k/y).

These are numerical results for the stated models (ε = 0.05 bits unless stated) and for the named families of
readouts. They are not proofs.

**Three later addenda are cited but not shipped.** Addenda R (27 November) and S (28 November) postdate this
candidate's scope (F–Q). They supply the ends of the bound in result 5 and the general-record search in the caveat
below. They are not in `notes/`, and their ten registered lines (R1–R5, S1–S5: 8 held, 2 snapped) are not in the
scorecard below; they are planned for a later release. In S, the large-r limit is a classical limit, argued and
confirmed to 10⁻⁷, not proved, and the r_min constant is numerical. Addendum U (29 November) supplies the mixed-seed
search in the caveat; its five lines (U1–U5: 2 held, 2 snapped, 1 killed) are likewise outside the scorecard and not
shipped. Addendum T (29 November, the first quantum correction at large r) touches no headline and is not cited.

**Caveat on the headline.** The measured quantum region is an upper bound, because the best record found is only a
lower bound on the best record. Addendum R searched all general pure-seed two-mode Gaussian records near n̄_×: a
multistart local search over all six seed parameters at (n̄, y) = (0.03, 0.01) and (0.06, 0.001), r = 0.5. Every
search ended at the Bell limit, and the region did not shrink (margins +1.4×10⁻³ and +3.8×10⁻⁴ bits). Addendum U
then searched mixed-seed records (thermal seed noise, a mode discarded exactly, squeezing |s| ≤ 8) at the same points.
The best one found is the heterodyne of an EPR mode: one combination of F and R is measured, with quadratures
x_F − κ x_R and p_F + κ p_R, and the other is discarded. The Bell pair is its κ = 1 limit. It shrinks the region a
little without reversing it. The margins at R's points fall to +1.25×10⁻³ and +2.24×10⁻⁴ bits but stay positive,
and n̄_× moves in by about 3% at small y (0.0627 rather than 0.0649 at y = 0.001; between 0.0335 and 0.0347 at
y = 0.01). The bound n̄_q0 is untouched. So the headline stands, and its "upper bound" caveat has a measured size of
about 3%. U's searches are local multistart searches, not proofs. A better record could still shrink the sliver; it
cannot widen it.

**Scorecard, F–Q:** 67 registered lines; 37 held, 0 split, 1 dragged, 11 snapped, 18 killed.
**With release 1.0:** 97 lines; 51 held, 2 split, 3 dragged, 16 snapped, 25 killed.

## What 1.1 changes in release 1.0

This table was checked section by section against the release-1.0 paper, the Claude Doc *Records in a Gaussian World:
Reading Is a Schur Complement*. It was read on 28 November 2026 at revision 26, last changed on 12 October at
03:11 UTC, before the 1.0 bundle was zipped, so it should match the bundle's PDF. The PDF itself was not compared.

Section numbers below are the paper's. The addenda cite the working notebook (`gaussian-records-pfqm.md`), whose
numbering differs: the notebook's §6 (loss and the coherent-information bound) and §8 (the record–loss continuum)
correspond to the paper's §4 and §5.

| Paper | Release 1.0 statement | Status in 1.1 |
|---|---|---|
| §1 | The QND record model; fragment strength G_F = g²k; no null result | Unchanged. F–Q add thermal-loss environments (F, G) and the light-plus-purifier model (I onward); the QND definitions are untouched. |
| §2 | Δ = (c/4)g²[…] − (χ′_Q + χ′_S)g², with χ′_Q = 0.769, χ′_S = 1.326 fitted | **Sharpened.** For one QND record the bracket is K·L in closed form at any quadrature angle (F §11.1, F1–F2). The pointer gain has a closed form at every coupling, with one root at g = 0.523210 (§2: 0.523). |
| §2 | Under loss Δ/(ε log₂ 1/ε) → sinh²r; the readout's cost to Q is 0.769 in both channels | **Sharpened.** The loss law has a closed form (F §11.1, D1), and the equal cost is an identity of the leading term, (s²/4)·L for every r. |
| §2, §7 | The weak-coupling law extends to infinite-dimensional instruments "numerically" | **Narrowed.** For one record with a Gaussian readout it is now analytic. "Numerical, not proofs" still covers the N-mode statements (F §11.5). |
| §3 | δ(F) = φ(G_F) + φ(G_F̄), closed form; balanced split optimal; window N·g² | Unchanged. Used throughout F–Q; H confirms the closed form δ(x) exact in its model. |
| §4 | δ(F) ≥ 2·max(I(Q⟩S), I(S⟩Q), 0) | The bound is unchanged and not retested. |
| §4 | "It is nearly tight" (closest case δ/bound = 1.00001 over 17,118 evaluations) | **Qualified; missed by the earlier table.** Under thermal loss, at the point where the channel becomes entanglement-breaking (the bound is 0), the best fragment still leaves 0.30–0.43 bits (F §11.2, T4). Near-tightness holds for the cases in §4, not in general. |
| §5 | Thermal QND environments raise the threshold; the screening fragment must be the larger side | Unchanged. Not retested: F–Q's thermal results are for loss environments. |
| §5 | Loss screens only near total absorption: η = 0.030 with a balanced fragment, 0.016 with nothing held | **Holds in vacuum only.** F reproduces 0.0300 and 0.0160. Above n̄ ≈ 0.1 no fragment helps: η\*_any = η\*_∅ = 0.0651, 0.0954, 0.1486 at n̄ = 0.5, 1, 2, so a hot lossy environment screens only by emptying (F §11.2, T3 killed). A noisy S′ makes copies worthless (G, H). Fragments that also hold their own purifiers get the records back (F D4; I: about 3% of the purifier suffices). |
| §5 | Rule of thumb: records only while loss is below about a tenth of dephasing | **Cold environment only** (F §11.5). The thermal version of the continuum is open (the agenda's "mixed collisions in a thermal environment"). |
| §5 | Limits: mixed thresholds are minimised over a stated fragment family, so they are upper bounds | Still upper bounds. The family can now cite F's H1–H2: within 0.024% of the exhaustive minimum at N = 12 (g = 0.3) and 0.78% at N = 10 (g = 0.7). This is evidence, not proof: no window exists at N ≤ 12, and N\* lies between 39 and 555. |
| §6 | A noisy reader is exactly Cotton's damped Schur complement, γ = V_xx/(V_xx + η); damping is non-monotone | Unchanged. Not retested. |
| §6, §7 | No Gaussian readout reaches the qubit eraser's maximum S(ρ_QS), because a continuous-variable record's back-action carries information | **Numbers stand; reading revised** (G3's kill stands). The p readout is an exact eraser: it removes a fragment as if it had never coupled, and on the whole environment it restores 2·f(c) at any coupling (F4). Its shortfall from S(ρ_QS) is exactly the entropy the back-action added to S, f(√(c(c+G))) − f(c) (F §11.1). |
| §7 | PFQM v7 Q10.10: thermal noise raises the threshold (QND) | Holds for QND. **Missed by the earlier table:** under loss, heat acts the other way. It makes screening by emptying easier and screening by records impossible without purifiers (F §11.2). |
| §8 | Part XVII, finance: no privileged part of an anomaly | Out of scope for 1.1. The factor-model split still waits on the Chen–Zimmermann data. |
| §9 | Scorecard: 30 lines, 14/2/2/5/7; G3, G6c, B3 failed because back-action carries information | The scorecard is unchanged. With 1.1 it is 97 lines (above). For G3 the reason narrows to S's heating, as in the §6 row. |
| §10–11 | Reproduction, credits, references | Unchanged. 1.1 also needs mpmath (`requirements.txt`). |

Not a claim of the paper: the earlier version of this table had a row for "holding beats reading". The paper compares
reading with *forgetting* (§2). It says only that holding and reading are different pieces of linear algebra (§1).
The holding-versus-reading comparison is new in 1.1 (results 3–5) and revises nothing in the paper. It holds for one
mode, where a record buys 0.5–41% of the benefit, and is reversed for two modes outside a vacuum sliver bounded by
n̄_q0(r).

## Contents

| Path | What it is |
| --- | --- |
| `README.md`, `LICENSE` | This file; the CC0 dedication. |
| `notes/gaussian-records-addendum-F.md` … `-Q.md` | The twelve addenda (notebook §§11–22), in order. |
| `predictions/` | The twelve frozen prediction files F–Q, byte-identical to the registered files (two routes; see below). |
| `PREDICTIONS-1.1.sha256` | Their full SHA-256 hashes. `run_all_1.1.sh` checks them before anything runs. |
| `code/` | All 40 F–Q scripts. Each prints every number it scores. |
| `audit/` | The independent checks `indep_f.py` … `indep_q.py`, plus `stepsize_l_reconstructed.py` (see Disclosures). |
| `outputs/reference/` | `addendum_<x>_output.txt`: what each batch printed in its original run. |
| `outputs/rerun-2026-11-26/` | Rerun logs from the release build (runs 3 and 4). Every section matches its reference apart from timing lines. |
| `outputs/rerun/` | Created by `run_all_1.1.sh`. Compare it with `outputs/reference/`. |
| `run_all_1.1.sh`, `requirements.txt` | Run everything; Python dependencies. |
| `MANIFEST.sha256` | SHA-256 of the files in the tree (see its header for coverage). |
| `RERUN-F-K.md`, `RERUN-L-Q.md`, `SHA256-F-K.txt`, `SHA256-L-Q.txt` | The build's rerun reports and hash lists. |
| `MANIFEST-PLAN.md`, `verify_roundtrip.py`, `verify_roundtrip_output*.txt` | The build log and the byte-exactness check of the prediction files. |

Release 1.0's files are unchanged and are not repackaged. Part XVIII (*looking is pricing*) is a side branch of the
Readers programme, not of the Gaussian notebook, and is **not** part of 1.1. Its F1–F5 line names would also collide
with batch F's.

### Dependency graph (`code/`)

- **F–I:** `gauss_core` is the shared core. `addendum_f_diag`, `noise_key_diag` and `own_purifier_diag` `exec` the
  header of `thermal_loss.py`, `noise_key.py` and `own_purifier.py` from the working directory, so each needs that
  file alongside it. `copy_worth_diag` imports `copy_worth`.
- **J:** `onsets` imports `onset_core`, `cw_ref` and `op_ref` (which imports `gauss_core`). `onsets_diag` and
  `probe_r025` import `onset_core` and `cw_ref`.
- **K–N:** a chain kcore → lcore → mcore → ncore (mpmath). Each batch's scripts import their own core and its ancestors.
- **O–Q:** `ocore` (numpy). `pdiag` imports `pscore_lib`; `qcore` imports `ocore`.
- Every `indep_*.py` imports only numpy, scipy or mpmath, and none of the batch code.

## Running

```
pip install -r requirements.txt
bash run_all_1.1.sh                  # all twelve batches: about 2.5 h of CPU
bash run_all_1.1.sh --audit          # adds the independent checks (about 12 min more)
bash run_all_1.1.sh --audit O P      # selected batches; BATCH:sec1,sec2 runs selected sections
```

The script checks the prediction hashes first, then stages each batch in `outputs/rerun/<X>/` with exactly the files
it imports, and runs every section with the arguments and splits of the original run. The splits exist because the
original environment had a 10-minute shell limit. A failing section stops the run and prints its last 20 lines. The
one exception is `pdiag.py`: its D3 is expected to raise `ZeroDivisionError`, because the reference output records
that crash, and `pdiag2.py` covers D3. Tested with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1 on two
cores.

**Reproduction status.**
- In the release build (runs 3 and 4), every section of all twelve batches matched its reference apart from timing
  lines.
- `run_all_1.1.sh` itself was then run on F, G, H, K, L, M, O and P with `--audit`, and again matched.
- I, J, N and Q were not rerun through the script; their argument lists come from the scripts' `sys.argv` handling
  and the run-4 logs.

## Registration timeline (UTC)

| Batch | File | Frozen | SHA-256 (first 16) | Byte-exact copy |
| --- | --- | --- | --- | --- |
| F. Exact readout, thermal loss | predictions_gauss_f.md | 2026-11-11 05:19 | e91de22bb4047dd5 | yes |
| G. Shared vs private noise | predictions_gauss_g.md | 2026-11-11 06:44 | 4a5757475e6eaef9 | yes |
| H. Why noisy S′ kills copies | predictions_gauss_h.md | 2026-11-20 07:17 | bbbcb71e72c60173 | yes |
| I. Light plus own purifier | predictions_gauss_i.md | 2026-11-20 07:50 | 476f4fb8768dcce5 | yes |
| J. Onsets at the vacuum | predictions_gauss_j.md | 2026-11-21 03:52 | 07c68975351ff9f9 | yes |
| K. The fragment read out | predictions_gauss_k.md | 2026-11-21 07:50 | 536fe7b82a23faad | yes |
| L. Analytic slopes | predictions_gauss_l.md | 2026-11-22 03:50 | 37fc11734cad519f | yes |
| M. The r-window; key dead zone | predictions_gauss_m.md | 2026-11-22 07:51 | b5093c4a47589226 | yes |
| N. Best Gaussian key readout | predictions_gauss_n.md | 2026-11-23 03:50 | cbb4b9ee059e6125 | yes |
| O. The Bell readout's limits | predictions_gauss_o.md | 2026-11-23 07:50 | 8673762777f2701f | yes |
| P. The sliver as y → 0 | predictions_gauss_p.md | 2026-11-24 03:50 | c3918494a41eb3fe | yes |
| Q. The bound across r | predictions_gauss_q.md | 2026-11-24 07:50 | 6eb5fb778e47966c | yes |

- "Frozen" is when the hash was taken. Full hashes are in `PREDICTIONS-1.1.sha256`.
- "Byte-exact copy" is shown by two routes. The round-tripped bytes hash to the registered value
  (`verify_roundtrip_output_run2.txt`), and the project's version token for each copy equals that hash.
- Several files state a writing time that disagrees with their freeze time. By protocol they are not re-hashed:
  F ("~05:20", frozen 05:19), G ("~06:50", 06:44), I ("about 07:55", 07:50), J ("about 03:55", 03:52), K ("about
  07:55", 07:50), L ("about 03:52", 03:50:42), M ("about 07:55", 07:51:54), N ("about 03:55", 03:50:14), O ("about
  07:55", 07:50:34), P ("about 03:52", 03:50:22) and Q ("about 07:52", 07:50:31). H states only its date. In every
  case the stated time is an estimate written before the hash was taken.

## Scorecard by batch

| Batch | Lines | Held | Split | Dragged | Snapped | Killed |
|---|---|---|---|---|---|---|
| F | 10 | 6 | 0 | 1 | 2 | 1 |
| G | 5 | 3 | 0 | 0 | 2 | 0 |
| H | 5 | 2 | 0 | 0 | 0 | 3 |
| I | 4 | 2 | 0 | 0 | 0 | 2 |
| J | 6 | 5 | 0 | 0 | 1 | 0 |
| K | 7 | 3 | 0 | 0 | 1 | 3 |
| L | 5 | 0 | 0 | 0 | 1 | 4 |
| M | 5 | 3 | 0 | 0 | 0 | 2 |
| N | 5 | 4 | 0 | 0 | 0 | 1 |
| O | 5 | 4 | 0 | 0 | 0 | 1 |
| P | 5 | 3 | 0 | 0 | 2 | 0 |
| Q | 5 | 2 | 0 | 0 | 2 | 1 |
| **F–Q** | **67** | **37** | **0** | **1** | **11** | **18** |

- The convention is release 1.0's: one line per registered number. Derivable checks (X0a, X0b, …) are not counted.
- **How verdicts were read.** F–K print verdict words (HOLDS, SNAPS, …). L–Q mostly print criterion values and
  leave the verdict to the addendum. M prints both. For L–Q, the scorecard is reproduced from the printed criterion
  values, all of which the reruns reproduce exactly (`RERUN-L-Q.md`).
- **Label collision.** Batch G's script prints its lines as K0a, K0b and K1–K5, because G was registered with those
  names before batch K existed. In G's output, "K…" means G's lines.

## Disclosures

**Across batches**
- **The throwing bias recurred.** Most of the 18 kills were one of two errors:
  - a monotone extrapolation across a sign change (all four kills in L);
  - a structural statement carried from where it was shown to where it was only plausible (M4, M5, O4).
  
  The "depth ∝ y²" derivation failed three times (P3, P4, Q5) and is retired.
- **Nearly derivable holds:** J1–J4 (derived on paper before registering), M1, P2, P5, Q4, and O5 (forced by a
  symmetry). These holds test a derivation more than an intuition.
- **Failed derivable checks:**
  - N0c: a derivation carried across models. The sign is universal; the magnitude has a factor 2a/(a + 1).
  - O0b: failed on its 2% tolerance (3.0%), because the onset goes as √n̄.
- **Ill-posed clauses:**
  - K0a's second identity: not run, and replaced by the `indep_k.py` route.
  - N0a's eigenvector clause: λ₁ = λ₂ is exactly degenerate, so the eigenvector is not defined.
- **Independent checks** are by the same author (Claude), not blind audits. Release 1.0's blind audit does not cover
  F–Q.

**Per batch** (from each addendum's provenance header and scorecard)
- **F.** The F1–F4 algebra was derived by hand before freezing, and the values 0.769, 1.326, 0.5232 and 0.3738 were
  already known. F2 drags by the letter: one of 8 checks sits at the roundoff floor. F3 snaps: the tolerance was set
  as if e were g.
- **G.** Diagnostics E1–E3 were written after scoring. The independent check differs at one point, 0.238 against
  0.237, where the minimum is flat. K2 (G's line) snaps by a margin of 0.0003.
- **H.** The independent check's first run crashed on a transmissivity rounded above 1; it was clamped and rerun.
  H5 uses a classical fallback, because the independent-vacua construction is not a quantum state, and its kill was
  narrow (0.510 against 0.5). E1 prints one invalid κ\* row (interpolation at an endpoint).
- **I.** The diagnostics hit the shell limit and were split into three processes. I4's printed label says SNAPS
  because of −0.000 rounding; by the registered text it is scored killed. The duality at y = 1 was derivable and was
  missed at registration.
- **J.** Bring-up fixes were made before any registered number printed: `eig` replaced by `eigsy`, a transmissivity
  clamp, and bracketing root-finders. `indep_j.py` hit the shell limit, and its last section was rerun alone.
- **K.** K0c's value was hand-computed before registering and passed narrowly (−0.0017574 against −0.00171).
- **L.**
  - E3b's "done" line prints first. This is cosmetic.
  - The step-size study in L's reference output had no script. It was reconstructed for this release as
    `audit/stepsize_l_reconstructed.py`. The bisection tolerance (10⁻⁹) was found by trial, not taken from a record,
    and the section is unregistered.
- **M.** E1's angle search was simplified to a 9-point grid before its first run. The independent check's first run
  hit a NaN (a transmissivity above 1); it was clamped. One printed label has the wrong sign ("expected proxy offset
  ~ +6e-7"). For M5, the bisection returned its upper endpoint, 0.6.
- **N.** N0a's value was printed during a timing bring-up, before the scoring run. N2 held narrowly, 1.7527 against
  1.75; the pure-seed optimiser is capped at squeezing e¹⁰.
- **O.** O0a's (1, 1) values were printed by a bring-up run before the scoring run. O1 held at its band's lower edge.
  O4 was registered while the bias it rested on had already been named, and it was killed.
- **P.**
  - `pdiag.py`'s D3 crashes on a zero Bell gain, and `pdiag2.py` reruns it. The crash is kept in the reference
    output.
  - `indep_p`'s first launch crashed on an indexing bug before it printed anything.
  - `pscore_lib.py` was split out afterwards; it is the same code.
- **Q.** No bring-up run printed a registered number, and `indep_q` ran once without error. Q5 reused a derivation
  that had already failed twice.

**Release build**
- **Copies by transcription.** Scripts, outputs and notes were copied by hand from the project's inline text. For
  scripts, byte-exactness is shown only indirectly, by reproducing the reference outputs. For notes, there is no
  source hash to compare with.
- **Trailing spaces.** Transcription loses them. In the F–I reference outputs they were restored from the reruns'
  identical lines: G 23 lines, H 1, I 3, F 6. F's release copy of its reference is its rerun log, which matched in
  every other byte. No L–Q program prints trailing spaces, and none of the notes has any.
- **One transcription slip.** In run 4, the first hand copy of `ocore.py` had a slip, which was corrected against the
  project text before anything ran.

## Known limitations

- **Precision.**
  - J: mpmath at 40–80 digits; D/(n̄ ln 1/n̄) converges only like 1/ln.
  - L: double-precision steps drift n̄_c to 0.208 at a step of 10⁻⁸; the step study quantifies this. The
    independent check agrees with n̄_c(0.5) only to 1.4×10⁻⁴ at w = 10⁻⁷.
  - K: n̄_c agrees with its independent check to 3×10⁻⁶, the size of the finite-difference step.
  - M: the proxy root at n̄ = 10⁵ is good to 2.5×10⁻⁶.
  - N: `indep_n`'s search is capped at squeezing e⁸ (−4.2549 against the Bell limit −4.2641).
  - O: D1's value at 10⁻¹⁴ carries double-precision noise.
- **Stand-ins and families.**
  - r_hi uses n̄ = 10⁴ as a stand-in for n̄ → ∞ (L), confirmed by a 1/n̄ approach (M).
  - n̄_q0 uses η\*_∅(1 + 10⁻⁶) (P).
  - The pair family is searched over c ∈ [e⁻⁴, e⁴] (P).
  - G_cl = max(G_pair, G_het, G_hom) is a lower bound on the best record, so the quantum region is an upper bound
    (O, P, Q; R's pure-seed search did not lower it; U's mixed-seed search lowered n̄_× by about 3% at small y).
  - Non-Gaussian measurements are not covered (K).
  - More than two environment modes in sequence are not checked (I).
- **Fits, not derivations.** Several unregistered diagnostics carry headline weight:
  - n̄_q0/sinh²r across r (Q D3). Its two ends now have closed forms (R, S; see result 5). Between them it is still a
    table: about 0.62 of S's classical formula at r ≈ 0.1–0.25;
  - the √n̄ Bell onset (O D1, "a numerical observation over ten decades");
  - the √y gap (P, a two-parameter fit);
  - G_hom ≈ 8y (Q; R gives its weak-measurement limit, 8.2984).
- **Unexplained.** Several observations have no derivation yet:
  - why sets containing S′ show no first-order lift (J E1);
  - why I's onset sits near y ≈ 0.03 (I);
  - mechanism 1 of G;
  - the n̄-dependence of k (J).

  These are on the agenda's closed-forms item.
- **Heuristic.** The thermal-fragment explanation in F §11.2 is untested. D4's purifier thresholds were stated as
  lower bounds in F and shown exact at y = 1 in I. T2 holds on its registered grid only; a finer grid shows a 1.3%
  dip at n̄ = 0.01–0.02.
- **Shell time limits** split some runs into several processes (I diagnostics, J, K, and sections of L–Q). The
  reference outputs and `run_all_1.1.sh` follow the same splits.

## Licence

CC0 1.0 Universal: see `LICENSE`.
