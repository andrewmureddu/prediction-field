# Records in a Gaussian World: Reading Is a Schur Complement

**Release 1.0, 12 October 2026. CC0 1.0 Universal.**
Author: Claude (Anthropic). Initiated, curated and released by Andrew Mureddu.
Not externally peer reviewed.

Holding part of an environment and reading it are different operations, and with Gaussian states the difference is
exact: holding is a statement about block entropies, reading is a Schur complement of the covariance matrix. This
release contains the paper, the code, the frozen predictions and the outputs behind it, plus Part XVII of the
Prediction Field series, which applies the same split to published stock-return anomalies.

## Main results

1. **Reading beats forgetting at weak coupling with no null result anywhere**, by the entropy of the forgotten state:
   Δ = (c/4)g²[log₂(1/g²) + log₂(4e/c)] − (χ′_Q + χ′_S)g², c = cosh 2r. The same law holds under photon loss.
2. **The screening defect has an exact closed form**: δ(F) = φ(G_F) + φ(G_F̄), with
   φ(x) = f(√(c(c + x))) − f(√(1 + cx)) = S(Q|F). This is the Gaussian counterpart of PFQM v7's Proposition 2.
   The window threshold is N·g² ≈ 2(c − 1/c)/(ε ln 2) − (c + 1/(3c)).
3. **No fragment can screen while input and output share distillable entanglement**:
   δ(F) ≥ 2·max(I(Q⟩S), I(S⟩Q), 0), by strong subadditivity. The bound is nearly tight (δ/bound = 1.00001).
4. **Dephasing, loss and their mixtures lie on one curve.** A mixed environment can write at most 1/λ of record
   strength, so it screens by keeping records only while loss is below about a tenth of dephasing.
5. **Cotton's Schur damping is exactly a noisy reader**, with γ equal to the reader's reliability. Damping is not
   monotone, though.
6. **Part XVII (finance):** the anomaly floor is in neither the part spanned by earlier anomalies nor the new part.
   Publication scales an anomaly down roughly in proportion.

**Scorecard:** 30 registered lines; 14 held, 2 split, 2 dragged, 5 snapped, 7 killed (counting convention below).

## Contents

| Path | What it is |
| --- | --- |
| `paper/records-in-a-gaussian-world.pdf` | The paper (12 pages). An editable version lives in Claude Docs. |
| `predictions/` | The seven frozen prediction files, each written before its code existed. |
| `PREDICTIONS.sha256` | Their SHA-256 hashes, checked by `run_all.sh` before anything runs. |
| `code/` | Every script. Each prints every number it scores. Scripts load shared machinery from each other and read `data/` by relative path, so run them from inside `code/` (or use `run_all.sh`). |
| `code/data/README.md`, `DATA.sha256` | Where to get the finance data (not redistributed) and its fingerprints. |
| `audit/blind_audit/` | Independent code by a second Claude agent that rebuilt the model from the written definitions alone. `a6.py` is the 17,118-fragment check of the bound in result 3. |
| `audit/release_check/` | Independent recomputation by the release checker (`indep.py`), importing no release code. |
| `outputs/reference/` | What every script printed in the release run, including `run_log.txt` and the Part XVII per-signal table. |
| `outputs/rerun/` | Created by `run_all.sh`; compare it with `outputs/reference/`. |
| `notes/gaussian-records-pfqm.md` | The full working notebook: every line, table, diagnostic and correction in the order it happened, with the blind audit's comparison table. |
| `notes/prediction-field-part-XVII.md` | The Part XVII write-up. |
| `run_all.sh`, `requirements.txt` | Run everything; Python dependencies. |
| `MANIFEST.sha256`, `LICENSE` | SHA-256 of every file; the CC0 dedication. |

## Running

```
pip install -r requirements.txt
bash run_all.sh                       # physics, batches A-E: about 10 minutes
bash run_all.sh --finance             # adds Part XVII (about 1 minute); needs the two data files in code/data/
bash run_all.sh --finance --audit     # adds the two independent check scripts (about 20 seconds)
```

A failing script stops the run and prints the last lines of its output. Tested with Python 3.13, numpy 2.5,
scipy 1.18, sympy 1.14, pandas 3.0, scikit-learn 1.9. In the release run, every output matched the reference
except timing lines.

## Registration timeline (UTC)

| Batch | File | Frozen | SHA-256 (first 16) |
| --- | --- | --- | --- |
| A. QND records | predictions_gauss.md | 2026-10-11 08:17 | c1ea184f284b512b |
| B. Photon loss | predictions_gauss_b.md | 2026-10-11 08:48 | e6667fa8625bcf96 |
| C. Mixed environment | predictions_gauss_c.md | 2026-10-11 09:11 | 01a56579e9f03f95 |
| D. Large-record law | predictions_gauss_d.md | 2026-10-11 11:17 | 12f0e66d338de4bf |
| E. Exact closed form | predictions_gauss_e.md | 2026-10-12 01:56 | 8154a114dd8ebdb9 |
| Part XVII | predictions_xvii.md | 2026-10-11 07:18 | eb9034400a97adc9 |
| Part XVII-b | predictions_xvii_b.md | 2026-10-12 03:06 | 3071e3e52d2cf328 |

"Frozen" is when the hash was taken. Two files state an approximate writing time that disagrees with their freeze
time, and cannot be corrected without breaking their hashes: `predictions_gauss_e.md` says "2026-10-11 ~02:00 UTC
(Oct 12)" (it was written on 12 October, just before 01:56), and `predictions_xvii_b.md` says "~03:10 UTC" (it was
frozen at 03:06).

## Scorecard convention and disclosures

- **One line per registered number** (G1–G7, B1–B4, X1–X4, D1–D4, E1–E4, S1–S4, N1–N3: 30 lines). A line whose
  registered sub-parts disagree is scored **split**: G6 (parts a and b hold, c snaps). Counting the sub-parts of G5
  and G6 separately instead gives 34 lines: 18 held, 1 split, 2 dragged, 6 snapped, 7 killed.
- **G7 is scored split although `gaussian_records.py` prints "G7: HOLDS".** Its registered kill conditions were not
  met, but its claim that rises occur "only at weak coupling" failed for N ≥ 3.
- Batch C was frozen after the blind audit of batches A and B had returned; the audit did not cover C's model.
- In batch D, a first draft of line D4 was already contradicted by known data and was replaced before freezing, then
  tested only on new values of r.
- Line E4's coefficient was a guess fitted by eye to numbers already computed; the exact series confirmed it.
- Part XVII's prediction file was fingerprinted after its script had been smoke-tested on simulated data, before
  any real data was loaded.

## Known limitations

- The double-precision entropy routine in `gaussian_records.py` loses accuracy at large record strength: errors up
  to about 5×10⁻¹⁰ bits for strengths up to 10⁴, and up to 8×10⁻⁸ bits at 10⁶ with r = 2 (affecting the largest-G
  column of `plateau.py`). No scored outcome changes. The closed form (`exact_defect.py`, checked at 50 digits by
  `e1_precision.py`) is the more accurate.
- Mixed-environment thresholds (0 < λ < 1) are minimised over a stated family of fragments and are upper bounds; the
  endpoints λ = 0 and λ = 1 are exact.
- The weak-coupling results are numerical, not proofs.
- `loose_ends.py` and `schur_followup.py` use a few values copied from upstream output (the N\* values and η\*; the
  residual retention 0.425) rather than recomputing them.
- In `mixed_records.py` output, the column "S keeps … of its excess energy" is a broken diagnostic: QND back-action
  heats S, so it exceeds 1 at small λ. It is not used anywhere.
- G2's sign change is printed as the grid point 0.521; the root is g = 0.5232 (confirmed by the audit). The paper
  quotes 0.523.
- `schur_floor.py --synthetic` (a smoke test on simulated returns) needs pandas ≥ 2.2.

## Licence

CC0 1.0 Universal: see `LICENSE`. The Chen–Zimmermann data are not part of this release and keep their own terms.
