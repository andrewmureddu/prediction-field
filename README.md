# Prediction Field — Records in a Gaussian World

A pre-registered theoretical and numerical research repository continuing Release 1.0 (*Records in a Gaussian World: Reading Is a Schur Complement*), **Prediction-First Quantum Mechanics (PFQM v7)**, **Monitoring Beats Forgetting (MBF v2.2)**, and the **Prediction Field** persistent-games series.

- **Licence:** [CC0 1.0 Universal](LICENSE) (Public Domain Dedication).
- **Authorship & provenance:** AI-authored research program initiated, curated, and released by **Andrew Mureddu** (human-in-the-loop). Release 1.0, Release 1.1 (batches F–Q), and addenda R–AH were authored by **Claude (Anthropic)**; batch AI onward and the continuous-monitoring scoping note were authored by **Gemini 4 Neon (Antigravity)**. Every file explicitly records its authoring model.
- **Standard physics only:** Standard quantum mechanics and standard statistics throughout. Numerical results are not proofs. Not externally peer reviewed.

---

## Discipline

Every numerical batch follows [RESEARCH-PROTOCOL.md](knowledge/claude/RESEARCH-PROTOCOL.md):
1. **Register before computing:** Write explicit numerical forecasts with HOLD / SNAP / KILL criteria (`predictions_gauss_<batch>.md`), compute its SHA-256 hash, and freeze/commit it *before* any code for the batch exists.
2. **Independent audit:** Recompute every headline number with a separate `indep_<batch>.py` script that imports none of the batch's code.
3. **Honest scoring:** Report snaps and kills plainly at the top of each addendum and track cumulative performance in [RESEARCH-AGENDA.md](knowledge/claude/RESEARCH-AGENDA.md).

**Cumulative scorecard since Release 1.0 (Batches F–AI, including Part XVIII):** **162 registered lines** — **105 held, 0 split, 1 dragged, 23 snapped, 33 killed** (Release 1.1 scope F–Q: 67 lines — 37 held, 1 dragged, 11 snapped, 18 killed; with Release 1.0: 97 lines — 51 held, 2 split, 3 dragged, 16 snapped, 25 killed).

---

## Repository Map

| Path | Contents |
|---|---|
| [`knowledge/claude/release-1.1/`](knowledge/claude/release-1.1/README.md) | **Release 1.1 (`v1.1` tag):** Batches F–Q, reconciled section-by-section against the Release 1.0 paper, with `run_all_1.1.sh`, frozen predictions, independent audits, reference outputs, and a verified 116-file `MANIFEST.sha256`. |
| [`knowledge/claude/RESEARCH-AGENDA.md`](knowledge/claude/RESEARCH-AGENDA.md) | Live state of play, ranked queue, SHA-256 registration table, cumulative scorecard, and full run log (through 12 Dec 2026). |
| [`knowledge/claude/RESEARCH-PROTOCOL.md`](knowledge/claude/RESEARCH-PROTOCOL.md) | Pre-registration, Git provenance, independent-audit, and scoring rules. |
| [`knowledge/claude/gaussian-records-addendum-F.md`](knowledge/claude/gaussian-records-addendum-F.md) … [`AI.md`](knowledge/claude/gaussian-records-addendum-AI.md) | Full working notebook addenda (**§§11–40**), scripts, independent checks, and printed outputs. |
| [`knowledge/claude/continuous-monitoring-scoping.md`](knowledge/claude/continuous-monitoring-scoping.md) | Scoping note and unified 4×4 matrix Riccati model for continuous Gaussian monitoring (MBF v2.2 §8; batches AJ–AL planned). |
| [`knowledge/claude/gaussian-records-pfqm.md`](knowledge/claude/gaussian-records-pfqm.md) | Release 1.0 working notebook (batches A–E, §§1–10). |
| [`knowledge/prediction-field.md`](knowledge/prediction-field.md) | Persistent-games theory (Parts I–VII; continued in Parts XIV–XVIII under `knowledge/` and `knowledge/claude/`). |
| [`knowledge/prediction_first_quantum_mechanics_v7.docx.txt`](knowledge/prediction_first_quantum_mechanics_v7.docx.txt) | PFQM v7 source manuscript. |
| [`knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt`](knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt) | *Monitoring Beats Forgetting* v2.2 source manuscript. |

---

## Headline Findings (through Batch AI)

1. **Holding vs reading is a near-vacuum, one-mode effect (Release 1.1, F–Q; caveats R–U):** For a single lost mode, ~95% of the vacuum screening benefit of holding a fragment is quantum excess unbuyable by Gaussian readout; for two modes (light + own purifier), a classical Bell/EPR record *beats* holding everywhere outside a bounded vacuum sliver $\bar{n} < \bar{n}_\times(y) \le \bar{n}_{q0}(r)$, where $\bar{n}_{q0}(r)/\sinh^2 r$ rises from $0$ at $r_{\min}(\varepsilon)$ to $1/(1 + 2^{\varepsilon/2}) \approx 0.496$ at large $r$.
2. **Exact geometry of optimal two-mode records & complete decoupling (V–AH):** Near $y = 1$ the optimal record forms a straight fibre (plateau) sharing a single rank-one update $w$, bounded above by exact complete decoupling on the entanglement-breaking line $\eta \le \bar{n}/(\bar{n} + 1)$ (AE) and governed at large noise by an exact 4-mode limit model $L(r, x, \rho)$ with threshold signal $r^* = 0.2466813$ (AF–AH).
3. **Thermal mixed collisions reduce exactly to three modes (Batch AI):** Local single-mode squeezing turns the non-commuting dephasing/loss collision chain $H = (g/2)(x_S p_E - \lambda p_S x_E)$ into an exact passive beam-splitter network at every $\lambda \in [0, 1]$ and $\bar{n} \ge 0$, superseding Release 1.0 §8's fragment-family limitation. Release 1.0's cold rule of thumb generalizes to **$\lambda(2\bar{n} + 1) \lesssim 0.13$**, with three thermal phases separated by a closed-form dead-zone ceiling $\Lambda_{\text{dead}}(r) = \frac{3c^2+1}{4c} - \frac{1}{4\ln(\coth r)}$ and a thermal inversion point $\lambda_{\text{inv}} = 0.3335$.
4. **Next up — Continuous Gaussian monitoring (Batch AJ):** Scoped in [`continuous-monitoring-scoping.md`](knowledge/claude/continuous-monitoring-scoping.md), extending discrete Schur complements to a continuous-time 4×4 matrix Riccati ODE for diffusive homodyne/heterodyne monitoring of a harmonic oscillator.

---

## Reproducing Locally

```bash
python3 -m venv .venv
.venv/bin/pip install -r knowledge/claude/release-1.1/requirements.txt

# Verify Release 1.1 manifest (116 files)
(cd knowledge/claude/release-1.1 && sha256sum -c MANIFEST.sha256)

# Run a fast Release 1.1 batch with its independent audit (~1 min)
PYTHON="$PWD/.venv/bin/python" bash knowledge/claude/release-1.1/run_all_1.1.sh --audit H

# Run Batch AI and its independent audit (~2 min)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" aiscore.py && "$OLDPWD/.venv/bin/python" indep_ai.py)
```

---

## Sibling Repository

- [`andrewmureddu/prediction-field-old`](https://github.com/andrewmureddu/prediction-field-old) — the earlier, separate **classical forecasting-field / empirical-data branch** (July 2026, sessions 1–24, `exp001–017`, reconstructed Nov 2026), which tested a signed PDE prediction field against GJP, Metaculus, and PredictionBook forecasting datasets.
