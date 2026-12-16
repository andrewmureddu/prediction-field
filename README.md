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

**Cumulative scorecard since Release 1.0 (Batches F–AK, MP1, QC1, including Part XVIII):** **182 registered lines** — **118 held, 0 split, 1 dragged, 28 snapped, 35 killed** (Release 1.1 scope F–Q: 67 lines — 37 held, 1 dragged, 11 snapped, 18 killed; with Release 1.0: 97 lines — 51 held, 2 split, 3 dragged, 16 snapped, 25 killed).

---

## Repository Map

| Path | Contents |
|---|---|
| [`knowledge/claude/release-1.1/`](knowledge/claude/release-1.1/README.md) | **Release 1.1 (`v1.1` tag):** Batches F–Q, reconciled section-by-section against the Release 1.0 paper, with `run_all_1.1.sh`, frozen predictions, independent audits, reference outputs, and a verified 116-file `MANIFEST.sha256`. |
| [`knowledge/claude/RESEARCH-AGENDA.md`](knowledge/claude/RESEARCH-AGENDA.md) | Live state of play, ranked queue, SHA-256 registration table, cumulative scorecard, and full run log (through 16 Dec 2026). |
| [`knowledge/claude/RESEARCH-PROTOCOL.md`](knowledge/claude/RESEARCH-PROTOCOL.md) | Pre-registration, Git provenance, independent-audit, and scoring rules. |
| [`knowledge/claude/gaussian-records-addendum-F.md`](knowledge/claude/gaussian-records-addendum-F.md) … [`AK.md`](knowledge/claude/gaussian-records-addendum-AK.md) | Full working notebook addenda (**§§11–42**), scripts, independent checks, and printed outputs. |
| [`knowledge/claude/continuous-monitoring-scoping.md`](knowledge/claude/continuous-monitoring-scoping.md) | Scoping note and unified 4×4 matrix Riccati model for continuous Gaussian monitoring (MBF v2.2 §8; batches AJ–AK done, AL queued). |
| [`knowledge/claude/microprediction-scoping.md`](knowledge/claude/microprediction-scoping.md) & [`microprediction-addendum-MP1.md`](knowledge/claude/microprediction-addendum-MP1.md) | **Microprediction bridge (MP1–MP3):** ties Peter Cotton's Microprediction (z-streams, Vecchia bounded memory, Schur Complementary Allocation `arXiv:2411.05807`, Schur Damping `arXiv:2606.14798`) into Gaussian quantum monitoring, MBF v2.2, and PFQM v7 Q10.12. |
| [`knowledge/claude/quantum-circuits-scoping.md`](knowledge/claude/quantum-circuits-scoping.md) & [`quantum-circuits-addendum-QC1.md`](knowledge/claude/quantum-circuits-addendum-QC1.md) | **Quantum Circuits / Shadow Geometry audit (QC1–QC2):** exact standard-QM Kraus audit of First Signal Law / Shadow Geometry v1.0 & v1.2 (SACR Theorem 12.2 Lyapunov bounds, the Alignment Illusion on $I(Q:S)$, orthogonal spectator spectroscopy, and Cotton-damped binary `ALIGN`). |
| [`knowledge/claude/gaussian-records-pfqm.md`](knowledge/claude/gaussian-records-pfqm.md) | Release 1.0 working notebook (batches A–E, §§1–10). |
| [`knowledge/prediction-field.md`](knowledge/prediction-field.md) | Persistent-games theory (Parts I–VII; continued in Parts XIV–XVIII under `knowledge/` and `knowledge/claude/`). |
| [`knowledge/prediction_first_quantum_mechanics_v7.docx.txt`](knowledge/prediction_first_quantum_mechanics_v7.docx.txt) | PFQM v7 source manuscript. |
| [`knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt`](knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt) | *Monitoring Beats Forgetting* v2.2 source manuscript. |

---

## Headline Findings (through Batches AK, MP1 & QC1)

1. **Holding vs reading is a near-vacuum, one-mode effect (Release 1.1, F–Q; caveats R–U):** For a single lost mode, ~95% of the vacuum screening benefit of holding a fragment is quantum excess unbuyable by Gaussian readout; for two modes (light + own purifier), a classical Bell/EPR record *beats* holding everywhere outside a bounded vacuum sliver $\bar{n} < \bar{n}_\times(y) \le \bar{n}_{q0}(r)$, where $\bar{n}_{q0}(r)/\sinh^2 r$ rises from $0$ at $r_{\min}(\varepsilon)$ to $1/(1 + 2^{\varepsilon/2}) \approx 0.496$ at large $r$.
2. **Exact geometry of optimal two-mode records & complete decoupling (V–AH):** Near $y = 1$ the optimal record forms a straight fibre (plateau) sharing a single rank-one update $w$, bounded above by exact complete decoupling on the entanglement-breaking line $\eta \le \bar{n}/(\bar{n} + 1)$ (AE) and governed at large noise by an exact 4-mode limit model $L(r, x, \rho)$ with threshold signal $r^* = 0.2466813$ (AF–AH).
3. **Thermal mixed collisions reduce exactly to three modes (Batch AI):** Local single-mode squeezing turns the non-commuting dephasing/loss collision chain $H = (g/2)(x_S p_E - \lambda p_S x_E)$ into an exact passive beam-splitter network at every $\lambda \in [0, 1]$ and $\bar{n} \ge 0$, superseding Release 1.0 §8's fragment-family limitation. Release 1.0's cold rule of thumb generalizes to **$\lambda(2\bar{n} + 1) \lesssim 0.13$**, with three thermal phases separated by a closed-form dead-zone ceiling $\Lambda_{\text{dead}}(r) = \frac{3c^2+1}{4c} - \frac{1}{4\ln(\coth r)}$ and a thermal inversion point $\lambda_{\text{inv}} = 0.3335$.
4. **Continuous Gaussian monitoring & non-commuting time-sliced fragments (Batches AJ–AK):** Turning on oscillator dynamics ($\omega > 0$) accelerates continuous $x$-readout screening $20\times$ to the RWA limit, splits pure-loss heterodyne vs. homodyne at $r_{\text{crit}} = \operatorname{arsinh}(1)$, and exhibits continuous-time Cotton non-monotonicity (discarding ~9% of photons screens 6.15% faster than ideal detection). For time-sliced quantum fragments (AK), non-commuting dynamics produces an orthogonal-quadrature blinding peak ($+20\%$), triggers a vacuum reversal where classical homodyne readout beats coherent holding at $T_{\text{RH}} = 1.1745$, and makes an interior sliding window ($t_0^*/T \approx 0.28\text{--}0.31$) beat both early and late windows at every temperature.
5. **Microprediction bridge — z-streams, finite-sample Cotton Schur damping, and multi-crawler pooling (Batch MP1):** Quantum photocurrent innovations form a Microprediction z-stream whose Vecchia $m$-lag excess KL crosses $26\times$ below static QND at $\omega = 1$ (with an exact $-\ell\alpha_m$ negative sawtooth lag signature identifying hidden memory length $m$). Under finite calibration data ($M < M_{\text{crit}}$), undamped OLS feed-forward loses to forgetting while Cotton Schur damping rescues Monitoring Beats Forgetting everywhere, heterodyne calibration noise lowers $\gamma^*$ by the exact closed-form shift (`0.1241` vs `0.1243`), scarce data ($N/M \gtrsim 0.65$) undergoes a phase transition to combined Damped-Vecchia ($2.36\times$ pure Schur damping at $M = 36$), and multi-crawler block-Schur pooling under shared thermal noise undergoes a first-order double-well jump ($\gamma^*: 0 \to 0.875$ at $M = 17$).
6. **Quantum Circuits / Shadow Geometry audit — the Alignment Illusion, orthogonal spectator ceilings, and discrete-qubit Cotton damping (Batch QC1):** Exact standard-QM Kraus auditing of Shadow Geometry v1.0/v1.2 refutes v1.0's GHZ protection and `3%` threshold (exact D0 pinching hits v1.2's `99.18%` population floor smoothly with slope ratio `0.9863`), while uncovering the **Alignment Illusion**: active blind-reset SACR holds `99.185%` population alignment while destroying true logical entanglement $I(Q:S)$ `7,317×` faster than Passive DFS on IBM Sherbrooke specs (`0.000180` vs `1.3191` bits) — and loses `-31.5%` even on zero-error hardware (`p2q=0, p_ro=0`) because 3-qubit $\mathcal{K}_{+1}$ violates Knill–Laflamme for $T_1$ and blind `RELEASE` erases the orthogonal $|000\rangle$ erasure flag. Pivoting active control to spectator-qubit shadow spectroscopy genuinely beats passive forgetting: orthogonal `1X+1Y` overtakes `2Y` at $\sigma_\times = 1.1111$ and reaches an exact $\eta_{\text{ro}}/\sqrt{2}$ ceiling beating even `4Y`, and Cotton Schur damping rescues finite-sample binary-calibrated `ALIGN` with the same universal quantum Jensen shift ($\gamma^*_{\text{MI}} > \gamma^*_{\text{Coh}}$) found in bosonic MP1-2.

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

# Run Batch MP1 (Microprediction bridge) and its independent audit (~25 sec)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" mp1score.py && "$OLDPWD/.venv/bin/python" indep_mp1.py)

# Run Batch QC1 (Quantum Circuits / Shadow Geometry audit) and its independent audit (~12 sec)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" qc1score.py && "$OLDPWD/.venv/bin/python" indep_qc1.py)
```

---

## Sibling Repository

- [`andrewmureddu/prediction-field-old`](https://github.com/andrewmureddu/prediction-field-old) — the earlier, separate **classical forecasting-field / empirical-data branch** (July 2026, sessions 1–24, `exp001–017`, reconstructed Nov 2026), which tested a signed PDE prediction field against GJP, Metaculus, and PredictionBook forecasting datasets.
