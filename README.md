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

**Cumulative scorecard since Release 1.0 (Batches F–AL, MP1, MP3, QC1–QC2, including Part XVIII):** **197 registered lines** — **124 held, 0 split, 1 dragged, 32 snapped, 40 killed** (Release 1.1 scope F–Q: 67 lines — 37 held, 1 dragged, 11 snapped, 18 killed; with Release 1.0: 97 lines — 51 held, 2 split, 3 dragged, 16 snapped, 25 killed).

---

## Repository Map

| Path | Contents |
|---|---|
| [`knowledge/claude/release-1.1/`](knowledge/claude/release-1.1/README.md) | **Release 1.1 (`v1.1` tag):** Batches F–Q, reconciled section-by-section against the Release 1.0 paper, with `run_all_1.1.sh`, frozen predictions, independent audits, reference outputs, and a verified 116-file `MANIFEST.sha256`. |
| [`knowledge/claude/RESEARCH-AGENDA.md`](knowledge/claude/RESEARCH-AGENDA.md) | Live state of play, ranked queue, SHA-256 registration table, cumulative scorecard, and full run log (through 17 Dec 2026 UTC). |
| [`knowledge/claude/RESEARCH-PROTOCOL.md`](knowledge/claude/RESEARCH-PROTOCOL.md) | Pre-registration, Git provenance, independent-audit, and scoring rules. |
| [`knowledge/claude/gaussian-records-addendum-F.md`](knowledge/claude/gaussian-records-addendum-F.md) … [`AL.md`](knowledge/claude/gaussian-records-addendum-AL.md) | Full working notebook addenda (**§§11–43**), scripts, independent checks, and printed outputs. |
| [`knowledge/claude/continuous-monitoring-scoping.md`](knowledge/claude/continuous-monitoring-scoping.md) | Scoping note and unified 4×4 matrix Riccati model for continuous Gaussian monitoring (MBF v2.2 §8 & PFQM v7 Q10.12; all three batches AJ–AL complete). |
| [`knowledge/claude/microprediction-scoping.md`](knowledge/claude/microprediction-scoping.md), [`MP1`](knowledge/claude/microprediction-addendum-MP1.md), [`AL (MP2)`](knowledge/claude/gaussian-records-addendum-AL.md) & [`MP3`](knowledge/claude/microprediction-addendum-MP3.md) | **Microprediction bridge (MP1–MP3, COMPLETE):** ties Peter Cotton's Microprediction (z-streams, Vecchia bounded memory, Schur Complementary Allocation `arXiv:2411.05807`, Schur Damping `arXiv:2606.14798`), online adaptive streaming crawlers, non-Gaussian heavy-tail pooling, and continuous quantum observation-commons games into Gaussian quantum monitoring, MBF v2.2, Part XVII §97, and Part XVIII §98. |
| [`knowledge/claude/quantum-circuits-scoping.md`](knowledge/claude/quantum-circuits-scoping.md) & [`QC1`](knowledge/claude/quantum-circuits-addendum-QC1.md)–[`QC2`](knowledge/claude/quantum-circuits-addendum-QC2.md) | **Quantum Circuits / Shadow Geometry track (QC1–QC2):** exact standard-QM Kraus audit of First Signal Law / Shadow Geometry v1.0 & v1.2, 4-qubit LNCY break-even, monitored hybrid-circuit MBF phases, spatial & temporal orthogonal spectator spectroscopy, and Prior-Free CG-HSTS v2.0 quantum-shot stress testing. |
| [`knowledge/claude/gaussian-records-pfqm.md`](knowledge/claude/gaussian-records-pfqm.md) | Release 1.0 working notebook (batches A–E, §§1–10). |
| [`knowledge/prediction-field.md`](knowledge/prediction-field.md) | Persistent-games theory (Parts I–VII; continued in Parts XIV–XVIII under `knowledge/` and `knowledge/claude/`). |
| [`knowledge/prediction_first_quantum_mechanics_v7.docx.txt`](knowledge/prediction_first_quantum_mechanics_v7.docx.txt) | PFQM v7 source manuscript. |
| [`knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt`](knowledge/Monitoring_Beats_Forgetting_v2.2.docx.txt) | *Monitoring Beats Forgetting* v2.2 source manuscript. |

---

## Headline Findings (through Batches AL, MP1–MP3 & QC1–QC2)

1. **Holding vs reading is a near-vacuum, one-mode effect (Release 1.1, F–Q; caveats R–U):** For a single lost mode, ~95% of the vacuum screening benefit of holding a fragment is quantum excess unbuyable by Gaussian readout; for two modes (light + own purifier), a classical Bell/EPR record *beats* holding everywhere outside a bounded vacuum sliver $\bar{n} < \bar{n}_\times(y) \le \bar{n}_{q0}(r)$, where $\bar{n}_{q0}(r)/\sinh^2 r$ rises from $0$ at $r_{\min}(\varepsilon)$ to $1/(1 + 2^{\varepsilon/2}) \approx 0.496$ at large $r$.
2. **Exact geometry of optimal two-mode records & complete decoupling (V–AH):** Near $y = 1$ the optimal record forms a straight fibre (plateau) sharing a single rank-one update $w$, bounded above by exact complete decoupling on the entanglement-breaking line $\eta \le \bar{n}/(\bar{n} + 1)$ (AE) and governed at large noise by an exact 4-mode limit model $L(r, x, \rho)$ with threshold signal $r^* = 0.2466813$ (AF–AH).
3. **Thermal mixed collisions reduce exactly to three modes (Batch AI):** Local single-mode squeezing turns the non-commuting dephasing/loss collision chain $H = (g/2)(x_S p_E - \lambda p_S x_E)$ into an exact passive beam-splitter network at every $\lambda \in [0, 1]$ and $\bar{n} \ge 0$, superseding Release 1.0 §8's fragment-family limitation. Release 1.0's cold rule of thumb generalizes to **$\lambda(2\bar{n} + 1) \lesssim 0.13$**, with three thermal phases separated by a closed-form dead-zone ceiling $\Lambda_{\text{dead}}(r) = \frac{3c^2+1}{4c} - \frac{1}{4\ln(\coth r)}$ and a thermal inversion point $\lambda_{\text{inv}} = 0.3335$.
4. **Continuous Gaussian monitoring, time-sliced fragments, and Kalman–Bucy / Wiseman–Milburn feedback (Batches AJ–AL):** Turning on oscillator dynamics ($\omega > 0$) accelerates continuous $x$-readout screening $20\times$ to the RWA limit, splits pure-loss heterodyne vs. homodyne at $r_{\text{crit}} = \operatorname{arsinh}(1)$, and exhibits continuous-time Cotton non-monotonicity (discarding ~9% of photons screens 6.15% faster than ideal detection). For time-sliced quantum fragments (AK), non-commuting dynamics produces an orthogonal-quadrature blinding peak ($+20\%$), triggers a vacuum reversal where classical homodyne readout beats coherent holding at $T_{\text{RH}} = 1.1745$, and makes an interior sliding window ($t_0^*/T \approx 0.28\text{--}0.31$) beat both early and late windows at every temperature. In continuous mixed monitoring + feedback (AL, closing PFQM v7 Q10.12), the exact Riccati fixed point $a_*(\lambda, \omega)$ is closed-form, $t_\times(\lambda)$ dips non-monotonically at small $\lambda$ before $\omega > 0$ reopens crossings up to $\lambda \to 1^-$, Kalman–Bucy cold damping obeys the exact separation principle while triggering a `22.3×` **Cooling-vs-Entanglement Paradox** (Gaussian twin of QC1's Alignment Illusion), and direct Wiseman–Milburn $p$-eraser feedback closes the MBF gap to $10^{-14}$ at exact Cotton gain $g_{\text{WM}}^* = \frac{\eta_d(2\bar{n}+1)}{2\bar{n}\eta_d + 1}$.
5. **Microprediction bridge — z-streams, finite-sample Cotton Schur damping, online adaptive crawlers, and continuous quantum observation commons (Batches MP1, AL/MP2 & MP3 — COMPLETE):** Quantum photocurrent innovations form a Microprediction z-stream whose Vecchia $m$-lag excess KL crosses $26\times$ below static QND at $\omega = 1$ (with an exact $-\ell\alpha_m$ negative sawtooth enabling blind hidden-memory detection at `92.5–100%`, where rank-Gaussian PIT adds `+3.5..+14.0 pp` on heavy-tailed / short streams at zero Gaussian cost). Under finite calibration data ($M < M_{\text{crit}}$), Cotton Schur damping rescues MBF everywhere, heterodyne noise shifts $\gamma^*$ by `0.1241` vs `0.1243`, scarce data transitions to Damped-Vecchia ($2.36\times$), and multi-crawler block-Schur pooling jumps discontinuously at $M_{\text{jump}} = 17$ (MI) / `18` (Gaussian variance) $\to$ `20` under infinite-kurtosis Student-$t_4$ noise while 5-step $t_4$-MLE robust covariance cuts variance by `-0.101` at $M = 20$. The universal quantum Jensen shift $\gamma_{\text{QM}}^* > \gamma_{\text{MSE}}^*$ is strictly $O(1/M^3)$ via exact $O(1/M^2)$ Stein cancellation, yet carries a permanent squeezing-independent $O(1/N)$ fixed-$N$ bias (`~1.78/N`) from the bosonic vacuum $\delta_p \ln(1/\delta_p)$ singularity. Online on drifting quantum trajectories (AL/MP2), a live 7-crawler Microprediction Crowd slashes drifting-$\omega$ excess NLL `80.9%` (`87.3%` on sudden jumps), and a zero-prior live James–Stein / Cotton EWMA beats the omniscient best constant feedback gain by `+0.0645` bits (`t = +98.76`). Finally, closing Part XVIII §98 (MP3), continuous homodyne observation of one quantum oscillator exhibits a **three-phase saddle-node bifurcation** at $n_c^{\text{SN}} = 5.108$: globally stable Cournot ($n \le 3$), metastable bistability with a finite runaway barrier ($n = 4, 5$: $R_{\text{Nash}}^- = 9.84, 31.63$ vs $R_{\text{Nash}}^+ = 250.88, 60.04$), and complete Heisenberg extinction ($n \ge 6$) — cured to `100%` by exact Pigouvian pricing (`rel_err = 1.98e-8`), while broadcasting one Microprediction z-stream strictly beats even the private-tap social planner for every $n \ge 2$ (`1.357×` at $n = 4$).
6. **Quantum Circuits / Shadow Geometry & CG-HSTS audit (Batches QC1–QC2):** Exact standard-QM Kraus auditing of Shadow Geometry v1.0/v1.2 refutes v1.0's GHZ protection and `3%` threshold (exact D0 pinching hits v1.2's `99.18%` population floor smoothly with slope ratio `0.9863`), while uncovering the **Alignment Illusion**: active blind-reset 3-qubit SACR crushes logical entanglement $I(Q:S)$ `7,317×` below Passive DFS on Sherbrooke specs (`0.000180` vs `1.3191` bits) and `-31.5%` even on zero-error hardware via Knill–Laflamme / erasure-flag violation. Moving to the minimal 4-qubit Knill–Laflamme LNCY code genuinely breaks the illusion on pure $T_1$ (`1.978` bits, break-even $p_{\text{err}}^* = 7.83\times 10^{-4}$), yet loses to Passive DFS above $\rho_{\text{corr}}^* = 0.748$ even at zero gate error. In exact monitored $L = 4$ brickwork circuits, total Holevo gain $I(Q:SR) - I_{\text{forget}}$ reaches `+1.09` bits while conditional $\Delta_{\text{MBF}} = I(Q:S \mid R) - I_{\text{forget}}$ exhibits a negative sparse-Release phase where $I(Q:R)$ leakage dominates. Pivoting active control to spectator shadow spectroscopy yields genuine wins — spatially (`2X+2Y` beating the infinite-sample `4Y` oracle from 128 Cotton-damped shots) and temporally (one spectator alternating `X, Y` under OU drift reaching `98.7%` of exact HMM above $a_\times \approx 0.81$) — while stress-testing Prior-Free CG-HSTS v2.0 on real quantum-shot circuit search exposes a $\tau_1^2 = 0$ equal-mean root-exploration blind spot and a `4.68×` robust-most-visited UCT benchmark confounder.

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

# Run Batches QC1–QC2 (Quantum Circuits / Shadow Geometry track) and audits (~26 sec total)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" qc1score.py && "$OLDPWD/.venv/bin/python" indep_qc1.py)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" qc2score.py && "$OLDPWD/.venv/bin/python" indep_qc2.py)

# Run Batch AL / MP2 (Continuous Monitoring Part 3 + Online Microprediction) and audit (~28 sec)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" alscore.py && "$OLDPWD/.venv/bin/python" indep_al.py)

# Run Batch MP3 (Quantum Observation Commons + Non-Gaussian Z-Streams/Block-Schur + Jensen Shift) (~80 sec)
(cd knowledge/claude && "$OLDPWD/.venv/bin/python" mp3score.py && "$OLDPWD/.venv/bin/python" indep_mp3.py)
```

---

## Sibling Repository

- [`andrewmureddu/prediction-field-old`](https://github.com/andrewmureddu/prediction-field-old) — the earlier, separate **classical forecasting-field / empirical-data branch** (July 2026, sessions 1–24, `exp001–017`, reconstructed Nov 2026), which tested a signed PDE prediction field against GJP, Metaculus, and PredictionBook forecasting datasets.
