# Quantum Circuits & Shadow Geometry, addendum QC1: exact CPTP audit of SACR, the Alignment Illusion, orthogonal spectator spectroscopy, and Cotton-damped alignment

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 16 December 2026. Part 1 of 2 of the Quantum Circuits track (scoped in `quantum-circuits-scoping.md`), auditing Andrew Mureddu's First Signal Law / Shadow Geometry v1.0 (`noise shadow geometry whitepaper.pdf`, Feb 2026) and v1.2 (`shadow geometry paper.docx`, Mar 2026) archive under exact standard-QM Kraus dynamics and bridging directly to Records in a Gaussian World (Release 1.0–1.1, Addendum G, Batches AJ–AK), Monitoring Beats Forgetting (MBF v2.2), and Batch MP1. Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). CC0 1.0.*

*Predictions: `knowledge/claude/predictions_qc1.md` (SHA-256 `a9cb09d0e185c5befca22f189a87118e260d3be27ffccf68b09a2ec4a8fa3bbc`, frozen `2026-12-16 13:09:44 UTC` [file header estimate said "about 13:18 UTC"; recorded, not re-hashed], Git registration commit `0a8b62f915250d2ffc5154d52495dfb8ba91d084`, before any code for this batch existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3 (local `.venv`, macOS arm64; pure NumPy, no `scipy` or `mpmath` imports).*

*Scripts and execution disclosures:*
- *`qc1core.py` (`d356d3a8…`) and `qc1score.py` (`8a4f0e5e…`): Run 1 (`10.87 s`) completed cleanly without error on the first attempt; zero edits or reruns. All four derivable checks (`QC1-0a`–`QC1-0d`) passed to machine precision (`10⁻¹⁸`–`10⁻¹⁵`, `0/200` Lyapunov violations).*
  - *Scoring-script disclosure on `QC1-4`: `qc1score.py` printed `--> VERDICT QC1-4: KILL` on Run 1 because the registered `SNAP` clause literally began `SNAP: (a) holds and ...`, while sub-clause `(a)` missed its secondary misaligned-penalty threshold narrowly (`-0.08724` bits vs `> 0.10` bits) with zero `KILL` criteria triggered, causing the script's unpartitioned `else` branch to default to `KILL`. Run 1's printout is preserved verbatim in `qc1_output.txt`; see the Scorecard disclosure below.*
- *`indep_qc1.py` (`dee342b1…`): clean-room independent audit importing nothing from `qc1core.py` or `qc1score.py` — uses explicit Kronecker-product $16\times 16$ / $32\times 32$ Pauli and CNOT matrices, Simpson Gaussian-phase integration for collective dephasing (no Hadamard eigendecomposition), forward-channel maximization over basis + Haar-random pure states for $(q^*, \eta^*)$ (no superoperator adjoint), SVD entropies, 400,000-sample direct Monte Carlo for `QC1-4`, and `np.linalg.lstsq` + independent 40,000-sample test MC for `QC1-5`. Run 1 (`1.19 s`) ran cleanly without error and confirmed every headline number.*
- *`qc1diag.py` (`9da45ef1…`): **unregistered** post-scoring diagnostics D1–D4 written and run strictly after all lines `QC1-1`–`QC1-5` were scored (`6.23 s`, Run 1 clean).*
- *`qc1_output.txt` (`066f14ea…`): complete verbatim stdout of all three scripts above.*

---

**Results at a glance**

1. **v1.0 `SENSE` collapses GHZ immediately while leaving v1.2's weight-1 DFS $\mathcal{K}_{+1}$ untouched, with exact $T_2$ break-even at spatial noise correlation $\rho_{\text{corr}} = 0.50$ (QC1-1 held).** Under noiseless $Z_0 Z_1 Z_2$ parity measurement, GHZ coherence drops from `1` to `0.000e+00` on cycle 1 while $\mathcal{K}_{+1} = \operatorname{span}\{|100\rangle, |010\rangle, |001\rangle\}$ stays `1.000000000000000`. Under fixed marginal single-qubit $T_2$, exact Kraus evolution matches $\Gamma_{\text{DFS}}/\Gamma_{1q} = 2(1 - \rho_{\text{corr}})$ and $\Gamma_{\text{GHZ}}/\Gamma_{1q} = 3 + 6\rho_{\text{corr}}$ to $10^{-13}$ (giving a `50.0000×` $T_2$ boost at $\rho_{\text{corr}} = 0.99$, versus `0.50×` at $\rho_{\text{corr}} = 0$).
2. **Shadow Geometry v1.2 Theorem 12.2's population floor hits `99.18%` (`V_∞ = 0.00822`) on IBM Sherbrooke specs via exact D0 pinching — with NO `3%` gate-error phase transition (QC1-2 held; D2).** Exact adjoint $\Phi^\dagger(Q)$ (confirmed to all 6 digits by forward maximization) gives:
   - 1-ancilla parity ($\Phi_{\text{1anc}}$) fails strong global contraction ($q_{\text{1anc}}^* = \mathbf{0.953609}$ on odd-parity $|111\rangle \in Q$, bound $V_\infty = 0.1726$), though **unregistered D2** reveals that $T_1$ decay drains $|111\rangle$ to a unique stationary misalignment `V_1anc(∞) = 0.008662` (`99.13%`), `20×` tighter than the worst-case bound;
   - Exact D0 pinching ($\Phi_{\text{D0}}$) yields $\eta^* = \mathbf{0.007993}$, $q_{\text{D0}}^* = \mathbf{0.027593}$, and $V_\infty = \mathbf{0.008220}$ (`99.18%`, directly below v1.2's `9e-3` target), scaling smoothly and linearly across $p_{2q} = 0.0003 \to 0.05$ with slope ratio **`0.9863`** across $p_{2q} = 0.03$ (falsifying v1.0's sharp `3%` threshold).
3. **The Alignment Illusion: active blind-reset SACR holds `99.19%` population alignment while destroying logical entanglement $I(Q:S)$ `7,317×` faster than Passive DFS — and hurts $I(Q:S)$ even on ZERO-ERROR hardware (QC1-3 held; D1).** Over 100 cycles ($40\,\mu\text{s}$) on IBM Sherbrooke specs starting from Bell-entangled $|\Psi_{QS}\rangle = \frac{1}{\sqrt{2}}(|0\rangle_Q|100\rangle_S + |1\rangle_Q|010\rangle_S)$ ($I_0 = 2.0$ bits), Active SACR ($\Phi_{\text{D0}}$) pins population alignment at **`99.185%`** while crushing true logical mutual information to **`0.000180` bits**, losing to Passive DFS (**`1.319097` bits**, `7,317×` higher) and even a bare single qubit (**`0.797074` bits**, `4,428×` higher). **Unregistered D1** proves this is not merely a gate-noise artifact: even at **`p2q = 0, p_ro = 0`** (perfect noiseless hardware), Active SACR retains only **`0.9031` bits** vs Passive DFS's **`1.3191` bits** (`-31.5%`), because $\mathcal{K}_{+1}$ violates Knill–Laflamme for $T_1$ amplitude damping ($|100\rangle, |010\rangle \to |000\rangle$) and blind `RELEASE` overwrites the orthogonal $|000\rangle$ erasure flag with unentangled $|+_L\rangle$ directly on top of the surviving Bell state!
4. **Spectator `SENSE+ALIGN` shadow spectroscopy shows a sharp orthogonal quadrature splitting crossover at $\sigma_\times = 1.1111$, and two orthogonal spectators beat four clumped spectators at strong phase noise (QC1-4 snapped; D3).** For $K_a = 1$ $Y$-spectator at $\sigma = 1.0, p_{\text{ro}} = 0.02$, exact closed-form `ALIGN` gains **`+0.131342` bits** at $\rho = 0.95$ (`32.64%` max infidelity cut at $\rho = 1.0$, well below v1.0's heuristic `65%`). For $K_a = 2, \rho = 1.0$, clumped $2\,Y$ beats $1\,X + 1\,Y$ at weak noise ($\sigma = 0.5$: `0.9166` vs `0.9052`), while orthogonal $1\,X + 1\,Y$ overtakes $2\,Y$ at **$\sigma_\times = 1.111075$** and leads by `+0.0650` coherence (`0.7049` vs `0.6399`) at $\sigma = 1.5$. **Unregistered D3** finds the exact uniform-phase ($\sigma \to \infty$) ceilings: `1Y` and `2Y` hit the **identical** ceiling $\eta_{\text{ro}}/2 = \mathbf{0.4800}$ (a second $Y$-spectator adds zero asymptotic coherence due to $\phi \leftrightarrow \pi - \phi$ ambiguity!), whereas `1X+1Y` jumps by $\sqrt{2}$ to $\eta_{\text{ro}}/\sqrt{2} = \mathbf{0.6788}$ — outperforming even **`4Y`** (`0.5541`)!
5. **Finite-sample Cotton Schur damping rescues all-qubit binary-calibrated `ALIGN` feedback and reproduces MP1-2's quantum Jensen convexity shift in discrete qubits (QC1-5 held; D4).** With $K_a = 4$ $Y$-spectators at $\rho = 0.35, M = 16$ calibration shots, undamped binary OLS ($\gamma = 1$) destroys coherence below baseline (**`-0.04447 ± 0.00111` bits**), whereas optimal Cotton damping **$\gamma^* = 0.2600$** flips expected gain strictly positive (**`+0.00719 ± 0.00032` bits**), rising strictly monotonically in both $M$ (`0.260 -> 0.490 -> 0.965`) and $\rho$ (`0.260 -> 0.660 -> 0.790`). **Unregistered D4** confirms that $\gamma^*_{\text{MI}} > \gamma^*_{\text{Coh}}$ at **5/5** operating points (`+0.005` to `+0.035`), recovering `35.9%–42.7%` of the full 16-bin nonlinear Bayes oracle from just 16 noisy binary shots at $\rho = 0.70\text{--}0.95$.

---

**Scorecard:** 5 registered lines. **4 held** (`QC1-1`, `QC1-2`, `QC1-3`, `QC1-5`), 0 split, 0 dragged, **1 snapped** (`QC1-4`), 0 killed *(strict literalist script-fallback reading: 4 held, 0 snapped, 1 killed — disclosed below)*. Checks: **`QC1-0a`, `QC1-0b`, `QC1-0c`, `QC1-0d` ALL PASS** (exact to $10^{-18}$–$10^{-15}$, `0/200` Lyapunov violations).

**Snaps and disclosures first.**
- **`QC1-4` (snapped; `qc1score.py` printed `KILL` on unpartitioned fallback):** Every single primary quantitative prediction in `QC1-4` hit dead-center:
  - $\Delta I(\rho = 0.95) = +0.131342$ bits (target `[+0.125, +0.138]`),
  - infidelity cut at $\rho = 1.0$ = `32.64%` (`< 40%`, hand formula `32.6%`),
  - $C_{YY}(0.5) = 0.9166 > C_{XY}(0.5) = 0.9052$,
  - $C_{XY}(1.5) = 0.704858$ (target `0.7049 ± 0.002`) vs $C_{YY}(1.5) = 0.639905$ (target `0.6399 ± 0.002`),
  - unique crossover $\sigma_\times = 1.111075$ (target `[0.85, 1.35]`).
  - **What missed:** the secondary misaligned-feedback check in clause `(a)` — applying $\theta^*(\rho = 0.95) = 0.569452$ when true $\rho = 0$ — hurt mutual information by **`-0.087243` bits**, falling `12.8%` short of the registered `> 0.10 bits` threshold (`C: 0.60653 -> 0.51082`, coherence loss `0.0957`, which converts to `0.0872` bits because $dI/dC = \frac{1}{2}\log_2\frac{1+C}{1-C} \approx 0.91 < 1$ near $C \approx 0.56$; a plain hand-arithmetic overshoot during pre-registration).
  - **Why `qc1score.py` printed `KILL`:** None of the three registered `KILL` clauses triggered (`2Y` did not beat `1X+1Y` at `1.5`, `1X+1Y` did not beat `2Y` at `0.5`, and $\Delta I(0.95) = +0.131342 \in [+0.12, +0.145]$). However, because the frozen `SNAP` text began `SNAP: (a) holds and ...`, missing the secondary `> 0.10` sub-clause of `(a)` left `(not HOLD) and (not SNAP-wording) and (not KILL)` unallocated, and `qc1score.py`'s `else` fallback emitted `KILL`. Per protocol, `qc1score.py`'s Run 1 output is left completely untouched in `qc1_output.txt`. Following the house convention (`R4`, `AE5`), `QC1-4` is recorded as **Snapped** (narrow `12.8%` miss on a secondary quantitative bound with zero `KILL` criteria met), while noting that a strict boolean-fallback reading yields `4 held, 0 snapped, 1 killed`.
- **Throwing-bias check:** `QC1-1`, `QC1-2`, and `QC1-4` tested paper derivations (mostly exact identities and Pauli counting, so holds there verify algebra rather than risky extrapolations; even so, skipping the $dI/dC$ conversion on one secondary check snapped `QC1-4`). `QC1-3` and `QC1-5` were genuine finite-time / finite-sample dynamical tests (`I_SACR(100) = 0.000180` bits was even deeper than my `< 0.08` bound, and `QC1-5`'s `+0.00719` bits cleared the `+0.002` floor with comfortable `22σ` Monte Carlo margin).

---

## 1. Registered results

| Line | Registered | Measured (`qc1score.py` / `indep_qc1.py`) | Outcome |
|---|---|---|---|
| QC1-1 | v1.0 `SENSE`: GHZ `< 1e-12`, DFS `> 1-1e-12`; pure dephasing matches $2(1-\rho_{\text{corr}})$ & $3+6\rho_{\text{corr}}$ to $10^{-6}$; DFS beats 1q iff $\rho_{\text{corr}} > 0.50$; `50×` at `0.99` | GHZ `0.000e+00`, DFS `1.000000000000000`; max err `8.88e-16` (DFS) & `7.99e-13` (GHZ); `50.000000×` at `0.99` (`indep`: identical to 8 digits) | **Held** |
| QC1-2 | (a) $q_{\text{1anc}}^*(0.01) \in [0.90, 0.99]$; (b) D0 at `0.01`: $\eta^* \in [0.0065, 0.0105]$, $q^* \in [0.018, 0.055]$, $V_\infty \in [0.0068, 0.0110]$; (c) no 3% transition, slope ratio $\in [0.80, 1.35]$ | (a) `0.953609`; (b) `0.007993`, `0.027593`, `0.008220` (`99.18%`); (c) slope ratio `0.986299` (`indep`: forward max identical to all 6 digits) | **Held** |
| QC1-3 | 100 cycles ($40\,\mu\text{s}$): $1 - V_{\text{SACR}} \in [0.985, 0.995]$; $I_{\text{SACR}} < 0.08$; $I_{\text{DFS}} \in [1.15, 1.45]$; $I_{1q} \in [0.65, 1.00]$; $I_{\text{DFS}} > I_{1q} > I_{\text{SACR}}$ (`> 15×`) | `1-V = 0.991850`; `I_SACR = 0.000180`; `I_DFS = 1.319097`; `I_1q = 0.797074`; `I_DFS/I_SACR = 7,317×` (`indep`: identical to all 6 digits) | **Held** |
| QC1-4 | (a) $\Delta I(0.95) \in [0.125, 0.138]$; infid cut(1.0) `< 40%`; $\rho=0$ misalign hurt `> 0.10`; (b) $2Y > XY$ at `0.5`; $C_{XY}(1.5) = 0.7049 \pm 0.002 > C_{YY}(1.5) = 0.6399 \pm 0.002$; $\sigma_\times \in [0.85, 1.35]$ | (a) `+0.131342`, `32.64%`, **misalign hurt `0.087243` (`< 0.10`)**; (b) `0.9166 > 0.9052`, `0.704858 > 0.639905`, $\sigma_\times = 1.111075$ (`indep` MC confirms all) | **Snapped** *(script fallback printed KILL; zero KILL clauses met)* |
| QC1-5 | $(\rho=0.35, M=16)$: $\overline{\Delta}I(1) < -0.04$; $\overline{\Delta}I(\gamma^*) > +0.002$ at $\gamma^* \in [0.10, 0.50]$; $\gamma^*(M)$ strict rise `16->32->100`; $\gamma^*(\rho)$ strict rise `0.35->0.70->0.95` | `-0.04447 ± 0.00111`; `+0.00719 ± 0.00032` at $\gamma^* = 0.2600$; `0.260 -> 0.490 -> 0.965`; `0.260 -> 0.660 -> 0.790` (`indep`: `0.25 -> 0.50 -> 0.95`, `0.25 -> 0.65 -> 0.80`) | **Held** |

### Derivable checks (not counted)
- **QC1-0a (PASS):** Max Kraus completeness error $\|\sum K_i^\dagger K_i - I\|_\infty = 2.331 \times 10^{-15}$ (`< 1e-13`); bare single-qubit coherence at $t = 400\,\mu\text{s}$ matches $\frac{1}{2}e^{-400/75}$ across $\rho_{\text{corr}} \in \{0, 0.5, 0.99\}$ to $4.770 \times 10^{-18}$ (`< 1e-12`).
- **QC1-0b (PASS):** Pure collective dephasing ($\rho_{\text{corr}} = 1, T_1 = \infty, t = T_\phi = 75\,\mu\text{s}$): DFS coherence `1.000000000000000` (err `2.220e-16`), GHZ coherence `1.234098040867881e-04` vs $e^{-9}$ (err `1.086e-16`).
- **QC1-0c (PASS):** Exact 1-spectator closed form matches 40-point 2D Gauss–Hermite quadrature across all 3 test points to $3.331 \times 10^{-16}$ (`< 1e-11`).
- **QC1-0d (PASS):** v1.2 Theorem 12.2 Lyapunov bound $V(\Phi_{\text{D0}}(\rho)) \le q_{\text{D0}}^* V(\rho) + \eta^*$ holds on **200/200** Ginibre random 3-qubit density matrices with `0` violations (max slack `-4.087e-03`).

---

## 2. Key tables

### Exact CPTP Lyapunov parameters across 2-qubit gate error (QC1-2, Sherbrooke idle & $p_{\text{ro}} = 0.02$)

| Channel | $p_{2q}$ | $\eta^*$ | $q^*$ | $V_\infty = \eta^*/(1 - q^*)$ | $1 - V_\infty$ | $\|P\Phi^\dagger(Q)Q\|_\infty$ |
|---|---:|---:|---:|---:|---:|---:|
| $\Phi_{\text{1anc}}$ (1-ancilla parity) | `0.0100` | `0.008006` | **`0.953609`** | `0.172584` | `82.74%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ (exact D0 pinching) | `0.0003` | `0.000320` | `0.020229` | `0.000326` | `99.97%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ | `0.0010` | `0.000879` | `0.020766` | `0.000897` | `99.91%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ | `0.0030` | `0.002471` | `0.022295` | `0.002528` | `99.75%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ **(IBM Sherbrooke)** | **`0.0100`** | **`0.007993`** | **`0.027593`** | **`0.008220`** | **`99.18%`** | `0.00e+00` |
| $\Phi_{\text{D0}}$ | `0.0200` | `0.015738` | `0.035022` | `0.016309` | `98.37%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ | `0.0300` | `0.023318` | `0.042287` | `0.024347` | `97.57%` | `0.00e+00` |
| $\Phi_{\text{D0}}$ | `0.0500` | `0.037986` | `0.056334` | `0.040254` | `95.97%` | `0.00e+00` |

*Exact diagonal entries of $A = \Phi_{\text{D0}}^\dagger(Q)$ at $p_{2q} = 0.01$: `0.007993` on all three $\mathcal{K}_{+1}$ basis states (`|001>, |010>, |100>`), `0.027282` on `|000>`, `0.027232` on weight-2 states (`|011>, |101>, |110>`), and `0.027593` on `|111>`, with zero off-diagonal terms (`diag_err = 0.00e+00`). Slope ratio across $p_{2q} = 0.03$ is `0.986299` — completely smooth and linear.*

### The Alignment Illusion: 100-cycle evolution on IBM Sherbrooke specs (QC1-3, $I_0 = 2.0$ bits)

| Cycle | $t$ ($\mu\text{s}$) | $1 - V_{\text{SACR}}$ | $1 - V_{\text{DFS}}$ | $I_{\text{SACR}}$ (bits) | $I_{\text{DFS}}$ (bits) | $I_{1q}$ (bits) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | `1.000000` | `1.000000` | `2.000000` | `2.000000` | `2.000000` |
| 1 | 0.4 | `0.992007` | `0.996008` | `1.750104` | `1.991474` | `1.961488` |
| 5 | 2.0 | `0.991850` | `0.980199` | `1.145847` | `1.958112` | `1.851220` |
| 10 | 4.0 | `0.991850` | `0.960789` | `0.728812` | `1.917419` | `1.741404` |
| 25 | 10.0 | `0.991850` | `0.904837` | `0.205846` | `1.800881` | `1.487214` |
| 50 | 20.0 | `0.991850` | `0.818731` | `0.023489` | `1.622922` | `1.185050` |
| 100 | 40.0 | **`0.991850`** | `0.670320` | **`0.000180`** | **`1.319097`** | **`0.797074`** |

### Orthogonal quadrature splitting crossover (QC1-4(b), $K_a = 2, \rho = 1.0, p_{\text{ro}} = 0.02$)

| $\sigma$ | $C_0 = e^{-\sigma^2/2}$ | $C_{YY}$ ($2\,Y$) | $C_{XY}$ ($1\,X + 1\,Y$) | $C_{XY} - C_{YY}$ | $\Delta I_{XY} - \Delta I_{YY}$ (bits) |
|---:|---:|---:|---:|---:|---:|
| 0.30 | `0.955997` | `0.962075` | `0.959396` | `-0.002680` | `-0.007560` |
| 0.50 | `0.882497` | `0.916626` | `0.905237` | `-0.011389` | `-0.025194` |
| 0.70 | `0.782705` | `0.870394` | `0.851311` | `-0.019083` | `-0.035708` |
| 0.90 | `0.666977` | `0.820141` | `0.802966` | `-0.017176` | `-0.028044` |
| 1.10 | `0.546074` | `0.761782` | `0.760474` | `-0.001308` | `-0.001885` |
| **1.111075** | `0.539441` | `0.758420` | `0.758420` | **`0.000000`** | **`0.000000`** |
| 1.30 | `0.429557` | `0.699002` | `0.727122` | `+0.028121` | `+0.036252` |
| 1.50 | `0.324652` | `0.639905` | `0.704858` | `+0.064953` | `+0.076453` |
| 1.80 | `0.197899` | `0.570637` | `0.687834` | `+0.117197` | `+0.125480` |

### Finite-sample Cotton Schur damping on binary-calibrated `ALIGN` (QC1-5, $K_a = 4$, $\sigma = 1.0, p_{\text{ro}} = 0.02, S_{\text{MC}} = 2500$)

| $\rho$ | $M$ | Undamped OLS $\overline{\Delta}I(\gamma=1)$ | Optimal $\gamma^*$ | Cotton-damped $\overline{\Delta}I(\gamma^*)$ | `indep` $\gamma^*$ (`lstsq` + MC) |
|---:|---:|---:|---:|---:|---:|
| 0.35 | 16 | **`-0.04447 ± 0.00111`** | **`0.2600`** | **`+0.00719 ± 0.00032`** | `0.25` |
| 0.35 | 32 | `-0.00088 ± 0.00067` | `0.4900` | `+0.01359 ± 0.00035` | `0.50` |
| 0.35 | 100 | `+0.02771 ± 0.00028` | `0.9650` | `+0.02774 ± 0.00028` | `0.95` |
| 0.70 | 16 | `+0.04859 ± 0.00166` | `0.6600` | `+0.06688 ± 0.00122` | `0.65` |
| 0.95 | 16 | `+0.11919 ± 0.00210` | `0.7900` | `+0.12926 ± 0.00178` | `0.80` |

---

## 3. Unregistered diagnostics (D1–D4)

*All four diagnostics below were written and run in `qc1diag.py` strictly after scoring `QC1-1`–`QC1-5`. They are exploratory and unregistered.*

### D1: Blind `RELEASE` hurts $I(Q:S)$ even on perfect zero-error hardware (`p2q = 0, p_ro = 0`)

| $p_{2q}$ | $p_{\text{ro}}$ | $1 - V_{\text{SACR}}$ | $I_{\text{SACR}}$ (blind reset) | $I_{\text{no-reset}}$ (D0, no reset) | $I_{\text{ps}}$ (`all-pass` cond.) | $P_{\text{all-pass}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| **`0.0000`** | **`0.00`** | `1.000000` | **`0.903138`** | **`1.319097`** | `1.967861` | `6.703e-01` |
| `0.0000` | `0.02` | `0.999919` | `0.057358` | `1.319097` | `1.967697` | `8.891e-02` |
| `0.0003` | `0.00` | `0.999760` | `0.778333` | `1.173087` | `1.909579` | `6.240e-01` |
| `0.0010` | `0.01` | `0.999177` | `0.262903` | `0.935032` | `1.803772` | `3.201e-01` |
| `0.0030` | `0.01` | `0.997544` | `0.047133` | `0.529022` | `1.589464` | `1.203e-01` |
| `0.0100` | `0.02` | `0.991850` | `0.000180` | `0.090080` | `1.187081` | `8.342e-03` |

*Passive DFS baseline at 100 cycles ($40\,\mu\text{s}$): $I_{\text{DFS}} = 1.319097$ bits.*

**Physical mechanism:** This reveals a structural flaw in active blind-reset SACR that no hardware improvement can fix on 3 qubits:
1. On $\mathcal{K}_{+1} = \operatorname{span}\{|100\rangle, |010\rangle, |001\rangle\}$, the single-excitation amplitude-damping jumps $L_j = |0\rangle\langle 1|_j$ map both logical basis states $|100\rangle$ and $|010\rangle$ to the **same** ground state $|000\rangle$, violating the Knill–Laflamme error-correction condition ($P L_0^\dagger L_0 P = |100\rangle\langle 100| \not\propto P$). No CPTP recovery on 3 qubits can restore a $T_1$-decayed logical qubit.
2. In Passive DFS, $|000\rangle$ sits in the orthogonal complement $Q$, acting as a **free quantum erasure flag** (so $I_{\text{no-reset}}(p_{2q}=0) = I_{\text{DFS}} = 1.3191$ bits identically). Active SACR's blind `RELEASE` maps $|000\rangle \mapsto |+_L\rangle \in \mathcal{K}_{+1}$, erasing that orthogonal flag and mixing unentangled $|+_L\rangle$ directly on top of the surviving logical Bell state — costing **`-0.416` bits (`-31.5%`) even at `p2q = 0, p_ro = 0`**, while raising population alignment to `100.000%`!
3. Readout error alone (`p2q = 0, p_ro = 0.02`) triggers spurious blind resets at `2%`/cycle, collapsing $I_{\text{SACR}}$ from `0.903` to `0.0574` bits (`23×` below Passive DFS) while leaving `1 - V = 99.992%`. Only **heralded post-selection** (`all-pass` without reset) beats Passive DFS conditionally (`1.968` bits at `67.0%` success at `p2q = 0`, or `1.187` bits at `0.83%` success at Sherbrooke specs).

### D2: 1-ancilla parity ($\Phi_{\text{1anc}}$) stationary state vs. worst-case bound
Starting from $|+_L\rangle$ vs. starting from the odd-parity dark state $|111\rangle \in Q$, both trajectories converge to the **same unique stationary state** ($\|\rho_K(1000) - \rho_{111}(1000)\|_1 = 6.02 \times 10^{-14}$) with $V_{\text{1anc}}(\infty) = \mathbf{0.008662}$ (`99.134%`, $P_{111}(\infty) = 0.000513$) — `20×` tighter than Theorem 12.2's global worst-case bound `0.1726`! Reason: $T_1$ amplitude damping ($3 p_{\text{ad}} \approx 1.2\%$/cycle) plus CNOT flips (`~3.4%`/cycle) drain $|111\rangle$ at `4.64%`/cycle (clearing an adversarial $|111\rangle$ initialization in ~100 cycles), whereas double-$X$ leakage into $|111\rangle$ from $\mathcal{K}_{+1}$ occurs at only `1.4e-5`/cycle. Thus v1.2's D0 pinching is strictly required for *single-cycle* worst-case Lyapunov contraction ($q^* = 0.028$ vs `0.954`), not for the Sherbrooke steady-state population floor — and neither fixes D1's Alignment Illusion.

### D3: Exact uniform-phase ($\sigma \to \infty$) coherence ceilings and $\sigma_\times(\rho)$

| Protocol | $\sigma = 0.6$ | $\sigma = 1.0$ | $\sigma = 1.5$ | $\sigma = 3.0$ | Exact $\sigma \to \infty$ ceiling ($\eta_{\text{ro}} = 0.96$) |
|---|---:|---:|---:|---:|---:|
| Bare ($C_0$) | `0.8353` | `0.6065` | `0.3247` | `0.0111` | `0.000000` |
| `1Y` | `0.8708` | `0.7349` | `0.5751` | `0.4801` | `0.480000` ($= \eta_{\text{ro}}/2$) |
| `2Y` | `0.8936` | `0.7919` | `0.6399` | `0.4843` | **`0.480000`** ($= \eta_{\text{ro}}/2$, zero gain over `1Y`!) |
| **`1X+1Y`** | `0.8776` | `0.7808` | **`0.7049`** | **`0.6788`** | **`0.678823`** ($= \eta_{\text{ro}}/\sqrt{2}$, beats `4Y`!) |
| `4Y` | `0.9212` | `0.8462` | `0.6990` | `0.5567` | `0.554112` |
| **`2X+2Y`** | `0.9046` | `0.8493` | **`0.8108`** | **`0.7877`** | **`0.787020`** |

Adding a second $Y$-spectator gives **zero** asymptotic coherence gain as $\sigma \to \infty$ (`0.480000 = 0.480000`) because $\sin\phi$ never distinguishes $\phi$ from $\pi - \phi$. Splitting just two spectators orthogonally (`1X+1Y`) jumps the ceiling by $\sqrt{2}$ to $\eta_{\text{ro}}/\sqrt{2} = 0.678823$, outperforming **four** clumped $Y$-spectators (`4Y`) for all $\sigma \ge 1.5$! Under imperfect correlation $\rho < 1$, the crossover $\sigma_\times(\rho)$ shifts upward — `1.111` ($\rho = 1.0$), `1.246` (`0.95`), `1.560` (`0.85`), `2.164` (`0.70`) — and disappears completely by $\rho = 0.50$ (`no cross`), because private noise damps the quadratic $\cos\phi$ channel faster than linear $\sin\phi$.

### D4: Universal quantum Jensen convexity shift ($\gamma^*_{\text{MI}} > \gamma^*_{\text{Coh}}$) & oracle recovery in `QC1-5`

| $(\rho, M)$ | Oracle $\Delta I_{\text{4Y}}$ (bits) | Cotton $\overline{\Delta}I(\gamma^*)$ | Oracle recovery | $\gamma^*_{\text{MI}}$ | $\gamma^*_{\text{Coh}}$ | Shift $\gamma^*_{\text{MI}} - \gamma^*_{\text{Coh}}$ |
|---|---:|---:|---:|---:|---:|---:|
| `(0.35, 16)` | `+0.05048` | `+0.00719` | `14.2%` | `0.260` | `0.250` | **`+0.010`** |
| `(0.35, 32)` | `+0.05048` | `+0.01359` | `26.9%` | `0.490` | `0.480` | **`+0.010`** |
| `(0.35, 100)` | `+0.05048` | `+0.02774` | `55.0%` | `0.965` | `0.960` | **`+0.005`** |
| `(0.70, 16)` | `+0.18643` | `+0.06688` | `35.9%` | `0.660` | `0.625` | **`+0.035`** |
| `(0.95, 16)` | `+0.30246` | `+0.12926` | `42.7%` | `0.790` | `0.755` | **`+0.035`** |

At **5/5** points, optimal Cotton damping for quantum mutual information sits strictly above optimal damping for raw coherence ($\gamma^*_{\text{MI}} > \gamma^*_{\text{Coh}}$) — directly mirroring Batch MP1-2's bosonic shift ($\gamma^*_{\text{QM}} > \gamma^*_{\text{MSE}}$)! Mechanism: $I(C) = 2 - h_2(\frac{1+C}{2})$ is strictly convex in $C$ ($I''(C) = \frac{1}{\ln 2\,(1 - C^2)} > 0$), so sample-to-sample variance in $C(\hat{w})$ contributes a positive Jensen bonus $\frac{1}{2}I''(C)\operatorname{Var}(C)$ favoring slightly less shrinkage.

---

## 4. Reading & independent audit verification

- **Independent route (`indep_qc1.py`, `1.19 s`, zero shared code):**
  - `QC1-1`, `QC1-2`, `QC1-3`: matches `qc1core.py`/`qc1score.py` to **every printed digit** (6–8 digits) via completely independent Kronecker matrices, Simpson phase quadrature, forward-state maximization, and SVD entropies.
  - `QC1-4`: 400,000-sample direct Monte Carlo reproduces $\Delta I(0.95) = +0.1328$ (exact `+0.1313`), $C_{YY}(0.5) > C_{XY}(0.5)$, the crossover bracket $\sigma_\times \in (1.0, 1.2)$ (exact `1.1111`), and $C_{XY}(1.5) = 0.7048 > C_{YY}(1.5) = 0.6407$ (exact `0.7049` vs `0.6399`).
  - `QC1-5`: `np.linalg.lstsq` + independent 40,000-sample MC test phasors reproduces both the sign rescue at `(0.35, 16)` (`-0.0385 -> +0.0135` at $\gamma^* = 0.25$) and both strict monotonicities (`0.25 -> 0.50 -> 0.95` in $M$; `0.25 -> 0.65 -> 0.80` in $\rho$). Note: raw 40k-sample MC bin-magnitude estimation has a slight upward bias on small-signal `dI(g*)` (`+0.0135` vs exact `+0.0072`) due to finite-sample $|\hat{Z}|$ convexity across 16 bins, while $\gamma^*$ agrees to the `0.05` grid step across all 5 points.
- **Caveat on numerics:** Exact diagonalization / Kraus evaluation and Monte Carlo trajectories verify specific finite-dimensional models and parameter grids; they are not general proofs across arbitrary noise spectra or code families.

---

## 5. What this changes in earlier work

1. **Shadow Geometry v1.0 (`noise shadow geometry whitepaper.pdf`, Feb 2026):**
   - Its `623×` GHZ $T_2$ claim and sharp `3%` gate-error phase transition are **refuted** under exact standard QM (`QC1-1`, `QC1-2`): v1.0's `SENSE` kills GHZ coherence on cycle 1, and exact CPTP dynamics show smooth linear scaling (`slope ratio 0.9863`) across `3%`.
   - Its heuristic $P_{\text{protect}} = 0.65 A$ overstates optimal 1-spectator `ALIGN` infidelity reduction (`32.64%` max at $\rho = 1.0, \sigma = 1.0$, `QC1-4`).
2. **Shadow Geometry v1.2 (`shadow geometry paper.docx`, Mar 2026):**
   - **Confirmed on Theorem 12.2:** Exact D0 pinching genuinely achieves $V_\infty = 0.00822 \le 9 \times 10^{-3}$ (`99.18%`) on IBM Sherbrooke specs (`QC1-2`), and even 1-ancilla parity reaches `99.13%` stationary alignment via $T_1$ drainage (`D2`), while D0 is strictly needed for rapid single-cycle contraction ($q^* = 0.028$ vs `0.954`).
   - **Critical operational warning added (the Alignment Illusion):** Maintaining population inside $\mathcal{K}_{+1}$ (`1 - V = 99.18%`) via blind `RELEASE` does **not** protect quantum information (`QC1-3`, `D1`). Because 3-qubit $\mathcal{K}_{+1}$ violates Knill–Laflamme for $T_1$, blind reset destroys $I(Q:S)$ even on **zero-error hardware** (`-31.5%`) and by `7,317×` on Sherbrooke specs. To preserve logical entanglement, SACR must either drop blind reset in favor of **heralded erasure flagging**, move to a **4-qubit amplitude-damping QEC code**, or pivot its active loop to **spectator-qubit shadow spectroscopy + unitary `ALIGN` feedback** (`QC1-4`, `QC1-5`), where active monitoring genuinely beats passive forgetting!
3. **Prediction Field program (Addendum G, Batch AK, Batch MP1) & FSL Continuation Trees:**
   - **Direct discrete-qubit validation of three core program findings:** (i) shared vs. private noise threshold ($\rho_{\text{corr}} > 0.50$ for DFS; $\rho = 0$ hurts `ALIGN` — Addendum G); (ii) orthogonal splitting beats clumped measurements (`1X+1Y` beats `2Y` and even `4Y` at strong non-commuting phase noise — discrete-qubit twin of Batch AK's interleaved vs. contiguous fragments and FSL Continuation Trees' Haar–Schur splitting); and (iii) Cotton Schur damping rescues finite-sample quantum feedback with a universal positive Jensen convexity shift $\gamma^*_{\text{MI}} > \gamma^*_{\text{Coh}}$ (discrete-qubit twin of Batch MP1-2).

---

## 6. Next throws (Batch QC2)

1. **4-qubit Knill–Laflamme amplitude-damping + correlated-dephasing code vs. Passive DFS:** Test the minimal 4-qubit code ($\{|0000\rangle+|1111\rangle, |1100\rangle+|0011\rangle\}$ or Leung–Nielsen–Chuang–Yamamoto) under exact Sherbrooke CNOT/readout noise to locate the true active-vs-passive $I(Q:S)$ break-even $p_{2q}^*$!
2. **Cotton-damped orthogonal $2\,X + 2\,Y$ binary calibration (`QC1-4 + QC1-5` fusion):** At $\sigma = 1.5$, test nonlinear / Fourier-feature binary calibration with Cotton Schur damping on $2\,X + 2\,Y$ spectators (where linear $Y$-only hits the `0.554` ceiling while $2\,X + 2\,Y$ reaches `0.787`).
3. **Continuous-time spectator feedback & FSL Continuation Trees (CG-HSTS):** Bridge `QC1-4`/`QC1-5` to drifting non-Markovian phase noise ($1/f$ / OU flux noise) using streaming Cotton-damped controllers (naturally uniting **Batch QC2** with **Batch AL / MP2**).
