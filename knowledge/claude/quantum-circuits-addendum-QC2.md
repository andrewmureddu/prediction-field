# Quantum Circuits & Shadow Geometry, addendum QC2: 4-qubit LNCY active QEC break-even, monitored hybrid-circuit MBF phases, Cotton-damped orthogonal calibration, temporal spectator interleaving, and CG-HSTS quantum-shot stress test

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 16 December 2026. Part 2 of 2 of the Quantum Circuits track (closing `quantum-circuits-scoping.md` §3 item 2 and `quantum-circuits-addendum-QC1.md` §6, and auditing Andrew Mureddu's First Signal Law White Paper §6.2 MIPT and `continuation_trees_oct2026.md` Prior-Free CG-HSTS v2.0 under exact standard-QM dynamics and real quantum Bernoulli shot noise). Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). CC0 1.0.*

*Predictions: `knowledge/claude/predictions_qc2.md` (SHA-256 `9d0e59d50e0ff1fceb2984bc2699ef5bacb1338dc08aba5e5d2c6ae2f2019d8f`, frozen `2026-12-16 15:02:40 UTC` [matching file header estimate "about 15:02 UTC"], Git registration commit `ddc3793876933c435c177437e4e04d9f0b9bf186`, before any code for this batch existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3 (local `.venv`, macOS arm64; pure NumPy, no `scipy` or `mpmath` imports).*

*Scripts and execution disclosures:*
- *`qc2core.py` (`a384bc89…`) and `qc2score.py` (`709eb580…`): Run 1 (`12.26 s`) completed cleanly without error on the first attempt; zero edits or reruns. Every forecast used a 100% mutually exclusive, collectively exhaustive (MECE) HOLD / SNAP / KILL partition.*
- *`indep_qc2.py` (`e5c57312…`): clean-room independent audit importing nothing from `qc2core.py` or `qc2score.py` — uses explicit Kronecker-product stabilizer-derived LNCY recovery + Simpson Gaussian-phase collective dephasing + SVD entropy (`QC2-1`), pure statevector trajectory unraveling at $p_{\text{noise}} = 0$ (`QC2-2`), `np.linalg.lstsq` + 40,000-sample direct MC test phasors (`QC2-3`), separate OU simulator + 61-grid HMM (`QC2-4`), and independent 200,000-sample MC tree + from-scratch CG-HSTS/UCT on 50 fresh seeds (`QC2-5`). Run 1 (`1.55 s`) completed cleanly without error and confirmed every headline verdict, including both kills.*
- *`qc2diag.py` (`349413c3…`): **unregistered** post-scoring diagnostics D1–D4 written and run strictly after all lines `QC2-1`–`QC2-5` were scored (`15.25 s`, Run 1 clean).*
- *`qc2_output.txt` (`9493e2c6…`): complete verbatim stdout of all three scripts above.*

---

**Scorecard:** 5 registered lines. **1 held** (`QC2-1`), 0 split, 0 dragged, **2 snapped** (`QC2-3`, `QC2-4`), **2 killed** (`QC2-2`, `QC2-5`). Checks: **`QC2-0a`, `QC2-0b`, `QC2-0c` PASS** (to $10^{-16}$–$10^{-13}$ / `0.001` MC); **`QC2-0d` FAIL** narrowly on `max[1*] = 0.699120` vs `[0.700, 0.706]` (a `0.00088` 3-bit discretization shortfall from continuous `0.7049`).

**Kills, snaps, and failed checks first.**
- **`QC2-2` (KILLED — and uncovers a three-phase MBF structure in monitored hybrid circuits):** I predicted a huge noiseless interior MBF peak $\Delta_{\text{MBF}}^{\max}(0) > +0.60$ bits (SNAP `> +0.20`). On 40 exact $L = 4, D = 6$ Haar brickwork circuits, peak $\Delta_{\text{MBF}}(0)$ reached only **`+0.1872 ± 0.0640` bits** at $p_{\text{meas}} = 0.35$ (falling `0.013` bits below SNAP `0.20`, though 100 circuits in D1 give `+0.2342` and `indep_qc2` gives `+0.2762` at `0.20`). **Much more importantly**, at sparse Release (`p_meas = 0.05, 0.10`) and $p_{\text{noise}} = 0$, **Forgetting strictly beat Monitoring on $I(Q:S \mid R)$** (`-0.0740`, `-0.0925` bits; confirmed on 100 circuits in D1 even with 2 pre-scrambling layers: `-0.0451`, `-0.0442` bits!). Why? Because $\Delta_{\text{MBF}} = [I(Q:SR) - I_{\text{forget}}(Q:S)] - I(Q:R)$ subtracts the information leaked into the mid-circuit record $R$: while the total Holevo gain $I(Q:SR) - I_{\text{forget}}$ is *always* strictly positive (reaching `+1.09` bits in D1!), at sparse measurement on 4 qubits $I(Q:R)$ exceeds the dephasing penalty of forgetting! Turning on local depolarizing noise ($p_{\text{noise}} = 0.02, 0.05, 0.10$) actually *flips* sparse-Release $\Delta_{\text{MBF}}$ positive (`+0.018`, `+0.022`, `+0.056` bits) while suppressing the global peak monotonically (`+0.187 -> +0.138 -> +0.099 -> +0.024`) and shifting $p_{\text{meas}}^*$ downward (`0.35 -> 0.20 -> 0.10`).
- **`QC2-5` (KILLED — exposes two structural vulnerabilities of Prior-Free CG-HSTS v2.0 outside synthetic Cantor priors):** On the exact 256-leaf `2Y` vs `1X+1Y` quantum-shot circuit search ($n_{\text{shots}} = 16, T = 128$, 100 paired seeds), Prior-Free CG-HSTS v2.0 crushed Uniform Random `3.3×` (`0.03792 ± 0.00481` vs `0.12567 ± 0.00844`, `[1*]` rate `81.0%`), **but lost slightly to Standard UCT with textbook robust most-visited recommendation** (`0.03365 ± 0.00394`, `[1*]` rate `90.0%`; paired $t = -0.664$; confirmed on 50 fresh seeds by `indep_qc2`: `0.03090` vs `0.02931`). Unregistered **D4** pinpoints the exact root causes:
  1. **Zero-mean coarse split ($\tau_1^2 = 0$):** On the real quantum circuit tree, `mean[0*] = +0.30267` (`2Y`) and `mean[1*] = +0.30329` (`1X+1Y`) are equal to 3 digits (`E[d_w^2] = 0.000000` at shell $k = 1$!), differing only in **variance** (`std 0.221` vs `0.310`) and **peak height** (`0.635` vs `0.699`). CG-HSTS's bottom-up Haar estimator infers $\hat{\tau}_1^2 \approx 0$ and collapses root UCB exploration variance $V_1 \to 0$ (worsening regret to `0.070` / `0.083` if $c_{\text{ucb}}$ is lowered to `0.5` / `0.3`).
  2. **MCTS benchmark recommendation-rule confounder:** Empirical-mean UCT (`0.13513` in D4 — the baseline used in `continuation_trees_oct2026.md` §5–6) is crushed `3.62×` by CG-HSTS (`0.03732`), **but** simply switching UCT to textbook robust most-visited recommendation cuts UCT's regret `4.68×` to **`0.02889`**, overtaking CG-HSTS (`c = 0.5`)! At matched $c = 1.0$, CG-HSTS (`0.03732`) still beats robust UCT (`0.04507`).
- **`QC2-3` (SNAPPED by `0.00018` bits on one sub-clause):** Every physical prediction came true — at $(\rho = 0.95, M = 128)$, Cotton-damped orthogonal `2X+2Y` (`+0.30550` bits) beat Cotton-damped `4Y` (`+0.24550` bits) by **`+0.06000` bits** (`>= +0.05`) AND beat the **infinite-sample `4Y` Bayes oracle** (`+0.28192` bits); at weak correlation $(\rho = 0.45, M = 32)$, undamped `2X+2Y` overfit negatively (`-0.03691` bits), Cotton damping ($\gamma^* = 0.037$) flipped it strictly positive, and `4Y` (`+0.01067`) reversed ahead of `2X+2Y`. It missed HOLD solely because the rescued weak-correlation gain landed at **`+0.00182` bits** vs the registered `+0.00200` edge.
- **`QC2-4` (SNAPPED on the `> +0.20` margin over memoryless `1Y`):** All qualitative claims and crossovers held cleanly — at $\sigma = 1.5, a = 0.95$, ONE single spectator alternating `X, Y, X, Y, ...` (`EWMA_XY = 0.7056`, `HMM_XY = 0.7147`) beat streaming `Y`-only (`EWMA_Y = 0.6364`, `HMM_Y = 0.6454`) by **`+0.0692` coherence** (capturing `98.7%` of the exact 101-grid HMM Bayes filter!), while at $\sigma = 0.5$, `Y`-only won (`0.9402 > 0.9299`). It snapped only because `EWMA_XY - mem1Y = +0.1724` fell below `+0.20` — and **D3** proves even the exact HMM Bayes oracle is physically capped at `+0.1834` at $a = 0.95$ (crossing `+0.20` for $a \ge 0.97$!).
- **`QC2-0d` (FAIL by `0.00088`):** Discrete 3-bit $\theta_-$ quantization (`step = π/8`) capped `max[1*]` at `0.699120` vs `[0.700, 0.706]`, leaving the `0.0638` branch gap and harmonic-weight identities intact.
- **Throwing-bias check:** Two clear instances of over-optimistic hand estimation: extrapolating a large-$L$ MBF peak (`> +0.60` bits) onto $L = 4$ without subtracting $I(Q:R)$ (`QC2-2`), and carrying CG-HSTS's synthetic Cantor-GP `3.8×` win over empirical-mean UCT onto a smooth, zero-coarse-split ($\tau_1^2 = 0$) quantum surface against *robust-child* UCT (`QC2-5`). Both kills were caught cleanly by strict pre-registration and independently confirmed by `indep_qc2.py`.

---

**Results at a glance**

1. **4-qubit LNCY Knill–Laflamme QEC breaks the Alignment Illusion on pure $T_1$ below $p_{\text{err}}^* = 7.83 \times 10^{-4}$, yet loses to Passive 3-qubit DFS above $\rho_{\text{corr}}^* = 0.748$ even on zero-error hardware (QC2-1 held; D2).** Over $40\,\mu\text{s}$ of pure $T_1 = 100\,\mu\text{s}$, Active LNCY achieves **`1.977664` bits** at $p_{\text{err}} = 0$ (`+0.637` bits above Passive DFS `1.340640` and `+0.703` above Bare `1.274348`), with exact break-even **`p_err* = 7.829e-4`** per qubit per cycle. On IBM Sherbrooke correlated dephasing ($T_2 = 75\,\mu\text{s}, \rho_{\text{corr}} = 0.99$), even zero-error LNCY collapses to classical $Z$-correlation **`1.047562` bits** (`-0.272` below Passive DFS `1.319097`). Unregistered **D2** maps the full `(rho_corr, p_err)` phase diagram: zero-error LNCY crosses Passive DFS at **`rho_corr* = 0.74830`**, dropping below `0.50` once $p_{\text{err}} = 3 \times 10^{-4}$.
2. **Exact monitored hybrid brickwork circuits exhibit three distinct MBF phases in $p_{\text{meas}}$, with Forgetting beating Monitoring at sparse Release (QC2-2 killed; D1).** Decomposing $\Delta_{\text{MBF}} = [I(Q:SR) - I_{\text{forget}}(Q:S)] - I(Q:R)$ reveals that total Holevo gain is always positive (up to `+1.09` bits), while conditional $I(Q:S \mid R) - I_{\text{forget}}$ turns **negative** at sparse Release (`p_meas = 0.05..0.10`, $p_{\text{noise}} = 0$) because $I(Q:R)$ dominates, peaks positively in the intermediate window (`+0.187` to `+0.358` bits at `p_meas = 0.35`), and vanishes at $p_{\text{meas}} = 1$. Local depolarizing noise suppresses the peak monotonically (`+0.187 -> +0.138 -> +0.099 -> +0.024`) while flipping sparse-Release $\Delta_{\text{MBF}}$ positive by hiding $Q$ from $R$.
3. **Finite-sample Cotton-damped orthogonal `2X+2Y` beats the infinite-sample `4Y` Bayes oracle from 128 noisy binary shots at $\sigma = 1.5, \rho = 0.95$ (QC2-3 snapped).** Using equal $p/n = 4/M$ parameter complexity (`M/2` $X$-shots + `M/2` $Y$-shots), centered Cotton-damped `2X+2Y` achieves **`+0.30550` bits** at $M = 128$ (`+0.06000` bits over Cotton-damped `4Y` and `+0.02358` bits above the *infinite-sample* `4Y` Bayes oracle `+0.28192`!), while reversing at weak correlation $(\rho = 0.45, M = 32)$ where Cotton damping ($\gamma^* = 0.037$) rescues `2X+2Y` from `-0.03691` to `+0.00182` bits.
4. **One single spectator qubit alternating `X, Y, X, Y, ...` under slow OU drift shatters the $Y$-only wrap-around ceiling, reaching `98.7%` of the exact HMM Bayes filter (QC2-4 snapped; D3).** At $\sigma = 1.5, a = 0.95, \rho = 0.95$, streaming alternating `EWMA_XY` (`0.7056`) beats streaming `EWMA_Y` (`0.6364`) by `+0.0692` coherence (matching 101-grid `HMM_XY = 0.7147` vs `HMM_Y = 0.6454`), while `Y`-only wins at $\sigma = 0.5$ (`0.9402 > 0.9299`). Unregistered **D3** locates the exact persistence crossover at **$a_\times \approx 0.81$ ($\tau_c \approx 4.7\,\tau$)**; by $a = 0.99$, `HMM_Y` saturates at `0.7056` while `HMM_XY` climbs to **`0.8577`** (`+0.3245` above memoryless `1Y`).
5. **Prior-Free CG-HSTS v2.0 loses to robust most-visited UCT on smooth quantum-shot circuit search when competing branches share equal coarse mean ($\tau_1^2 = 0$) (QC2-5 killed; D4).** CG-HSTS v2.0 beats Uniform Random `3.3×` (`0.0379` vs `0.1257`) and empirical-mean UCT `3.62×` (`0.0373` vs `0.1351`), **but** loses to robust most-visited UCT (`0.0337` in `QC2-5`, `0.0289` in D4 at $c = 0.5$) because equal half-tree means (`+0.3027` vs `+0.3033`) drive $\hat{\tau}_1^2 \to 0$ and collapse CG-HSTS's root UCB exploration variance.

---

## 1. Registered results

| Line | Registered | Measured (`qc2score.py` / `indep_qc2.py`) | Outcome |
|---|---|---|---|
| QC2-1 | Pure $T_1$: $I_{\text{LNCY}}(0) \in [1.92, 2.00]$, monotone decreasing, $p_{\text{err}}^* \in [2\times 10^{-4}, 2.5\times 10^{-3}]$; Sherbrooke $\rho = 0.99, p = 0$: $I_{\text{LNCY}} \in [0.85, 1.15] < I_{\text{DFS}}$ | `1.977664`, strictly decreasing, $p_{\text{err}}^* = 7.829\times 10^{-4}$; Sherbrooke `1.047562 < 1.319097` (`indep`: identical to all 6 digits) | **Held** |
| QC2-2 | $p_{\text{noise}} = 0$: $S(Q \mid R)$ monotone, $\Delta_{\text{MBF}}^{\max}(0) > +0.60$ (SNAP `> +0.20`), boundaries `0 / <0.02`; peaks strictly decreasing across $p_{\text{noise}}$, `> +0.10` at `0.05` | Monotone $S(Q \mid R)$ & decreasing peaks (`0.187 -> 0.138 -> 0.099 -> 0.024`), **but** $\Delta_{\text{MBF}}^{\max}(0) = +0.1872$ (`< 0.20` SNAP) and negative `-0.074, -0.092` at sparse `p_meas = 0.05, 0.10` (`indep` confirms) | **Killed** |
| QC2-3 | $(\rho=0.95, M=128)$: `2X+2Y` beats `4Y` by $\ge 0.05$ & beats `4Y` oracle (`+0.2819`); $(\rho=0.45, M=32)$: $\Delta I_{2X2Y}(1) < -0.02$, $\gamma^* \in (0, 0.70)$ gives `> +0.002`, `4Y > 2X+2Y` | `(0.95, 128)`: `+0.30550` vs `+0.24550` (`+0.06000` & `> +0.28192`); `(0.45, 32)`: `-0.03691 -> +0.00182` (`g*=0.037`), `4Y=+0.01067` (missed `+0.002` by `0.00018`; `indep` confirms) | **Snapped** |
| QC2-4 | $\sigma = 1.5$: `EWMA_XY - mem1Y > 0.20`, `EWMA_XY - EWMA_Y > 0.05`, `HMM_XY - HMM_Y > 0.04`; $\sigma = 0.5$: `EWMA_Y > mem1Y` & `EWMA_Y > EWMA_XY` | $\sigma = 1.5$: `0.7056 - 0.5332 = +0.1724` (`< 0.20`), `XY - Y = +0.0692`, `HMM = +0.0693`; $\sigma = 0.5$: `0.9402 > 0.9299 > 0.9005` (`indep` confirms) | **Snapped** |
| QC2-5 | Prior-Free CG-HSTS $R_{\text{CG}} < 0.045$, strictly beats robust UCT ($t > 2.0$) & Random (`> 0.03`), `[1*]` rate `> 75%` | `R_CG = 0.03792` (`81%`), beats Random (`0.12567`) `3.3×`, **but loses to robust UCT `0.03365` (`90%`, $t = -0.664$)** (`indep`: `0.03090` vs `0.02931`) | **Killed** |

### Derivable checks (not counted)
- **QC2-0a (PASS):** LNCY 6-Kraus completeness error `4.441e-16` (`< 1e-13`); 100-cycle pure-$T_1$ baselines match exact closed forms `I_1q = 1.27434810` (`err = 1.55e-15`) and `I_DFS = 1.34064009` (`err = 1.78e-15`).
- **QC2-0b (PASS):** Haar $U(4)$ unitarity `1.62e-15`; noiseless trajectory purity `1.20e-13`; `|I(Q:S|R) - 2S(Q|R)| = 8.54e-14`; `dMBF(0) = 0.00e+00`; `S(Q|R; p_meas=1) = 1.19e-15`.
- **QC2-0c (PASS):** 101-grid HMM at $a = 0$ (`0.719132`) matches exact `QC1-4` closed form (`0.720177`) to `0.00105` (`< 0.005`).
- **QC2-0d (FAIL narrowly):** `max[0*] = 0.635298` (inside `[0.635, 0.641]`), `max[1*] = 0.699120` (`0.00088` below `[0.700, 0.706]` from 3-bit $\theta_-$ discretization; argmax leaf `165` in `[1*]`); harmonic weight identities exact.

---

## 2. Key tables

### 4-qubit LNCY active QEC break-even vs. Passive DFS & Bare 1q (QC2-1, 100 cycles = $40\,\mu\text{s}$)

| Regime | $p_{\text{err}}$ (per qubit/cycle) | $I_{\text{LNCY}}$ (bits) | $I_{\text{DFS}}$ (passive 3q) | $I_{1q}$ (bare) | $I_{\text{LNCY}} - I_{\text{DFS}}$ |
|---|---:|---:|---:|---:|---:|
| Pure $T_1$ ($T_2 = 200\,\mu\text{s}$) | `0.00000` | **`1.977664`** | `1.340640` | `1.274348` | **`+0.637023`** |
| Pure $T_1$ | `0.00010` | `1.850076` | `1.340640` | `1.274348` | `+0.509436` |
| Pure $T_1$ | `0.00030` | `1.665514` | `1.340640` | `1.274348` | `+0.324874` |
| Pure $T_1$ | `0.00060` | `1.450480` | `1.340640` | `1.274348` | `+0.109840` |
| Pure $T_1$ **(exact break-even)** | **`0.000783`** | **`1.340640`** | `1.340640` | `1.274348` | **`0.000000`** |
| Pure $T_1$ | `0.00100` | `1.225207` | `1.340640` | `1.274348` | `-0.115433` |
| Pure $T_1$ | `0.00200` | `0.832438` | `1.340640` | `1.274348` | `-0.508202` |
| **Sherbrooke ($T_2 = 75\,\mu\text{s}, \rho_{\text{corr}} = 0.99$)** | **`0.00000`** | **`1.047562`** | **`1.319097`** | `0.797074` | **`-0.271535`** |

### Monitored hybrid brickwork circuit $\Delta_{\text{MBF}}(p_{\text{meas}}, p_{\text{noise}})$ (QC2-2, $L = 4, D = 6$, 40 paired circuits)

| $p_{\text{meas}}$ | $p_{\text{noise}} = 0.00$ ($\overline{S}_{Q|R}$ / $\Delta_{\text{MBF}}$) | $p_{\text{noise}} = 0.02$ ($\Delta_{\text{MBF}}$) | $p_{\text{noise}} = 0.05$ ($\Delta_{\text{MBF}}$) | $p_{\text{noise}} = 0.10$ ($\Delta_{\text{MBF}}$) |
|---:|---:|---:|---:|---:|
| `0.00` | `1.0000` / `+0.0000` | `+0.0000` | `+0.0000` | `+0.0000` |
| `0.05` | `0.8730` / **`-0.0740`** | `+0.0177` | `+0.0219` | `+0.0141` |
| `0.10` | `0.6681` / **`-0.0925`** | `+0.0066` | `+0.0558` | **`+0.0240`** |
| `0.20` | `0.4675` / `+0.1500` | **`+0.1378`** | **`+0.0995`** | `+0.0174` |
| `0.35` | `0.1900` / **`+0.1872`** | `+0.0445` | `+0.0655` | `+0.0074` |
| `0.50` | `0.0531` / `+0.0754` | `+0.0125` | `+0.0111` | `+0.0058` |
| `0.75` | `0.0006` / `-0.0020` | `-0.0008` | `-0.0005` | `-0.0001` |
| `1.00` | `0.0000` / `-0.0001` | `-0.0000` | `-0.0000` | `-0.0000` |

### Cotton-damped orthogonal `2X+2Y` vs. clumped `4Y` calibration (QC2-3, $\sigma = 1.5, p_{\text{ro}} = 0.02$)

| $\rho$ | $M$ | `4Y` Cotton $\overline{\Delta}I(\gamma^*)$ [$\gamma^*$] | `2X+2Y` undamped ($\gamma=1$) | `2X+2Y` Cotton $\overline{\Delta}I(\gamma^*)$ [$\gamma^*$] | Margin (`2X2Y - 4Y`) |
|---:|---:|---:|---:|---:|---:|
| `0.95` | `24` | `+0.17395` [`1.350`] | `+0.19302` | `+0.19312` [`1.005`] | `+0.01917` |
| `0.95` | `48` | `+0.21756` [`1.500`] | `+0.25062` | `+0.25071` [`0.950`] | `+0.03316` |
| `0.95` | `128` | `+0.24550` [`1.500`] | `+0.30495` | **`+0.30550`** [`0.905`] | **`+0.06000`** *(beats `4Y` oracle `+0.28192`)* |
| `0.45` | `32` | **`+0.01067`** [`0.845`] | **`-0.03691`** | `+0.00182` [`0.037`] | `-0.00885` *(regime reversal)* |

### Single-spectator temporal orthogonal interleaving under OU drift (QC2-4, $K_a = 1, a = 0.95, \rho = 0.95$)

| $\sigma$ | Bare $C_0$ | Memoryless `1Y` | Streaming `EWMA_Y` | Streaming `EWMA_XY` | Exact `HMM_Y` | Exact `HMM_XY` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.5` | `0.8825` | `0.9005` | **`0.9402`** (`b=0.88, g=0.9`) | `0.9299` (`b=0.88, c0=0.30`) | **`0.9406`** | `0.9314` |
| `1.5` | `0.3247` | `0.5332` | `0.6364` (`b=0.75, g=1.8`) | **`0.7056`** (`b=0.82, c0=0.05`) | `0.6454` | **`0.7147`** |

---

## 3. Unregistered diagnostics (D1–D4)

*All four diagnostics below were written and run in `qc2diag.py` (`15.25 s`) strictly after scoring `QC2-1`–`QC2-5`. They are exploratory and unregistered.*

### D1: Exact two-term MBF decomposition & pre-scrambling in monitored hybrid circuits (`100` circuits, $p_{\text{noise}} = 0$)
Using $\Delta_{\text{MBF}} = [I(Q:SR) - I_{\text{forget}}(Q:S)] - I(Q:R)$ with $I(Q:R) = 1 - \overline{S}(Q \mid R)$:
- **0 pre-scrambling layers:** at $p_{\text{meas}} = 0.05, 0.10$, Holevo gain `I(Q:SR) - I_forget` is positive (`+0.0441, +0.2397`) **but smaller than $I(Q:R)$** (`0.1002, 0.2642`), making $\Delta_{\text{MBF}} = -0.0561, -0.0245$ negative! At $p_{\text{meas}} = 0.35$, Holevo gain surges to `+1.0259` vs $I(Q:R) = 0.7918$, giving peak $\Delta_{\text{MBF}} = \mathbf{+0.2342}$ bits.
- **2 pre-scrambling layers before Release:** raises peak $\Delta_{\text{MBF}}$ by `+53%` to **`+0.3577` bits** (`I(Q:SR) - I_forget = +1.0908` vs $I(Q:R) = 0.7332$ at $p_{\text{meas}} = 0.35$), **yet** sparse Release (`0.05, 0.10`) stays strictly negative (`-0.0451, -0.0442`) — confirming that the negative sparse-Release phase is an intrinsic finite-$L$ $I(Q:R)$-leakage effect, not merely an initial-layer artifact!

### D2: Full $(\rho_{\text{corr}}, p_{\text{err}})$ phase diagram on Sherbrooke ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, 40\,\mu\text{s}$)

| $\rho_{\text{corr}}$ | Bare $I_{1q}$ | Passive 3q DFS | Active 4q LNCY ($p_{\text{err}} = 0$) | Active 4q LNCY ($p_{\text{err}} = 3\times 10^{-4}$) | Winner ($p = 0$ / $3\times 10^{-4}$) |
|---:|---:|---:|---:|---:|---|
| `0.00` | `0.7971` | `0.8041` | **`1.2676`** | **`1.0213`** | LNCY / LNCY |
| `0.25` | `0.7971` | `0.8611` | **`1.1856`** | **`0.9463`** | LNCY / LNCY |
| `0.50` | `0.7971` | **`0.9460`** | **`1.1226`** | `0.8889` | LNCY / **DFS** |
| `0.70` | `0.7971` | `1.0466` | **`1.0852`** | `0.8545` | LNCY / **DFS** |
| `0.85` | `0.7971` | **`1.1556`** | `1.0633` | `0.8342` | **DFS** / **DFS** |
| `0.99` | `0.7971` | **`1.3191`** | `1.0476` | `0.8188` | **DFS** / **DFS** |

Exact zero-error LNCY vs. Passive DFS crossover on Sherbrooke: **$\rho_{\text{corr}}^* = 0.74830$** (falling below `0.50` at $p_{\text{err}} = 3 \times 10^{-4}$).

### D3: OU persistence scan $a \in [0, 0.99]$ ($\sigma = 1.5, \rho = 0.95$, `mem1Y = 0.5332`)
- Temporal interleaving (`HMM_XY`) trails `HMM_Y` for fast noise (`a = 0.00 -> -0.0486`, `a = 0.50 -> -0.0367`), crosses at **$a_\times \approx 0.81$ ($\tau_c \approx 4.7\,\tau$)** (`a = 0.80 -> -0.0034`, `a = 0.90 -> +0.0341`), reaches `+0.0706` (`+0.1834` above `mem1Y`) at `a = 0.95`, and breaks cleanly past `+0.20` at `a = 0.98` (`0.8076`, `+0.2744` above `mem1Y`). At `a = 0.99`, `HMM_Y` hits its wrap-around saturation wall (`0.7056`, unchanged from `a = 0.98`'s `0.7028`) while `HMM_XY` climbs to **`0.8577`** (`+0.1521` above `Y`-only!).

### D4: Dissecting `QC2-5` — zero-mean coarse split ($\tau_1^2 = 0$) & MCTS recommendation-rule ablation

| Algorithm (`100` seeds, fresh RNG) | `QC2-5` ($T = 128, n_{\text{shots}} = 16$) | High-noise scarce ($T = 64, n_{\text{shots}} = 4$) |
|---|---:|---:|
| `UCT (emp-mean, c = 0.5)` *(baseline in `continuation_trees_oct2026.md`)* | `0.13513 ± 0.01054` | `0.21240 ± 0.01354` |
| **`UCT (robust most-visited, c = 0.5)`** | **`0.02889 ± 0.00314`** | `0.09737 ± 0.00765` |
| `UCT (robust most-visited, c = 1.0)` | `0.04507 ± 0.00428` | **`0.08964 ± 0.00792`** |
| `CG-HSTS v2.0 (c = 1.0)` | `0.03732 ± 0.00389` | `0.09338 ± 0.00734` |
| `CG-HSTS v2.0 (c = 0.5)` | `0.07002 ± 0.00904` | `0.11606 ± 0.01084` |
| `CG-HSTS v2.0 (c = 0.3)` | `0.08275 ± 0.00913` | `0.14814 ± 0.01246` |

Exact tree Haar spectrum: `E[d_w^2]` = `0.000000` ($k=1$), `0.041453` ($k=2$), `0.004529` ($k=3$), `0.017604` ($k=4$), `0.002185` ($k=5$), `0.004756` ($k=6$), `0.000590` ($k=7$), `0.001212` ($k=8$). Equal half-tree means (`+0.3027` vs `+0.3033`) cause $\hat{\tau}_1^2 \to 0$ and starve root exploration when $c_{\text{ucb}}$ shrinks, while switching UCT from empirical-mean to robust most-visited recommendation cuts UCT regret by `4.68×`.

---

## 4. Reading & independent audit verification

- **Independent route (`indep_qc2.py`, `1.55 s`, zero shared code):**
  - `QC2-1`: Kronecker stabilizer-derived LNCY + Simpson collective dephasing + SVD entropy reproduces all 5 LNCY values (`1.977664`, `1.665514`, `1.225207`, `0.832438`, `1.047562`) to **all 6 printed digits**.
  - `QC2-2`: Pure statevector unraveling at $p_{\text{noise}} = 0$ reproduces `S(Q|R)` monotonicity and intermediate `dMBF = +0.2762` at `p_meas = 0.20` (confirming the `~0.20–0.28` range far below `0.60`).
  - `QC2-3`: `lstsq` + 40,000-sample direct MC test phasors reproduces `2X+2Y = +0.3069 > 4Y = +0.2287` at `(0.95, 128)` and `-0.0381 -> +0.0010` rescue vs `4Y = +0.0114` at `(0.45, 32)`.
  - `QC2-4`: Separate OU simulator + 61-grid HMM reproduces `HMM_Y = 0.9401 > HMM_XY = 0.9299` at $\sigma = 0.5$ and `HMM_XY = 0.7193 > HMM_Y = 0.6463` (`+0.0730`) at $\sigma = 1.5$.
  - `QC2-5`: Independent 200k-sample MC tree + 50 fresh seeds reproduces **both** `max[1*] = 0.69741 < 0.700` AND robust UCT beating CG-HSTS (`0.02931` vs `0.03090`, `94%` vs `86%`).
- **Caveat on numerics:** All results verify specific finite-dimensional models and ensembles ($L = 4$ brickwork, $T = 128$ tree search); they are not general proofs across arbitrary system sizes or noise spectra.

---

## 5. What this changes in earlier work

1. **Quantum Circuits track (`QC1` + Shadow Geometry v1.2):** Closes the Alignment Illusion (`QC1-3`/`D1`) cleanly with a complete hardware phase map (`QC2-1`/`D2`): 4-qubit Knill–Laflamme LNCY genuinely beats Passive DFS on $T_1$-limited or weakly correlated hardware ($\rho_{\text{corr}} < 0.748$ at $p_{\text{err}} = 0$; $p_{\text{err}}^* = 7.83 \times 10^{-4}$ on pure $T_1$), whereas Passive 3-qubit DFS wins on strongly correlated dephasing hardware ($\rho_{\text{corr}} > 0.748$) — and active 3-qubit blind-reset SACR loses everywhere.
2. **FSL White Paper §6.2 & MBF v2.2 §8 (Monitored Hybrid Circuits):** Replaces the phenomenological $P_C$ proxy with exact monitored quantum trajectories, proving that while total Holevo information $I(Q:SR) - I_{\text{forget}}(Q:S)$ is strictly positive (`+1.09` bits), conditional entanglement advantage $\Delta_{\text{MBF}} = I(Q:S \mid R) - I_{\text{forget}}(Q:S)$ has a **negative sparse-Release phase** where $I(Q:R)$ leakage lets Forgetting beat Monitoring until $p_{\text{meas}}$ enters the intermediate scrambling window (`QC2-2`/`D1`).
3. **FSL Continuation Trees (`continuation_trees_oct2026.md` CG-HSTS v2.0):** Directly stress-tested CG-HSTS v2.0 outside synthetic Cantor GPs on real quantum Bernoulli shot noise (`QC2-5`/`D4`), uncovering two critical methodological updates: (i) MCTS benchmarks **must** compare against textbook robust most-visited UCT (not just empirical-mean UCT, which suffers a `4.68×` winner's-curse penalty), and (ii) CG-HSTS v2.0 needs a **variance-aware / second-moment split estimator** (or minimum shell variance floor) for real landscapes where competing branches have equal mean ($\tau_1^2 = 0$) and unequal variance/peak height!
4. **Spectator control & online Microprediction (`QC1-4`/`QC1-5` → `MP2`/`AL`):** Establishes both spatial (`2X+2Y` beating the infinite-sample `4Y` oracle from 128 shots, `QC2-3`) and single-qubit temporal (`X, Y, X, Y` alternating EWMA reaching `98.7%` of exact HMM above $a_\times \approx 0.81$, `QC2-4`/`D3`) orthogonal shadow spectroscopy.

---

## 6. Next throws

1. **Batch AL / MP2 (now Rank 1):** Continuous mixed Gaussian monitoring ($\lambda \in (0, 1), \omega > 0$) + linear Kalman–Bucy feedback (testing the Gaussian separation principle, PFQM v7 Q10.12) fused with truly online streaming Microprediction crawlers (RLS/EWMA/online Cotton shrinkage) on drifting quantum trajectories.
2. **Variance-aware CG-HSTS v2.1 (optional Quantum Circuits / Search follow-up):** Fix `QC2-5`'s $\tau_1^2 = 0$ blind spot by adding a within-child variance / UCB floor when empirical means tie across unequal-variance branches, and re-benchmark against robust most-visited UCT.
3. **Larger-$L$ MIPT MBF scaling ($L = 6, 8$ statevector trajectories):** Test whether the sparse-Release negative-$\Delta_{\text{MBF}}$ region discovered in `QC2-2`/`D1` shrinks to zero as $L$ grows (since Haar scrambling exponentially suppresses single-qubit $I(Q:R)$ as $2^{-L}$!).
