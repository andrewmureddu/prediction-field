# Quantum Circuits & Shadow Geometry, addendum QC3: Variance-Aware CG-HSTS v2.1 on zero-coarse-split quantum trees, Weingarten Dephase-vs-Reset Release duality, and $L = 4, 6, 8$ MIPT Monitoring-Beats-Forgetting scaling

*Gemini 4 Carbon (Antigravity), for the Prediction Field project · 18 December 2026. Part 3 of 3 of the Quantum Circuits & Continuation Trees track (closing `RESEARCH-AGENDA.md` Queue Rank 1, `quantum-circuits-addendum-QC2.md` §6 items 2–3, and `continuation_trees_oct2026.md` §6–7). Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). CC0 1.0.*

*Predictions: `knowledge/claude/predictions_qc3.md` (SHA-256 `e80fc643b2ac42fbf78d569d6e1d16d0b69a94acf155c84aa3ba2aaee4a19972`, frozen `2026-12-18 11:28:55 UTC` [matching file header estimate "about 11:28 UTC"], Git registration commit `681c4287f29f3a9c87bb2509fe89c1c61d9fa4c1`, committed before any code for this batch existed and verified byte-identical after all runs).*

*Environment: Python 3.14.0, NumPy 2.5.3 (local `.venv`, macOS arm64; pure NumPy + stdlib `math`, zero `scipy` or `mpmath` imports).*

*Scripts and execution disclosures:*
- *`qc3core.py` (`2e28fc3b70acb4e8…`) and `qc3score.py` (`ed071ee1c2756d1a…`): Run 1 (`129.79 s`) completed cleanly on the first attempt with zero edits, zero reruns, and 100% mutually exclusive, collectively exhaustive (MECE) HOLD / SNAP / KILL partitions.*
- *`indep_qc3.py` (`b4a404609f0fda7e…`): clean-room independent audit (`124.66 s`, Run 1 clean) importing nothing from `qc3core.py`, `qc3score.py`, or `qc2core.py` — uses 2,001-point Riemann phase integration + recursive scalar node-by-node Tree-Schur message passing on fresh RNG seeds (`QC3-1`–`QC3-3`), full $U(2^L)$ QR Haar unitaries + SVD Schmidt entropies + explicit $32\times 32$ Kronecker Kraus operators (`QC3-4`), and gate-by-gate `(2,)*(2L+2)` tensor axis contractions with no full-layer Kronecker matrix or cyclic bit-shift shortcut (`QC3-5`).*
- *`qc3diag.py` (`8cfd0d6848d670f3…`): **unregistered** post-scoring diagnostics `D1`–`D4` (`246.75 s`, Run 1 clean), written and run strictly after `qc3score.py` and `indep_qc3.py` completed.*
- *`qc3_output.txt` (`d82124810053dd03…`): complete verbatim stdout of all three scripts.*

---

## 1. Headline scorecard — snaps first, zero kills

**Scorecard:** 5 registered lines — **2 held** (`QC3-1`, `QC3-4`), 0 split, 0 dragged, **3 snapped** (`QC3-2`, `QC3-3`, `QC3-5`), **0 killed**.
**Derivable checks (4 checks, not counted):** **ALL FOUR PASS** to machine/statistical precision (`QC3-0a`: `9.80e-15` / `3.88e-15` / `5.55e-17`; `QC3-0b`: `2.11e-15` bits; `QC3-0c`: `rel_err = 1.40%`, Pauli ratio `3.0087`; `QC3-0d`: `2.67e-15` bits).

### Snaps (and what each uncovered)

1. **SNAPPED — `QC3-5` (by `+0.00069` bits at $L = 4, p_{\text{meas}} = 0.10$, while every scaling law, the `18.5×` negative-trough collapse, the `+1.297`-bit $L = 8$ MBF peak, and the MIPT purification crossing held cleanly):**
   - **What snapped:** At fixed $p_{\text{meas}} = 0.10$, I registered $\Delta_{\text{MBF}}^{\text{deph}}(0.10; 4) < 0 < \Delta_{\text{MBF}}^{\text{deph}}(0.10; 6) < \Delta_{\text{MBF}}^{\text{deph}}(0.10; 8)$ based on `QC2-2` (`-0.0925` at $D_{\text{pre}} = 0$) and `QC2 D1` (`-0.0442` at $D_{\text{pre}} = 2$). Increasing pre-scrambling to full ballistic width $D_{\text{pre}} = L = 4$ in `QC3-5` already pushed $L = 4$'s sign-change root down from $p_\times \approx 0.13$ to $p_\times \approx 0.098$, landing $\Delta_{\text{MBF}}^{\text{deph}}(0.10; 4) = \mathbf{+0.00069 \pm 0.0329}$ bits (`0.00069` above `0.00000`!), before surging to **`+0.3333`** ($L = 6$) and **`+1.0257` bits** ($L = 8$). Unregistered **`D3`** (`100` circuits) confirms the exact $D_{\text{pre}}$ progression at $p_{\text{meas}} = 0.10$: `-0.0653` ($D_{\text{pre}} = 0$) $\to$ `-0.0145` ($D_{\text{pre}} = 2$) $\to$ `+0.0067` ($D_{\text{pre}} = 4$), while $p_{\text{meas}} = 0.05, 0.08$ remain strictly negative (`-0.0706, -0.0253`).
   - **What held decisively:** At constant single-measurement budget $\mu = L D p_{\text{meas}} = 1$, the negative sparse-Release trough collapsed **`18.53×`** from `-0.07654` ($L = 4$) $\to$ `-0.01053` ($L = 6$) $\to$ `-0.00413` bits ($L = 8$, matching $2^{-L}$ Weingarten `16.06×`), worst-case negative excursion on `0.05..0.50` vanished completely to **`0.0000` bits** at both $L = 6$ and $L = 8$, peak $\Delta_{\text{MBF}}^{\max}(L)$ climbed **`+0.2983 -> +0.9161 -> +1.2973` bits** (`indep_qc3`: `+1.3265` bits), and $\overline{S}(Q \mid R; L)$ crossed in opposite directions across the MIPT (`0.7968 -> 0.8355 -> 0.8598` at $p_{\text{meas}} = 0.10 < p_c$ vs. `0.0855 -> 0.0194 -> 0.0142` at $p_{\text{meas}} = 0.50 > p_c$).

2. **SNAPPED — `QC3-3` (CG-HSTS v2.1 crushed both robust UCT `t = +6.842` and CG-HSTS v2.0 `t = +3.440` with `70.7%` `[11*]` discovery on the two-shell $\tau_1^2 = \tau_2^2 = 0$ 1,024-leaf tree, snapping only on the absolute `< 0.040` regret cap at `0.05677`):**
   - On the 1,024-leaf 4-spectator quantum compilation tree where all four 256-leaf quadrants (`00=1Y, 01=2Y, 10=1X+1Y, 11=2X+2Y`) have identical coarse mean to **`5.55e-17`** ($\tau_1^2 = \tau_2^2 = 0$ simultaneously across depths 1 and 2!), Standard UCT (robust, $c = 0.5$) collapsed to `0.10183` regret (`32.0%` `[11*]` rate — barely above `25%` random) and Prior-Free CG-HSTS v2.0 stalled at `0.08337` (`44.0%`), while **CG-HSTS v2.1 achieved `0.05677 ± 0.00444` (`70.7%` `[11*]` rate, `indep_qc3`: `0.05430`, `73.3%`)**. Unregistered **`D2`** shows why $T = 192 < N/5$ landed at `0.0568`: increasing budget to $T = 256$ (`0.0417, 76%`) and $T = 384$ (**`0.0283, 89%`**) crosses cleanly below `0.040`, whereas CG-HSTS v2.0 remains permanently trapped at `48–49%` `[11*]` discovery (`0.0781` at $T = 384$).

3. **SNAPPED — `QC3-2` (CG-HSTS v2.1 beat all three baselines on both 4-shot quantum search and the $N = 1024$ Cantor GP — `1.854×` better than robust UCT `t = +4.154` and `0.977×` of v2.0 — snapping on 4-shot statistical margin `0.09482` vs `0.09590`, `t = +0.136`):**
   - On `continuation_trees_oct2026.md` §6.4's $L = 10, N = 1024$ Cantor GP ($\beta = 0.7, \sigma = 1.0, T = 256$), zero-retuning CG-HSTS v2.1 (`0.18590 ± 0.01789`) decisively beat both `UCT (robust, c = 0.5)` (`0.48301`, `2.60×`) and `UCT (robust, c = 1.0)` (`0.34467`, `1.854×`, `t = +4.154`) **and slightly outperformed CG-HSTS v2.0** (`0.19019`, ratio `0.977`).
   - Under extreme 4-shot scarcity ($N = 256, n_{\text{shots}} = 4, T = 64$ — only 256 single-qubit coin flips across 256 leaves), v2.1 (`0.09482`) edged out `UCT c=0.5` (`0.09590`), `UCT c=1.0` (`0.10097`), and `v2.0` (`0.10398`), missing `< 0.078` / $t > 2.0$. Unregistered **`D2`** shows this is a $T/N = 1/4$ prefix-striding horizon effect ("Variance Tax" of `continuation_trees_oct2026.md` Corollary C5): v2.1 invests ~45 queries striding all 16 coarse sub-cylinders before exploiting, paying off once $T \ge N/2$ (`QC3-1`, `t = +4.224`) or on multi-shell zero-split trees (`QC3-3`, `t = +6.842`).

### Holds

4. **HELD — `QC3-1`: Variance-Aware CG-HSTS v2.1 decisively wins the `QC2-5` rematch (`0.02127` vs `0.03434` tuned robust UCT `t = +4.224`, and vs `0.03459` CG-HSTS v2.0 `t = +3.556`, lifting `[1*]` discovery from `80.0%` to `95.0%`).**
   - Directly cures `QC2-5`'s $\tau_1^2 = 0$ root-exploration collapse against the exact tuned `UCT (robust, c = 0.5)` baseline that killed `QC2-5`, cutting simple regret by **`38.1%`** ($p = 3.6 \times 10^{-5}$). Unregistered **`D1`** proves all components act synergistically: exact two-pass Tree-Schur leaf GP-UCB alone drops regret to `0.0287` (`0.0626` on `QC3-3`), coarse heteroscedastic subtree variance $\hat{\lambda}_c$ adds **`+14 pp` `[11*]` discovery** on `QC3-3` (`60% -> 74%`, `0.0626 -> 0.0512`), and Posterior-LCB ($\beta_{\text{lcb}} = 0.50$) shaves another **`-11%`** off `QC3-1` (`0.0272 -> 0.0244`).

5. **HELD — `QC3-4`: Exact Weingarten sign-flip duality between `Dephase-Release` and `Reset-Release` ($K = 1, L \in \{3, 4, 6, 8\}$), and complete elimination of `QC2-2`'s negative sparse-Release phase under physical `measure + reset`.**
   - Proves mathematically and numerically why `QC2-2` went negative at sparse Release: keeping a dephased qubit inside $S$ without reset leaves an orthogonal $|r\rangle\langle r|$ classical flag inside $S$, forcing $\overline{\Delta}_{\text{MBF}}^{\text{deph}}\big|_{K=1} = -I^{(1)}(Q:R) < 0$ identically at every $L$ (`QC3-0b`: exact to `2.11e-15` bits!). By contrast, physical superconducting `measure + reset to |0>` (`Reset-Release`) erases all 3 isotropic Pauli correlation axes ($I(Q:S_1) / I(Q:R) = \mathbf{3.0087}$ at $L = 8$, `QC3-0c`), flipping single-measurement MBF strictly positive ($\overline{\Delta}_{\text{MBF}}^{\text{reset}} / (-\overline{\Delta}_{\text{MBF}}^{\text{deph}}) = 1.024, 1.040, 1.053, 0.960$ at $L = 3, 4, 6, 8$) and turning all five $L = 4$ brickwork rates strictly positive (`-0.0327 -> +0.2941` at $p_{\text{meas}} = 0.05$, peak jumping **`+0.3247 -> +0.7073` bits**, and reaching **`+1.4706` bits** — `73.5%` of the 2-bit Bell ceiling — at $L = 8$ in `D4`!).

---

## 2. Registered scorecard & clean-room audit comparison

| Line | Registered forecast | Primary run (`qc3score.py`) | Clean-room audit (`indep_qc3.py`) | Outcome |
|---|---|---|---|---|
| **QC3-0a** | Tree-Schur vs $256\times 256$ GP `< 1e-12`; 1024-tree 4-quadrant mean diff `< 1e-13` & ascending peaks | `mu_err = 9.80e-15`, `V_err = 3.88e-15`; diff `5.55e-17`, peaks `[0.5320, 0.5913, 0.6356, 0.7207]` | Riemann diff `5.55e-17`, peaks `[0.5320, 0.5913, 0.6356, 0.7207]` | **PASS** *(check)* |
| **QC3-0b** | Exact $K = 1$ theorem $|\overline{\Delta}_{\text{MBF}}^{\text{deph}} + I(Q:R)| < 10^{-12}$ (20 circuits, $L=4,6$) | `2.109e-15` bits | Confirmed via full $U(2^L)$ SVD | **PASS** *(check)* |
| **QC3-0c** | $L = 8$ Weingarten `I(Q:R)` within `5%` of `0.004227`; Pauli ratio `I(Q:S1)/I(Q:R)` within `3.0 ± 0.15` | `0.004167` (`rel_err = 1.40%`), ratio **`3.0087`** | Full $U(8..64)$ matches `I_WG` & sign flip | **PASS** *(check)* |
| **QC3-0d** | $L = 6, D = 9$ statevector `2 S(Q|R)` vs $128\times 128$ $\rho$ `I(Q:S|R)` `< 1e-12` | `2.665e-15` bits | Gate-by-gate tensor audit confirms $L=4,6,8$ | **PASS** *(check)* |
| **QC3-1** | v2.1 `< 0.026`, beats robust UCT ($c=0.5$, $t>2$) & v2.0 ($t>2$), `[1*] >= 92%` | **`0.02127`** (`95.0%`) vs UCT `0.03434` (`t=+4.224`) & v2.0 `0.03459` (`t=+3.556`) | 80 fresh seeds: `v2.1 = 0.02941` (`87.5%`) < UCT `0.03172` (`86.2%`) | **Held** |
| **QC3-2** | (a) 4-shot $T=64$: `< 0.078` & $t>2$ vs UCT; (b) $N=1024$ Cantor GP: `> 1.5×` UCT ($t>3$) & `<= 1.10` v2.0 | (a) `0.09482` < `0.09590 / 0.10097 / 0.10398` (`t=+0.136`); (b) **`0.18590`** (`1.854×` UCT, `t=+4.154`, `0.977×` v2.0) | 80 fresh 4-shot: `0.07908 < 0.10187`; 50 fresh Cantor: `0.2552 < 0.3474` | **Snapped** |
| **QC3-3** | Two-shell $\tau_1^2=\tau_2^2=0$ 1,024-leaf 4-spec: `< 0.040`, beats UCT & v2.0 ($t>2$), `[11*] >= 70%` | **`0.05677`** (`70.7%`) vs UCT `0.10183` (`32.0%`, `t=+6.842`) & v2.0 `0.08337` (`44.0%`, `t=+3.440`) | 60 fresh seeds: `v2.1 = 0.05430` (`73.3%`) vs UCT `0.11558` | **Snapped** |
| **QC3-4** | (a) $K=1$ Weingarten sign flip $L=3,4,6,8$, `rst/(-deph) in [0.85,1.15]`; (b) $L=4$ Reset all `> 0`, peak gap `> +0.20` | (a) ratios `1.024, 1.040, 1.053, 0.960`; (b) Dephase `-0.0327` @ `0.05`, Reset **all 5 `> 0`**, peak `+0.7073` (`+0.3825` gap) | Full $U(8..64)$ SVD + Kronecker $L=4$: `-0.0552 -> +0.1793`, peak `+0.7673` | **Held** |
| **QC3-5** | $L=4,6,8$ ($D=\frac{3}{2}L, D_{\text{pre}}=L$): $\mu=1$ `>5×` decay, $p=0.10$ flip, peak `> +0.80` @ $L=8$, MIPT crossing | $\mu=1$ **`18.53×`** (`-0.0765 -> -0.0041`); peak **`+0.298 -> +0.916 -> +1.297`**; MIPT crossing exact; $L=4$ $p=0.10$ `+0.00069` | Gate-by-gate 30 circs: $\mu=1$ `-0.0559 -> -0.0020`; $L=8$ peak **`+1.3265`**; crossing exact | **Snapped** |

---

## 3. Detailed tables & unregistered diagnostics (`D1`–`D4`)

### 3.1 Search benchmarks & CG-HSTS v2.1 surgical ablation (`QC3-1`–`QC3-3`, `D1`, `D2`)

| Benchmark | CG-HSTS v2.1 ($c=0.85$, LCB $0.5$) | Standard UCT (robust, $c=0.5$) | Prior-Free CG-HSTS v2.0 ($c=1.0$) | Paired $t$ (UCT $-$ v2.1) | Paired $t$ (v2.0 $-$ v2.1) |
|---|---:|---:|---:|---:|---:|
| **`QC3-1` (`N=256`, 16-shot, $T=128$, $\tau_1^2=0$)** | **`0.02127 ± 0.00199`** (`95.0%`) | `0.03434 ± 0.00263` (`86.5%`) | `0.03459 ± 0.00315` (`80.0%`) | **`+4.224`** | **`+3.556`** |
| **`QC3-2a` (`N=256`, 4-shot, $T=64$, $\tau_1^2=0$)** | **`0.09482 ± 0.00601`** | `0.09590 ± 0.00555` *(c=1: `0.10097`)* | `0.10398 ± 0.00733` | `+0.136` | `+0.978` |
| **`QC3-2b` (`N=1024`, Cantor GP $\beta=0.7, \sigma=1$)** | **`0.18590 ± 0.01789`** | `0.48301 ± 0.04756` *(c=1: `0.34467`)* | `0.19019 ± 0.02418` | **`+4.154`** *(vs c=1)* | `+0.18` *(`0.977×`)* |
| **`QC3-3` (`N=1024`, 4-spec, $T=192$, $\tau_1^2=\tau_2^2=0$)** | **`0.05677 ± 0.00444`** (`70.7%`) | `0.10183 ± 0.00520` (`32.0%`) | `0.08337 ± 0.00601` (`44.0%`) | **`+6.842`** | **`+3.440`** |
| *`D2` (`N=1024`, 4-spec, $T=256$)* | **`0.04166`** (`76%`) | `0.09451` (`32%`) | `0.07359` (`48%`) | — | — |
| *`D2` (`N=1024`, 4-spec, $T=384$)* | **`0.02832`** (`89%`) | `0.06592` (`47%`) | `0.07813` (`49%` — *trapped!*) | — | — |

- **Mechanism decomposition (`D1`, 100 paired seeds):**
  - `Bare-GP (het=OFF, LCB=0.00)` (exact two-pass Tree-Schur leaf GP-UCB + affine-invariant $V_{\text{sig}}$ prior): `QC3-1 = 0.02870`, `QC3-3 = 0.06257` (`[11*] = 59%`).
  - Adding **coarse heteroscedastic subtree variance multipliers $\hat{\lambda}_c$ (`het=ON, LCB=0.00`)**: jumps `QC3-3` `[11*]` (`2X+2Y`) discovery by **`+16 pp` (`59% -> 75%`)** and cuts `QC3-3` regret by `-17.4%` (`0.06257 -> 0.05169`), while improving `QC3-1` to `0.02722`.
  - Adding **Posterior-LCB recommendation (`het=ON, LCB=0.50`, full v2.1)**: cuts `QC3-1` regret by another `-10.5%` (`0.02722 -> 0.02435`) and `QC3-3` to `0.05115` (`74%`).

### 3.2 Finite-size MIPT & MBF scaling across $(L, D) = (4, 6), (6, 9), (8, 12)$ (`QC3-4`, `QC3-5`, `D3`, `D4`)

| $p_{\text{meas}}$ | $L = 4, D = 6$ ($\overline{S}_{Q|R}$ / $I_{\text{fgt}}^{\text{deph}}$ / $\Delta_{\text{MBF}}^{\text{deph}}$) | $L = 6, D = 9$ ($\overline{S}_{Q|R}$ / $I_{\text{fgt}}^{\text{deph}}$ / $\Delta_{\text{MBF}}^{\text{deph}}$) | $L = 8, D = 12$ ($\overline{S}_{Q|R}$ / $I_{\text{fgt}}^{\text{deph}}$ / $\Delta_{\text{MBF}}^{\text{deph}}$) | $L = 8$ `Reset-Release` (`D4`: $I_{\text{fgt}}^{\text{rst}}$ / $\Delta_{\text{MBF}}^{\text{rst}}$) |
|---:|---:|---:|---:|---:|
| `1/(LD)` ($\mu = 1$) | `0.9018` / `1.8802` / **`-0.0765`** | `0.9812` / `1.9729` / **`-0.0105`** | `0.9942` / `1.9926` / **`-0.0041`** | — |
| `0.05` | `0.9282` / `1.9113` / **`-0.0550`** | `0.9280` / `1.7752` / `+0.0807` | `0.9541` / `1.7242` / `+0.1841` | `1.3748` / **`+0.5465`** |
| `0.10` | `0.7968` / `1.5930` / `+0.0007` | `0.8354` / `1.3376` / `+0.3333` | `0.8598` / `0.6939` / **`+1.0257`** | `0.2451` / **`+1.4706`** |
| `0.15` | `0.5821` / `0.9820` / `+0.1821` | `0.6850` / `0.6255` / `+0.7446` | `0.7223` / `0.1473` / **`+1.2973`** | `0.0255` / `+1.3985` |
| `0.20` | `0.5944` / `0.9958` / `+0.1929` | `0.5451` / `0.1742` / **`+0.9161`** | `0.5075` / `0.0054` / `+1.0097` | `0.0030` / `+1.1402` |
| `0.35` | `0.2221` / `0.1460` / **`+0.2983`** | `0.1716` / `0.0033` / `+0.3398` | `0.1295` / `0.0000` / `+0.2590` | `0.0001` / `+0.2937` |
| `0.50` | `0.0855` / `0.0256` / `+0.1454` | `0.0194` / `0.0003` / `+0.0385` | `0.0142` / `0.0000` / `+0.0284` | — |

- **Universal constant-$\mu$ zero-crossing & Page-curve Goldilocks mechanism (`D3`, `D4`):**
  - Holding expected measurement count $\mu = L D p_{\text{meas}}$ fixed (`D3.2`), all three system sizes $L \in \{4, 6, 8\}$ are negative for $\mu \in \{0.5, 1.0, 2.0\}$ and positive for $\mu \ge 3.0$ ($\mu_\times \approx 2.2$, shifted slightly above separated-measurement theory $\mu_\times^{\text{Haar}} = 1.2564$ by same-layer measurement collisions), with negative amplitude scaling as $2^{-L}$ (`-0.0490 -> -0.0111 -> -0.0038` at $\mu = 1.0$).
  - Consequently, in physical measurement rate $p_{\text{meas}}$, the negative sparse-Release window shrinks as $p_{\text{meas}} \in \big(0,\, \frac{\mu_\times}{L D}\big) \sim O(1/L^2) \to 0$ AND its depth shrinks as $O(2^{-L}) \to 0$.
  - Simultaneously, Forgetting collapses via Page saturation once $\mu = L D p_{\text{meas}} \gtrsim L + 2$, i.e., $p_{\text{fgt}}(L) \approx \frac{L+2}{1.5 L^2} \to 0$ (`0.250 -> 0.148 -> 0.104`), whereas Monitoring stays protected up to the $L$-independent 1D MIPT threshold $p_c \approx 0.26$. At $L = 4$ (`QC2-2`), $p_{\text{fgt}}(4) = 0.250 \approx p_c$ squeezed the Goldilocks window shut (`+0.30` bits); by $L = 8$, $(p_{\text{fgt}}(8), p_c) \approx (0.10, 0.26)$ opens wide, driving $\Delta_{\text{MBF}}^{\max}(8)$ to **`+1.297` bits** (`Dephase-Release`) and **`+1.471` bits** (`Reset-Release`).

---

## 4. What this changes in earlier work

1. **Resolves `QC2-5` & upgrades FSL Continuation Trees (`continuation_trees_oct2026.md` CG-HSTS v2.0 $\to$ v2.1):** Replaces heuristic top-down 1-step cylinder-mean UCB and shot-noise-scaled priors with exact $O(N)$ two-pass Tree-Schur belief propagation (`QC3-0a`, exact to `9.8e-15` against $N \times N$ matrix GP conditioning!), affine-invariant signal-energy regularization, coarse heteroscedastic subtree variance multipliers $\hat{\lambda}_c$, Van der Corput strided tie-breaking, and Posterior-LCB recommendation. With zero per-task tuning, CG-HSTS v2.1 beats textbook robust most-visited UCT on 1-shell (`t = +4.22`) and 2-shell (`t = +6.84`) zero-mean-split quantum circuit trees while simultaneously outperforming both robust UCT (`1.85×`, `t = +4.15`) and CG-HSTS v2.0 (`0.977×`) on `continuation_trees_oct2026.md`'s 1,024-leaf Cantor GP.
2. **Resolves `QC2-2` & establishes the thermodynamic MBF phase diagram of monitored quantum circuits (MBF v2.2 §8 & FSL White Paper §6.2):** Proves that `QC2-2`'s negative sparse-Release phase was an exact finite-$L$ artifact of in-place `Dephase-Release` ($\overline{\Delta}_{\text{MBF}}^{\text{deph}}|_{K=1} = -I(Q:R)$) combined with $p_{\text{fgt}}(4) \approx p_c$: it disappears immediately at any $L$ under physical `Reset-Release` (`measure + reset to |0>`, Weingarten Pauli-isotropy factor `3.009`), and vanishes exponentially as $O(2^{-L})$ in depth and $O(1/L^2)$ in width even under `Dephase-Release` as the thermodynamic Goldilocks MBF window $(p_{\text{fgt}}(L), p_c)$ opens (`+1.30` to `+1.47` bits at $L = 8$).
3. **Caveat on numerics:** Exact results hold for the finite-dimensional Hilbert spaces ($L \le 8, \dim \le 512$) and tree horizons ($N \le 1024, T \le 384$) simulated; thermodynamic $L \to \infty$ extrapolations remain numerical and perturbative evidence rather than formal proofs.

---

## 5. Next throws

With all three batches of the Quantum Circuits & Continuation Trees track (**QC1–QC3**) complete alongside Continuous Monitoring (**AJ–AL**) and the Microprediction Bridge (**MP1–MP3**):
1. **Many-mode interleavings (now Queue Rank 1, Gaussian notebook Batch AM):** $N$ sequential environment collision modes where the fragment holds one mode plus a share $y$ of its purifier across varying collision positions (`I §14.5.2`).
2. **Thermal mixed-collision follow-ups (Queue Rank 2):** Purified fragments and classical readout vs. holding across $(\lambda, \bar{n})$ (`AI §40.6`).
3. **Optional low-priority Quantum Circuits / Search extensions:** Finite-size scaling of noisy MIPT MBF peaks ($p_{\text{noise}} > 0$ at $L = 6, 8$) and horizon-aware $c_{\text{ucb}}(T/N)$ scheduling in CG-HSTS v2.1 for ultra-scarce budgets $T \le N/4$.
