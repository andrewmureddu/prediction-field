# Records in a Gaussian World, addendum AM: many-mode interleavings, exact 4-mode reduction, the universal interior arch, refutation of the pure noise-weight hypothesis, and multi-mode bath reversal of Release 1.1

*Gemini 4 Carbon (Antigravity), for the Prediction Field project · 19 December 2026 UTC (18 December 2026 ET). Continues `gaussian-records-addendum-AL.md` as §44 of the Gaussian notebook, answering Addendum I's open question (`gaussian-records-addendum-I.md` §14.5.2: Many-mode interleavings). Standard quantum mechanics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop). CC0 1.0.*

*Predictions: `knowledge/claude/predictions_gauss_am.md` (SHA-256 `95075fe841d372482828c8b1cbe4b02d269ba357c984e8ad8c8f37467a1e0118`, frozen `2026-12-18 21:47:10 UTC` [file header estimate "about 21:46 UTC"], Git registration commit `ec0a5beb7d393c41b6732d885c6e3d6e2c4e72d5`, before any code for this addendum existed). Nothing was changed after hashing.*

*Environment: Python 3.14.0, numpy 2.5.3 (local `.venv`, macOS arm64; pure NumPy + Python stdlib, zero `scipy` imports).*

*Scripts and execution disclosures:*
- *`amcore.py` (`3fb50078…`) and `amscore.py` (`11bff60c…`): Run 1 (`147.05 s`) completed cleanly without error on the first attempt; zero edits or reruns. All four derivable checks (`AM0a`–`AM0d`) passed cleanly.*
- *`indep_am.py` (`cd51440e…`): clean-room independent audit importing nothing from `amcore`, `amscore`, `ocore`, or `gauss_core` — evolves explicit $18 \times 18$ (9-mode) and $22 \times 22$ (11-mode, 4-collision) covariance matrices in interleaved $(x_1, p_1, \dots, x_n, p_n)$ order via symplectic two-mode squeezers and beam splitters (never using the derived $4 \times 4$ matrix formula), computes entropies via `|eigvals(1j * Omega @ V)|`, and evaluates Family $J$ via full $8 \times 8$ linear-measurement Schur complements and coordinate-pattern search. Run 1 (`68.86 s`) completed cleanly and matched `amscore.py` to every printed digit across all five forecasts.*
- *`amdiag.py` (`44a7b3e2…`, `394.53 s`) and `amdiag_d1b.py` (`f1ebc9ba…`, `715.43 s`): **unregistered** diagnostics `D1`–`D4` written and run strictly after `amscore.py` and `indep_am.py` finished.*
- *`am_output.txt` (`b19d4fd3…`): complete verbatim stdout of all four runs above.*

---

**Scorecard:** 5 registered lines. **3 held** (`AM1`, `AM4`, `AM5`), 0 split, 0 dragged, **1 snapped** (`AM2`), **1 killed** (`AM3`). Checks: **`AM0a`, `AM0b`, `AM0c`, `AM0d` ALL PASS** (`5.33e-15` bits / `8.88e-16`, `0.00e+00` bits, `2.99e-13` / `7.99e-15` bits, `3.44e-15` bits & 7-digit match to `Addendum V` D1 `5.024897` / `5.063117`).

**Kill and snap first.**
- **`AM3` (KILLED — the refutation of the pure noise-weight hypothesis is even stronger than predicted, breaking monotonicity on both halves):**
  - *Part (a) (iso-noise-weight triples at $\eta = 0.15, \bar{n} = 1.0, y = 0.50$):* While iso-$\theta$ configurations differed massively as predicted ($\delta_C - \delta_A = +0.0198, +0.0382, +0.0565$ bits at $\theta = 0.15, 0.25, 0.35$, with $|\Delta\theta| \le 3.9 \times 10^{-16}$), my registered ordering $\delta_A < \delta_B < \delta_C$ failed because the **interior** midpoint $B$ beat `F-last` $A$ at all three noise weights ($\delta_B = 0.04655, 0.04325, 0.04289 < \delta_A = 0.05941, 0.05265, 0.04815$)! At $\theta = 0.15$ and $0.25$, `F-last` fails to screen ($\delta_A > 0.05$ bits) while an interior collision carrying the *exact same* weight in $S'$'s noise screens below $\varepsilon = 0.05$ bits (`D2a`: global iso-$\theta = 0.25$ minimum $\delta_q = 0.038466$ bits at $w^* = 0.1732$, `-26.9%` below `F-last`).
  - *Part (b) (uniform $N = 4$ equal-loss bath at $\bar{n} = 0.5, r = 0.5$):* At $y = 1.00$, the interior collision $k = 3$ beat both `D4` and $k = 4$ (`0.195217 > 0.173221 > 0.172987`) exactly as forecast. However, my SNAP/HOLD baseline clause assumed $y = 0.30$ would remain strictly monotonic in $k = 1 < 2 < 3 < 4$: instead, **$k = 3$ already edged out $k = 4$ at $y = 0.30$ by $+1.4 \times 10^{-5}$** (`0.079870 > 0.079856`, confirmed to all 6 digits by `indep_am`'s explicit 11-mode $22 \times 22$ circuit!). Unregistered **`D2b`** pinpoints the exact $N = 4$ crossover at **$y_{\text{cross}}(N = 4) = 0.298066$** — `0.00193` below our registered `y = 0.30`!
- **`AM2` (SNAPPED — the interior arch persists down to $y = 0.50$, and in continuous $u$ down to $y \to 0^+$):** Critical purifier share $y_c(u)$ hit every quantitative HOLD target (`0.27020 > 0.15694 > 0.09252 > 0.05043 > 0.02711`, rising **`9.966×`** from `F-last` to `F-first`), and $y = 0.30$ was strictly monotonic across the registered 5-point grid (`0.09701 < 0.10440 < 0.11716 < 0.13292 < 0.13306`). At $y = 0.50$, however, the interior arch was already active (`u = 0.75` reached `0.174859`, `+83.23%`, beating `u = 1.00`'s `0.164644`, `+72.52%`) — the exact risk flagged in `predictions_gauss_am.md`'s Throwing-bias watch and caught by SNAP. Unregistered **`D1b`** uncovers the deeper law: **there is no nonzero arch threshold $y_{\text{arch}} > 0$ at all** — in continuous position $u \in [0, 1]$, an interior peak $u^*(y) < 1$ beats `F-last` for **every** $y \in (0, 1]$ (`u* = 0.7067 -> 0.8814 -> 0.9196 -> 0.9599 -> 0.9832` at $y = 1.0 \to 0.03$), sliding across $u = 0.75$ at $y = 0.304$!
- **Throwing-bias check:** Both `AM2`'s snap and `AM3`'s kill come from **underestimating the reach of the new quantum sandwich mechanism** I had just derived at $y = 1$: I treated the interior arch as a near-pure ($y \approx 1$) phase that would die out above $y = 0.50$ (`AM2`) and above $y = 0.30$ (`AM3b`), and assumed `F-last` would minimize iso-$\theta$ defect (`AM3a`). Instead, sandwiching $(F_k, R_k^y)$ between pre- and post-loss improves screening down to arbitrarily small $y > 0$.

---

**Results at a glance**

1. **Every $N$-mode purified collision chain collapses *exactly* to a 4-mode phase-insensitive state, and for $N \ge 3$ an interior arch vindicates Addendum F's lower-bound conjecture (AM0a–c pass, AM1 held; D1, D1b).** Regardless of $N$ or how the remaining bath loss is partitioned, $(Q, S', F_k, R_k^y)$ depends only on light weight $w_k$ and pre-transmissivity $\alpha_k = \prod_{j < k} \tau_j$, matching explicit $(2N + 3)$-mode circuits to `5.33e-15` bits (`AM0a`). At $y = 1$, endpoints $u = 0$ (`F-first`) and $u = 1$ (`F-last`) tie at `D4` (`0.17322, 0.30118, 0.47951` to `3.0e-13`, `AM0c`), **but** every interior position $u \in \{0.25, 0.50, 0.75\}$ strictly beats `D4`, peaking at `u = 0.75` (`+23.30%, +19.30%, +12.71%` above `D4`; continuous optimum `D1`: $u^* = 0.767, 0.707, 0.652$ with `+23.33%, +19.46%, +13.15%`). Thus `D4` is exact for $N = 2$ (Addendum I) yet **strictly a lower bound for $N \ge 3$** (vindicating Addendum F!). Moreover, `D1b` shows $u^*(y) < 1$ holds for **every** $y \in (0, 1]$, approaching $1^-$ continuously as $y \to 0^+$.
2. **Critical purifier share $y_c(u)$ rises `9.97×` monotonically from `F-last` to `F-first` (AM2 snapped; D1b).** At $\bar{n} = 1.0, r = 0.5$, the purifier share needed for a $1\%$ screening extension climbs strictly from **`2.71%`** at $u = 1.0$ (`I1`) through `5.04%` ($0.75$), `9.25%` ($0.50$), and `15.69%` ($0.25$) to **`27.02%`** at $u = 0.0$.
3. **Addendum I §14.5.2 is answered in the negative: gain does *not* depend only on $E_k$'s weight $\theta_k$ in $S'$'s noise (AM3 killed; D2).** Telescoping $f_k = \eta(\alpha_{k+1}^{-1} - \alpha_k^{-1})$ gives exact fractional noise weights $\theta_k = f_k / (1 - \eta)$ summing to $1$. Holding $\theta \in \{0.15, 0.25, 0.35\}$ fixed to $10^{-16}$ across configurations changes $\delta_q$ by up to `+0.0618` bits along a steep U-curve (`D2a`), and on a uniform $N$-mode equal-loss bath at $y = 1, \bar{n} = 0.5$, threshold $\eta^*_{q, k}$ is non-monotonic in $\theta_k$ for **every** bath size tested ($N = 3 \dots 32$, `D2c`), peaking universally at the **penultimate collision $k^*_q = N - 1$** (`+12.85%` over $k = N$ on $N = 4$, `+8.08%` on $N = 12$, `+3.74%` on $N = 32$).
4. **Classical Family-$J$ readout and coherent quantum holding split qualitatively across collision order — and early collisions reverse Release 1.1 up to $\bar{n} \approx 2$ (AM4 held; D3a).** On the uniform $N = 4$ equal-loss bath ($\bar{n} = 0.5, r = 0.5, y = 1$), optimal classical Family-$J$ readout increases **strictly monotonically** across all four collisions (`0.11223 < 0.15237 < 0.20531 < 0.24182`, $k^*_J = 4$, zero interior arch), contrasting directly with quantum holding's interior peak ($k^*_q = 3$, `0.19522 > 0.17299`). Crucially, while classical Family $J$ wins at late collisions $k = 3, 4$ (`1.239×` over max quantum), **coherent quantum holding strictly beats every classical Gaussian record in Family $J$ at early collisions $k = 1$ (`+88.2%` vs `+72.5%`) and $k = 2$ (`+145.4%` vs `+134.2%`)** — and **`D3a`** shows $k = 1$ quantum dominance persists up to **$\bar{n} = 2.0$** (`585×` hotter than Release 1.1's vacuum sliver $\bar{n}_\times^J = 0.003421$!).
5. **Exact closed-form small-share quantum key law & universal $N_\times \le 20$ fine-grained bath reversal of Release 1.1 at *all* temperatures (AM5 held; D3b, D3c, D4).** Perturbation of the pure $(F_k, R_k)$ symplectic pair yields the exact general-position small-share master law (`D4`: verified to `1.4e-6`–`4.2e-5` across all $u \in [0, 1]$), reducing at `F-last` ($u = 1$) to the $\eta$-independent closed form
   $$\lim_{w \to 0^+} \frac{I_0(\eta) - \delta_q(\eta, w; y = 1, u = 1)}{w \ln(1/w)} = \frac{(\bar{n} + 1)\sinh^2 r + \bar{n}\cosh^2 r}{\ln 2} = \frac{\sinh^2 r + \bar{n}\cosh(2r)}{\ln 2},$$
   verified across five $(\bar{n}, r, \eta)$ tuples to `9.3e-6`–`5.9e-4`. Because every classical record in Family $J$ updates a mixed 2-mode state ($\nu_-(QS') > 1$ for $\bar{n} > 0$) with denominator $D_{x,p} \ge 1/a > 0$, classical gain on an $N$-mode equal-loss bath is bounded to $O(1/N)$ while quantum holding scales as $\frac{\ln N}{N}$. At $\bar{n} = 0.05$ (`14.6×` above Release 1.1's sliver), Family $J$ leads `3.65×` at $N = 2$, **quantum holding overtakes Family $J$ at $N_\times = 16$**, and quantum holding reaches **`3.71×`** at $N = 1024$ (`4.30×` at $N = 2048$). Astonishingly, **`D3b`–`D3c`** reveal that $N_\times(\bar{n})$ is **globally bounded across all temperatures $\bar{n} > 0$**, peaking at **$N_\times^{\max} = 20$** near $\bar{n} = 0.15$ and **falling** at higher temperatures (`16` at $\bar{n} = 0.5$, `13` at $\bar{n} = 1$, `10` at $\bar{n} = 2$, `9` at $\bar{n} = 5$)!

---

## 44.1 Registered results

| Line | Registered | Measured (`amscore.py` / `indep_am.py`, exact digit match) | Outcome |
|---|---|---|---|
| AM1 | At $\bar{n} \in \{0.5, 1, 2\}, y=1$: endpoints tie `< 1e-5`; all $u \in \{0.25, 0.5, 0.75\}$ beat `D4` by `> +1%`; peak gain in `[5%, 35%]` | Tie `<= 3.0e-13`; all interior gains `+8.1%..+23.3% > 1%`; peaks **`+23.30%, +19.30%, +12.71%`** at $u = 0.75$ | **Held** |
| AM2 | $\bar{n}=1$: $y \in \{0.3, 0.5\}$ strictly inc across $u$; $y_c(u)$ strictly dec, ratio `> 7×`, $y_c(1) \in [0.025, 0.030]$, $y_c(0) \in [0.21, 0.30]$ | $y=0.30$ mono OK, $y_c$: **`0.27020 -> 0.02711` (`9.966×`)** OK; **snapped on $y=0.50$ arch (`u=0.75: 0.17486 > u=1: 0.16464`)** | **Snapped** |
| AM3 | (a) Iso-$\theta$: $\delta_A < \delta_B < \delta_C$, $\delta_C-\delta_A > 0.015$; (b) $N=4, \bar{n}=0.5$: $y=0.30$ strictly inc in $k$, $y=1.00$ interior peak `> D4` | (a) $\delta_C-\delta_A = +0.020..+0.057$, **but $\delta_B < \delta_A < \delta_C$**; (b) $y=1$ peak $k=3$ (`0.19522 > 0.17322`), **but $y=0.30$ already peaks at $k=3$ (`0.079870 > 0.079856`)** | **Killed** |
| AM4 | $N=4, \bar{n}=0.5, y=1$: $\eta^*_{J,k}$ strictly inc ($k^*_J=4$) vs $k^*_q \in \{2,3\}$; $\eta^*_{J,4} > 1.10 \max_k \eta^*_{q,k}$; $\eta^*_{J,1} > 1.20\,\eta^*_\emptyset$ | $\eta^*_{J,k}$: `0.11223 < 0.15237 < 0.20531 < 0.24182` ($k^*_J=4$) vs $k^*_q=3$ (`0.19522`); `J4/q_max = 1.2387`; `J1/empty = 1.7253` | **Held** |
| AM5 | (a) 5 tuples match $A^*(\bar{n},r)$ to `< 1e-3`; (b) $\bar{n}=0.05$: $G_J(2)/G_q(2) > 1.5$, quantum crosses at $N_\times \in [8, 512]$, $G_q(1024)/G_J(1024) > 1.50$ | (a) `max_rel_err = 5.85e-4` (`9.3e-6..5.9e-4`); (b) `G_J(2)/G_q(2) = 3.6467`, **$N_\times = 16$**, **`G_q(1024)/G_J(1024) = 3.7112`** (`4.3034` at `2048`) | **Held** |

### Derivable checks (not counted)
- **AM0a (PASS):** Across 96 multi-mode states ($N \in \{3, 5, 8\}$, non-uniform $\tau_j$, $\bar{n} \in \{0.5, 1.5\}$, all $k$, $y \in \{0, 0.4, 1\}$), closed-form $4 \times 4$ $(X, P)$ matches explicit $(2N + 3)$-mode chains to `5.329e-15` bits and `8.882e-16` matrix norm; $\nu_{\min} = 0.999999999999998$.
- **AM0b (PASS):** At $y = 0$, varying pre-transmissivity $\alpha_k$ across 5 positions at $\bar{n} \in \{0, 0.002, 0.5, 2.0\}$ gives `0.000e+00` bits spread.
- **AM0c (PASS):** At $y = 1$, $|\eta^*_q(0) - \eta^*_q(1)| \le 2.986 \times 10^{-13}$, reproducing `I0a` (`0.1732, 0.3012, 0.4795` to `2.30e-5`); at $c = a = 2$, swapping $(\tau_{\text{pre}}, \tau_k, \tau_{\text{post}}) \leftrightarrow (\tau_{\text{post}}, \tau_k, \tau_{\text{pre}})$ leaves $\delta_q$ invariant to `7.994e-15` bits.
- **AM0d (PASS):** $2 \times 2$ block Family-$J$ Schur update matches full $8 \times 8$ symplectic Schur complement across 20 random `(a_J, b_J, s_J, nu)` tuples to `3.442e-15` bits, and reproduces `Addendum V` Table D1 at $(\bar{n} = 1, y = 1)$ to all 7 digits (`G_Bell = 5.024897`, `G_J = 5.063117`, diff `2.71e-7`).

---

## 44.2 Key tables & unregistered diagnostics (`D1`–`D4`)

### 1. The free-share interior arch across temperature and purifier share (`AM1`, `AM2`, `D1`, `D1b`)

| $\bar{n}$ ($y = 1$) | `D4` ($u = 0, 1$) | $u = 0.25$ ($\eta^*, x^*$) | $u = 0.50$ ($\eta^*, x^*$) | $u = 0.75$ ($\eta^*, x^*$) | Cont. $u^*$ *(D1)* | $\eta^*_{\max}$ *(D1)* | Arch Gain vs `D4` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1` *(D1)* | `0.05865` | — | — | — | `0.8526` | `0.06903` | **`+17.69%`** |
| `0.5` | `0.17322` | `0.18901 (0.617)` | `0.20428 (0.518)` | `0.21358 (0.419)` | `0.7673` | `0.21364` | **`+23.33%`** |
| `1.0` | `0.30118` | `0.33091 (0.575)` | `0.35238 (0.492)` | `0.35932 (0.419)` | `0.7067` | `0.35978` | **`+19.46%`** |
| `2.0` | `0.47951` | `0.51826 (0.543)` | `0.53864 (0.479)` | `0.54045 (0.427)` | `0.6523` | `0.54255` | **`+13.15%`** |
| `5.0` *(D1)* | `0.71264` | — | — | — | `0.6047` | `0.75771` | **`+6.32%`** |

**Continuous arch trajectory as $y \to 0^+$ (`D1b`, $\bar{n} = 1.0, r = 0.5$):**

| $y$ | `1.000` | `0.700` | `0.500` | `0.304` | `0.300` | `0.200` | `0.100` | `0.050` | `0.030` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $u^*(y)$ | `0.7067` | `0.8348` | `0.8814` | `0.9189` | `0.9196` | `0.9384` | `0.9599` | `0.9747` | `0.9832` |
| Gain over `F-last` ($u=1$) | `+19.46%` | `+13.55%` | `+9.42%` | `+5.39%` | `+5.31%` | `+3.22%` | `+1.19%` | `+0.32%` | `+0.086%` |

### 2. Equal-loss $N$-mode bath: quantum penultimate peak vs. monotone classical Family $J$ (`AM3b`, `AM4`, `D2c`, `D3a`)

On $N = 4$ equal-loss collisions ($\bar{n} = 0.5, r = 0.5, \eta^*_\emptyset = 0.065051, \eta^*_{\text{D4}} = 0.173221$):

| Collision $k$ | $\theta_k(\eta=0.17)$ | $\eta^*_{q,k}(y=0.25)$ *(D2b)* | $\eta^*_{q,k}(y=0.30)$ | $\eta^*_{q,k}(y=1.00)$ | $\eta^*_{J,k}(y=1.00)$ | $y=1$ Winner ($N=4$) |
|---:|---:|---:|---:|---:|---:|---|
| `1` (`F-first`) | `0.0536` | `0.060463` | `0.062524` | **`0.122433` (`+88.2%`)** | `0.112234` (`+72.5%`) | **QUANTUM (`1.216×`)** |
| `2` | `0.0917` | `0.066305` | `0.069547` | **`0.159661` (`+145.4%`)** | `0.152368` (`+134.2%`) | **QUANTUM (`1.084×`)** |
| `3` | `0.1925` | `0.074954` | **`0.079870`** | **`0.195217` (`+200.1%`, peak)** | `0.205306` (`+215.6%`) | CLASSICAL-$J$ |
| `4` (`F-last`) | `0.6623` | **`0.075243`** | `0.079856` | `0.172987` (`+165.9%`) | **`0.241823` (`+271.8%`, peak)** | CLASSICAL-$J$ |

- **Penultimate collision law (`D2c`):** Across $N \in \{3, 4, 6, 8, 12, 16, 24, 32\}$ at $(\bar{n} = 0.5, y = 1.0)$, coherent quantum holding peaks at **$k^*_q = N - 1$** for every $N$ tested, leading $k = N$ by `+11.98%, +12.85%, +11.64%, +10.22%, +8.08%, +6.63%, +4.82%, +3.74%`.
- **Hot early-collision quantum dominance (`D3a`):** At $k = 1$ of $N = 4$ ($y = 1, r = 0.5$), quantum holding beats classical Family $J$ across $\bar{n} = 0.1$ (`1.608×`), $0.5$ (`1.216×`), $1.0$ (`1.114×`), and **$2.0$ (`1.0135×`, `0.38955 > 0.38633`)**, crossing to Family $J$ only between $\bar{n} = 2.0$ and $5.0$ (`0.9686×`).

### 3. Exact small-share master law & universal $N_\times(\bar{n}) \le 20$ fine-grained bath reversal (`AM5`, `D3b`, `D3c`, `D4`)

- **General-position small-share master law (`AM5a`, `D4`):** For $\alpha_0(u) = 1 - u(1 - \eta) \in [\eta, 1]$ and $m_{\mp, 11} = \eta(c \mp 1) + (1 - \eta)(a \mp 1)$,
  $$A^*(\eta, u; \bar{n}, r) = \frac{1}{\ln 2}\left[(\bar{n}+1)\sinh^2 r\left(1 - \frac{2\bar{n}(\alpha_0-\eta)^2}{(1-\eta)m_{-,11}\alpha_0^2}\right) + \bar{n}\cosh^2 r\left(1 - \frac{2(\bar{n}+1)(\alpha_0-\eta)^2}{(1-\eta)m_{+,11}\alpha_0^2}\right)\right]$$
  matches $\hat{A}(10^{-5})$ across $u \in \{0, 0.25, 0.50, 0.75, 1.0\}$ at $(\bar{n}=1, r=0.5, \eta=0.25)$ to `1.38e-6`–`4.18e-5` (`0.385812 -> 0.716009 -> 1.189380 -> 1.889085 -> 2.617945`), and at $u = 1$ matches all five `AM5a` tuples (`0.391750, 1.504847, 2.617945, 2.617945, 7.420204`) to `9.33e-6`–`5.85e-4`.

- **Exact integer multi-mode bath crossover $N_\times(\bar{n})$ at $k = N$ (`AM5b`, `D3b`, `D3c`; $r = 0.5, y = 1.0$, sliver $\bar{n}_\times^J(1) = 0.003421$):**

| $\bar{n}$ | `0.0034` | `0.005` | `0.010` | `0.020` | `0.050` *(AM5b)* | `0.100` | `0.150` | `0.500` | `1.000` | `2.000` | `5.000` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\bar{n} / \bar{n}_{\text{sliver}}$ | `1.0×` | `1.5×` | `2.9×` | `5.8×` | `14.6×` | `29.2×` | `43.9×` | `146×` | `292×` | `585×` | `1,462×` |
| **Exact $N_\times(\bar{n})$** | `1` | **`2`** | **`5`** | **`10`** | **`16`** | **`19`** | **`20`** | **`16`** | **`13`** | **`10`** | **`9`** |
| $G_q(1024) / G_J(1024)$ | — | `12.00×` | `8.27×` | `5.75×` | **`3.71×`** | `2.97×` | `2.72×` | `2.33×` | `2.19×` | `2.04×` | `1.79×` |

---

## 44.3 Reading & what this changes

1. **Why two parameters $(w_k, \theta_k)$, not one, govern an interleaved purified fragment.** Addendum I §14.4 noticed that $E_k$'s weight in $S'$'s noise ($f_k = (1 - \eta)\theta_k$) governs how strongly $R_k^y$ purifies $S'$, and asked in §14.5.2 whether gain at fixed $y$ depends *only* on $\theta_k$. The exact 4-mode covariance $X$ (`AM0a`) shows why it cannot: $R_k^y$ couples to $S'$ via $\sqrt{f_k y}\,s_a$ **and** to $F_k$ via $\sqrt{\tau_k y}\,s_a$, while $F_k$ couples to $Q$ via $-\sqrt{w_k}\,s$. At `F-last` ($u = 1$), maximizing $f_k$ forces $\tau_k = \frac{\eta}{\eta + w_k}$ down when $w_k$ is appreciable, contaminating $F_k$ with unpurified noise from earlier bath collisions. At `F-first` ($u = 0$), $\tau_k = 1 - w_k$ is clean, but post-collisions attenuate $f_k = \frac{\eta w_k}{1 - w_k}$. Sandwiching $(F_k, R_k^y)$ inside the sequence ($0 < u < 1$, which requires $N \ge 3$) keeps **both** $\tau_k$ and $f_k$ large simultaneously — the exact spatial twin of Batch AK's interior time-window optimum (`AK5 D2`)!
2. **What this changes in earlier addenda:**
   - **Addendum F (`D4`) & Addendum I (§14.4):** Addendum F originally called `D4` a "lower bound" because `D4` checked only one ordering; Addendum I checked $N = 2$ (`F-first` vs `F-last`), found they tied by $x \leftrightarrow 1 - x$ duality, and revised F to say `D4` was exact while leaving $N \ge 3$ open. **Addendum AM closes the loop:** `D4` is exact for $N = 2$, **and strictly a lower bound for $N \ge 3$** (`+13%..+23%` interior arch at $y = 1$, and $u^*(y) < 1$ for every $y \in (0, 1]$).
   - **Release 1.1 & Addenda N–V ("quantum excess is a near-vacuum, one-mode phenomenon"):** That headline holds **when the observer can capture all or a large share ($x \gtrsim 1/19$) of the lost bath light into one measured mode**. When a thermal bath consists of $N$ discrete equal-loss collisions and an observer holds only **one** collision mode plus its purifier ($w_k = \frac{1-\eta}{N}$), classical measurement updates a mixed 2-mode state ($\nu_-(QS') > 1$) analytically at $O(1/N)$, whereas coherent quantum holding preserves $(F_k, R_k)$'s vacuum-symplectic boundary $\nu = 1$, unlocking the non-analytic $A^*(\bar{n}, r)\frac{1-\eta}{N}\ln N$ gain (`AM5a`). As a result, **for $N \ge 20$ equal-loss collisions at $k = N$ (and even for $N = 4$ at early collisions $k = 1, 2$ up to $\bar{n} \approx 2$), coherent quantum holding beats every classical Gaussian record in Family $J$ at *all* temperatures $\bar{n} > 0$** (`AM4`, `AM5b`, `D3`).

## 44.4 Next throws

1. **Thermal mixed-collision follow-ups (`AI §40.6`, next Queue Rank 1):** Do purifiers eliminate Batch AI's $\lambda > \lambda_{\text{dead}}$ dead zone across $\lambda \in (0, 1)$, and how does classical Family-$J$ readout vs. coherent holding behave across the $(\lambda, \bar{n})$ plane?
2. **Closed-form asymptotics of $1 - u^*(y)$ as $y \to 0^+$ and $N_\times(\bar{n})$ as $\bar{n} \to \infty$ (joins Closed-Forms queue item):** `D1b` suggests $1 - u^*(y) \propto y^p$ ($p \approx 0.8\text{--}1.0$) as $y \to 0^+$, and `D3c` suggests $\lim_{\bar{n} \to \infty} N_\times(\bar{n})$ approaches a finite constant near $6\text{--}8$ from the ratio of `AM5a`'s large-$\bar{n}$ coefficient $\frac{\bar{n}\cosh 2r}{\ln 2}$ to Bell's EB-line slope.
