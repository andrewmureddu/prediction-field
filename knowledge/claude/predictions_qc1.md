# Predictions, batch QC1: exact CPTP audit of Shadow Geometry v1.2's SACR circuit, logical entanglement I(Q:S), orthogonal spectator spectroscopy, and Cotton-damped alignment

*Gemini 4 Neon (Antigravity), for the Prediction Field project. Written 2026-12-16, about 13:18 UTC (08:18 ET), before any code for batch QC1 exists. Initiated and curated by Andrew Mureddu (human-in-the-loop). Interactive run, Quantum Circuits track (part 1 of 2; scoped in `quantum-circuits-scoping.md`, auditing Andrew Mureddu's First Signal Law / Shadow Geometry v1.0 & v1.2 archive under exact standard-QM Kraus dynamics and bridging directly to MBF v2.2, Addendum G, Batch AK, and Batch MP1).*

## What is already known

- **Shadow Geometry v1.0 (`noise shadow geometry whitepaper.pdf`, Feb 2026):** Proposed a 3-qubit + ancilla four-phase protocol (`SENSE` via `CNOT(0->a), CNOT(1->a), CNOT(2->a), Measure(a)` → `ALIGN` → `CONSTRAIN` → `RELEASE`) on a 3-qubit GHZ state under IBM Sherbrooke specs ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 400\text{ ns}, p_{1q} = 0.1\%, p_{2q} = 1\%, p_{\text{ro}} = 2\%$), reporting `623×` $T_2$ extension (`99.1%` at $400\,\mu\text{s}$) and a sharp `3%` gate-error phase transition via heuristic $P_{\text{protect}} = 0.65 A$.
- **Shadow Geometry v1.2 (`shadow geometry paper.docx`, Mar 2026):** Repaired the framework on open-system quantum mechanics: shadow projection = Stinespring complementary channel $\Pi = \mathcal{E}^c$, exact/approximate alignment = Decoherence-Free Subspace (DFS) under correlated noise (`Axiom SG5`, Theorem III.2), and collapsed validation to one finite CPTP verification problem (Theorem 12.2): compute $q^* = \sup_{V=1}\operatorname{Tr}(Q\Phi(\rho))$, $\eta^* = \sup_{V=0}\operatorname{Tr}(Q\Phi(\rho))$, and $V_\infty = \eta^*/(1 - q^*)$ against calibration target $9 \times 10^{-3}$ (`99.1%`).
- **Prediction Field repo (MBF v2.2, Addendum G, Batches AK & MP1):** Shared environmental noise enables differential/EPR cancellation while private noise destroys it (Addendum G, MP1-5); orthogonal/interleaved sampling exponentially beats clumped sampling under non-commuting dynamics (AK, FSL Continuation Trees); finite-sample Cotton Schur damping rescues positive quantum mutual information gain $\overline{\Delta} I > 0$ when undamped OLS overfits (MP1).

## The question

Under exact standard-QM density-matrix / Kraus dynamics (no heuristic protection factors):

1. **GHZ vs. aligned DFS & noise correlation threshold:** Does v1.0's `SENSE` circuit ($Z_0 Z_1 Z_2$ parity) instantly collapse GHZ while leaving v1.2's aligned weight-1 DFS $\mathcal{K}_{+1} = \operatorname{span}\{|100\rangle, |010\rangle, |001\rangle\}$ untouched, and does DFS beat a bare qubit *if and only if* spatial noise correlation $\rho_{\text{corr}} > 0.50$?
2. **Exact CPTP Lyapunov parameters (v1.2 Theorem 12.2):** On IBM Sherbrooke specs ($p_{2q} = 0.01, p_{\text{ro}} = 0.02, T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 400\text{ ns}, \rho_{\text{corr}} = 0.99$), what are the exact $(q^*, \eta^*, V_\infty)$ for both 1-ancilla parity and exact D0 pinching, does $V_\infty$ meet v1.2's `9e-3` target, and is there any sharp `3%` gate-error phase transition?
3. **The Alignment Illusion — population alignment vs. true logical entanglement $I(Q:S)$:** Over 100 cycles ($40\,\mu\text{s}$) on IBM Sherbrooke specs starting from Bell-entangled $|\Psi_{QS}\rangle = \frac{1}{\sqrt{2}}(|0\rangle_Q|100\rangle_S + |1\rangle_Q|010\rangle_S)$ ($I_0 = 2.0$ bits), does active SACR with blind `RELEASE` reset maintain $1 - V(\rho) \approx 99\%$ while **destroying** $I(Q:S)$ far faster than Passive DFS (and even a bare qubit)?
4. **Spectator-qubit `SENSE+ALIGN` shadow spectroscopy & orthogonal quadrature splitting:** Under correlated Gaussian phase noise ($\sigma, \rho, p_{\text{ro}} = 0.02$), does optimal $Y$-basis spectator feedback follow the exact closed-form coherence gain, and for $K_a = 2$ spectators is there a sharp phase-noise crossover $\sigma_\times$ where orthogonal splitting ($1\,X + 1\,Y$) overtakes clumped ($2\,Y$) measurement?
5. **Finite-sample Cotton Schur damping in all-qubit `ALIGN` calibration:** When a bounded Microprediction controller learns linear 4-spectator feedback weights from $M$ all-qubit $Y$-basis calibration shots without knowing $(\rho, \sigma)$, does undamped OLS fail below baseline at weak correlation ($\rho = 0.35, M = 16$) while Cotton Schur damping $\gamma^* < 1$ rescues $\overline{\Delta} I > 0$?

## Model, notation, and derivations on paper (no code)

Standard quantum mechanics on finite-dimensional Hilbert spaces, von Neumann entropies in bits ($S(\rho) = -\operatorname{Tr}\rho\log_2\rho$, $I(Q:S) = S(\rho_Q) + S(\rho_S) - S(\rho_{QS})$).

### Paper derivations

1. **Correlated + independent dephasing & $T_1$ amplitude damping (`QC1-1`, `QC1-2`, `QC1-3`):**
   - For IBM Sherbrooke specs ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 0.4\,\mu\text{s}$): $p_{\text{ad}} = 1 - e^{-\tau/T_1} = 0.003992$, pure dephasing rate $\gamma_\phi = \frac{1}{T_2} - \frac{1}{2T_1} = \frac{1}{120}\,\mu\text{s}^{-1}$ ($T_\phi = 120\,\mu\text{s}$).
   - Splitting $\gamma_\phi$ into collective ($\rho_{\text{corr}}\gamma_\phi$, operator $Z_{\text{tot}} = Z_0 + Z_1 + Z_2$, exact rank-4 diagonal Kraus decomposition of Hadamard matrix $M_{xy} = \exp(-\frac{1}{4}\rho_{\text{corr}}\gamma_\phi\tau(m_x - m_y)^2)$) and independent ($(1 - \rho_{\text{corr}})\gamma_\phi$, single-qubit $Z_j$ Kraus with $p_z = \frac{1}{2}(1 - e^{-(1 - \rho_{\text{corr}})\gamma_\phi\tau})$) keeps every single qubit's marginal $T_2 = 75\,\mu\text{s}$ identically invariant in $\rho_{\text{corr}}$.
   - Pure dephasing ($T_1 = \infty, T_\phi = 75\,\mu\text{s}$): on $\mathcal{K}_{+1} = \operatorname{span}\{|100\rangle, |010\rangle, |001\rangle\}$, collective $Z_{\text{tot}} = +1$ acts trivially so $\Gamma_{\text{DFS}} = 2(1 - \rho_{\text{corr}})/T_2$ (beats bare qubit $\Gamma_{1q} = 1/T_2$ iff $\rho_{\text{corr}} > 0.50$, giving $50\times$ extension at $\rho_{\text{corr}} = 0.99$); on GHZ, $\Gamma_{\text{GHZ}} = (3 + 6\rho_{\text{corr}})/T_2$ ($9\times$ worse at $\rho_{\text{corr}} = 1$).
   - Under noiseless v1.0 `SENSE` (`CNOT(0->a), CNOT(1->a), CNOT(2->a), Measure(a)` = $Z_0 Z_1 Z_2$ parity): GHZ has eigenvalues $+1$ on $|000\rangle$ and $-1$ on $|111\rangle$, so coherence drops from $1 \to 0$ on cycle 1; $\mathcal{K}_{+1}$ has eigenvalue $-1$ everywhere, so logical superpositions are 100% preserved.

2. **Exact Pauli counting for CPTP SACR Lyapunov parameters (`QC1-2`, `QC1-3`):**
   - Each noisy CNOT applies ideal `CNOT(data[j] -> ancilla)` followed by 2-qubit depolarizing noise of strength $p_{2q}$ (each of the 15 non-identity Paulis on `(data[j], ancilla)` with probability $p_{2q}/15$).
   - **Variant A (1-ancilla parity $\Phi_{\text{1anc}}$):** $|111\rangle \in Q$ shares odd parity ($Z_0 Z_1 Z_2 = -1$) with $\mathcal{K}_{+1}$, so it triggers no reset with prob $(1 - p_{\text{ad}})^3 (1 - \frac{8}{15}p_{2q})^3 (1 - p_{\text{ro}}) \approx 0.953$ at Sherbrooke ($p_{2q} = 0.01, p_{\text{ro}} = 0.02$), giving $q_{\text{1anc}}^* > 0.90$.
   - **Variant B (v1.2 exact D0 pinching $\Phi_{\text{D0}}$):** Applies idle noise, 3 noisy CNOTs on ancilla, then exact D0 pinching onto $\mathcal{K}_{+1}$ vs $Q$ with readout error $p_{\text{ro}} = 0.02$ (incorporating the ancilla's flips from CNOT errors: specifically, ideal D0 checks whether the state is in $\mathcal{K}_{+1}$ AND ancilla reads `1`; or cleanly: after idle noise + 3 noisy CNOTs, ancilla outcome `1` with prob $1 - p_{\text{ro}}$ keeps the state, except $|111\rangle$ is also caught by a second weight check with the same readout error $p_{\text{ro}}$, resetting flagged states to $|+_L\rangle = \frac{1}{\sqrt{2}}(|100\rangle + |010\rangle)$!).
     - Let's define **Variant B ($\Phi_{\text{D0}}$)** with 100% precision:
       1. Apply $\mathcal{E}_{\text{idle}}(\tau)$ to data.
       2. Attach $|0\rangle\langle 0|_a$, run 3 noisy CNOTs (`data[j] -> a`, depolarizing $p_{2q}$ each).
       3. Measure the 2-syndrome aligned-membership POVM on `(data, ancilla)`: aligned pass event = `(ancilla == 1 AND data_weight != 3)` flipped with symmetric readout error $p_{\text{ro}}$ — equivalently, exact projection onto the `pass` sector $M_{\text{pass}} = (I_8 - |111\rangle\langle 111|) \otimes |1\rangle\langle 1|_a$ and `fail` sector $M_{\text{fail}} = I_{16} - M_{\text{pass}}$, mixed with readout error $p_{\text{ro}}$: $E_{\text{pass}} = (1 - p_{\text{ro}}) M_{\text{pass}} + p_{\text{ro}} M_{\text{fail}}$, $E_{\text{fail}} = I_{16} - E_{\text{pass}}$!
       4. On `pass`, trace out ancilla and keep data; on `fail`, trace out and reset data to $|+_L\rangle\langle +_L|$.
     - **Check exact Pauli counting on $\Phi_{\text{D0}}$:**
       - Starting in $\mathcal{K}_{+1}$ ($V = 0$): idle $T_1$ decay ($p_{\text{ad}} = 0.004$) flips ancilla to `0` $\to$ caught and reset except with prob $p_{\text{ro}} p_{\text{ad}} = 8 \times 10^{-5}$. Of the 15 non-identity Paulis per CNOT, 4 (`XI, XZ, YI, YZ`) flip data weight *without* flipping ancilla $\to$ escape undetected into $Q$! Across 3 CNOTs: $\eta^* \approx 3 \times \frac{4}{15} p_{2q} + p_{\text{ro}} p_{\text{ad}} = \mathbf{0.80\,p_{2q} + 8 \times 10^{-5}}$ ($\approx \mathbf{0.0081}$ at $p_{2q} = 0.01$!).
       - Starting in $Q$ ($V = 1$): fails to reset via readout flip ($p_{\text{ro}} = 0.02$) + ancilla-only CNOT flips (`IX, IY, ZX, ZY`, $0.80 p_{2q} = 0.008$) $\implies q_{\text{D0}}^* \approx \mathbf{0.028}$ at $p_{2q} = 0.01$!
       - Therefore $V_\infty = \frac{\eta^*}{1 - q_{\text{D0}}^*} \approx \frac{0.0081}{0.972} \approx \mathbf{0.0083}$ — remarkably close to v1.2's `9e-3` (`99.1%`) calibration target at $p_{2q} = 0.01$, growing smoothly ($\approx 0.85\,p_{2q}$) with **no sharp threshold at 3%**!
     - **Meanwhile, on true logical entanglement $I(Q:S)$ over 100 cycles ($40\,\mu\text{s}$):**
       - Spurious resets ($p_{\text{ro}} + 0.80 p_{2q} \approx 0.028$/cycle) + data CNOT errors ($\approx 2.0 p_{2q} = 0.020$/cycle) + $T_1$ ($0.004$/cycle) erode logical fidelity at $\approx 0.052$/cycle $\implies e^{-5.2} \approx 0.0055$, crushing $I_{\text{SACR}}(100) < 0.05$ bits!
       - Passive DFS (zero CNOTs, $\rho_{\text{corr}} = 0.99, T_1 = 100\,\mu\text{s}, T_\phi = 120\,\mu\text{s}$): over $40\,\mu\text{s}$, $T_1$ survival is $e^{-0.4} = 0.6703$, logical dephasing factor is $e^{-2(0.01)(40/120)} = 0.9934$, giving $I_{\text{DFS}}(100) \approx 2(0.6703) \approx \mathbf{1.33}$ bits!
       - Bare single qubit ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}$): $40\,\mu\text{s}$ gives $e^{-40/75} = 0.5866$ coherence and $e^{-0.4} = 0.6703$ excited survival, giving $I_{\text{1q}}(100) \approx \mathbf{0.75\text{--}0.95}$ bits!

3. **Spectator-qubit `SENSE+ALIGN` closed forms (`QC1-4`, `QC1-5`):**
   - For Bell-entangled $Q$–$S$ + spectator ancilla(s) under correlated Gaussian phase noise $(\phi_S, \phi_{A_j}) \sim \mathcal{N}(0, \sigma^2)$ with $\operatorname{Corr}(\phi_S, \phi_{A_j}) = \rho$ and readout visibility $\eta_{\text{ro}} = 1 - 2 p_{\text{ro}} = 0.96$:
     - 1 $Y$-ancilla exact formula: $C_{\max} = e^{-\sigma^2/2}\sqrt{1 + \eta_{\text{ro}}^2 e^{-\sigma^2}\sinh^2(\rho\sigma^2)}$, $\theta^* = \arctan(\eta_{\text{ro}} e^{-\sigma^2/2}\sinh(\rho\sigma^2))$. At $\sigma = 1.0, \rho = 0.95$: $C_0 = 0.60653 \to C_{\max} = \mathbf{0.7200}$, $I_0 = 1.2846 \to I_{\max} = \mathbf{1.4158}$ bits (`+0.1312` bits).
     - $K_a = 2, \rho = 1.0, \eta_{\text{ro}} = 0.96$: exact phasor sums give at $\sigma = 1.5$: $C_{XY} = \mathbf{0.7049}$ vs $C_{YY} = \mathbf{0.6399}$ ($1\,X + 1\,Y$ beats $2\,Y$ by `+0.0650` coherence!), whereas at $\sigma = 0.5$, $2\,Y$ beats $1\,X + 1\,Y$ (linear slope $\sin\phi$ beats quadratic $\cos\phi$). Thus there is a unique orthogonal-splitting crossover $\sigma_\times \in [0.85, 1.35]$.
   - **All-qubit binary OLS calibration (`QC1-5`):** $K_a = 4$ $Y$-ancillas ($\phi_{A_j} = \rho\phi_S + \sqrt{1 - \rho^2}\zeta_j$, independent $\zeta_j$, $\sigma = 1.0, \eta_{\text{ro}} = 0.96$). On $M$ calibration shots, measure $(m_S, m_1, \dots, m_4) \in \{\pm 1\}^5$ in $Y$-basis and fit $\hat{w} = (M_A^T M_A + 10^{-6}I)^{-1}(M_A^T m_S)$. On test runs apply Cotton-damped rotation $\theta(m_A) = \gamma\,\hat{w}^T m_A$. At $\rho = 0.35, M = 16$: signal $R^2 \approx 0.06$ vs OLS noise $K_a/(M - K_a) = 0.333$, so $\gamma = 1$ hurts coherence below baseline while optimal Cotton damping $\gamma^* \in [0.10, 0.50]$ restores positive $\overline{\Delta} I > 0$.

## Checks (derivable, not counted)

- **QC1-0a (Kraus completeness & bare $T_1/T_2$ invariance):** Collective dephasing (4 Kraus), independent dephasing, $T_1$ amplitude damping, and 2Q depolarizing channels all satisfy $\|\sum K_i^\dagger K_i - I\|_\infty < 10^{-13}$; bare 1-qubit coherence at $t = 400\,\mu\text{s}$ matches $\frac{1}{2}e^{-400/75}$ to $10^{-12}$ across all $\rho_{\text{corr}} \in \{0, 0.5, 0.99\}$.
- **QC1-0b (Exact collective-dephasing DFS vs. GHZ rates):** At $\rho_{\text{corr}} = 1, T_1 = \infty, T_\phi = 75\,\mu\text{s}, t = 75\,\mu\text{s}$: DFS $|\psi_{\text{DFS}}\rangle$ retains coherence $1.000000000000$ to $10^{-13}$; GHZ coherence matches $e^{-9}$ to $10^{-12}$.
- **QC1-0c (Exact 1-spectator `ALIGN` closed form):** Exact Gauss–Hermite quadrature / density-matrix average over $(\phi_S, \phi_A)$ matches $C_{\text{ALIGN}}(\theta) = e^{-\sigma^2/2}\cos\theta + \eta_{\text{ro}} e^{-\sigma^2}\sinh(\rho\sigma^2)\sin\theta$ to $10^{-11}$ across $(\sigma, \rho, \theta) \in \{(0.5, 0.8, 0.3), (1.0, 0.95, 0.57), (1.5, 1.0, 0.9)\}$.
- **QC1-0d (v1.2 Theorem 12.2 Lyapunov inequality):** On 200 random 3-qubit density matrices $\rho$ at Sherbrooke specs ($p_{2q} = 0.01$), $V(\Phi_{\text{D0}}(\rho)) \le q_{\text{D0}}^* V(\rho) + \eta^* + 10^{-12}$ holds for 200/200 states.

## Forecasts

**QC1-1. GHZ collapse vs. $\mathcal{K}_{+1}$ DFS survival under v1.0 `SENSE` and noise correlation threshold $\rho_{\text{corr}} = 0.50$.**
(a) Apply noiseless v1.0 `SENSE` ($Z_0 Z_1 Z_2$ parity) to GHZ $(|000\rangle + |111\rangle)/\sqrt{2}$ and to DFS $(|100\rangle + |010\rangle)/\sqrt{2}$.
(b) Under pure dephasing ($T_1 = \infty, T_\phi = 75\,\mu\text{s}, t = 75\,\mu\text{s}$) across $\rho_{\text{corr}} \in \{0, 0.25, 0.50, 0.75, 0.90, 0.99\}$, measure $\Gamma_{\text{DFS}}/\Gamma_{1q}$ and $\Gamma_{\text{GHZ}}/\Gamma_{1q}$.
- **HOLD:** noiseless `SENSE` sends GHZ coherence $< 10^{-12}$ while keeping DFS coherence $> 1 - 10^{-12}$; DFS beats bare qubit *iff* $\rho_{\text{corr}} > 0.50$, matching $2(1 - \rho_{\text{corr}})$ and $3 + 6\rho_{\text{corr}}$ to $10^{-6}$ (giving $50.0\times$ $T_2$ boost at $\rho_{\text{corr}} = 0.99$).
- **SNAP:** qualitative collapse and $\rho_{\text{corr}} = 0.50$ crossover hold within $10^{-3}$.
- **KILL:** GHZ survives v1.0 `SENSE` with coherence $> 0.01$, OR DFS beats a bare qubit at $\rho_{\text{corr}} = 0$.
- *Reasoning:* Exact stabilizer eigenvalues of $Z_0 Z_1 Z_2$ and $Z_{\text{tot}}$. *Confidence: 95%.*

**QC1-2. Exact CPTP Lyapunov parameters $(q^*, \eta^*, V_\infty)$ of v1.2 Theorem 12.2 on IBM Sherbrooke specs and test of v1.0's `3%` threshold ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 400\text{ ns}, \rho_{\text{corr}} = 0.99, p_{\text{ro}} = 0.02$, $p_{2q} \in \{0.0003, 0.001, 0.003, 0.01, 0.02, 0.03, 0.05\}$).**
- Central targets:
  - (a) 1-ancilla parity ($\Phi_{\text{1anc}}$) fails strong global contraction: $q_{\text{1anc}}^*(p_{2q} = 0.01) \in [0.90, 0.99]$ (due to odd-parity $|111\rangle \in Q$).
  - (b) Exact D0 pinching ($\Phi_{\text{D0}}$) at IBM Sherbrooke ($p_{2q} = 0.01$): $\eta^* \in [0.0065, 0.0105]$ (paper `0.0081`), $q_{\text{D0}}^* \in [0.018, 0.055]$ (paper `~0.028`), and $V_\infty = \eta^*/(1 - q_{\text{D0}}^*) \in [0.0068, 0.0110]$ — **right at v1.2's `9e-3` (`99.1%`) population calibration target**!
  - (c) **No sharp `3%` phase transition:** $V_\infty(p_{2q})$ increases smoothly and nearly linearly across $p_{2q} = 0.01 \to 0.02 \to 0.03 \to 0.05$, with slope ratio $\frac{V_\infty(0.05) - V_\infty(0.03)}{V_\infty(0.03) - V_\infty(0.01)} \in [0.80, 1.35]$.
- **HOLD:** all three clauses (a), (b), (c) pass.
- **SNAP:** (a) $q_{\text{1anc}}^* > 0.85$, (c) no sharp discontinuity at 3% (slope ratio in $[0.5, 2.0]$), and (b) $V_\infty(0.01) \in [0.004, 0.020]$ if any narrow band misses.
- **KILL:** $q_{\text{1anc}}^* < 0.5$, OR a sharp discontinuous transition occurs at $p_{2q} = 0.03$ (slope ratio $> 3.0$), OR $V_\infty(0.01) > 0.05$.
- *Reasoning:* Exact 15-Pauli counting (`4/15` undetected data-flip per CNOT gives $\eta^* \approx 0.80 p_{2q} + p_{\text{ro}} p_{\text{ad}}$). Risk: weight-2 states in $Q$ under 3 noisy CNOTs could raise $q_{\text{D0}}^*$ above `0.055` if secondary CNOT flips land back in $Q$ with flipped ancilla. *Confidence: 80%.*

**QC1-3. The Alignment Illusion — population alignment $1 - V(\rho)$ vs. true logical entanglement $I(Q:S)$ over 100 cycles ($40\,\mu\text{s}$) on IBM Sherbrooke specs ($p_{2q} = 0.01, p_{\text{ro}} = 0.02, T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 400\text{ ns}, \rho_{\text{corr}} = 0.99$).**
Evolve Bell-entangled $|\Psi_{QS}(0)\rangle = \frac{1}{\sqrt{2}}(|0\rangle_Q|100\rangle_S + |1\rangle_Q|010\rangle_S)$ ($I_0 = 2.0$ bits) for 100 cycles under: (i) Bare single qubit, (ii) Passive DFS (zero CNOTs), (iii) Active SACR ($\Phi_{\text{D0}}$ with blind reset to $|+_L\rangle$).
- Central targets:
  - Active SACR keeps population alignment $1 - V(\rho_{100}) \in [0.985, 0.995]$ (`~99.1%`!), **yet** its true logical mutual information collapses to $I_{\text{SACR}}(100) < 0.08$ bits.
  - Passive DFS retains $I_{\text{DFS}}(100) \in [1.15, 1.45]$ bits (paper `~1.33`), strictly beating Bare single qubit ($I_{\text{1q}}(100) \in [0.65, 1.00]$ bits) and beating Active SACR by $> 15\times$!
- **HOLD:** all clauses hold ($1 - V(\rho_{100}) \in [0.985, 0.995]$, $I_{\text{SACR}}(100) < 0.08$, $I_{\text{DFS}}(100) \in [1.15, 1.45]$, $I_{\text{1q}}(100) \in [0.65, 1.00]$, $I_{\text{DFS}} > I_{\text{1q}} > I_{\text{SACR}}$).
- **SNAP:** the Alignment Illusion ranking holds ($1 - V(\rho_{100}) > 0.95$ while $I_{\text{DFS}}(100) > I_{\text{1q}}(100) > I_{\text{SACR}}(100)$ with $I_{\text{DFS}}/I_{\text{SACR}} > 5$), if any narrow band misses.
- **KILL:** Active SACR beats Passive DFS on $I(Q:S)$ at $t = 40\,\mu\text{s}$, OR $1 - V(\rho_{100}) < 0.90$.
- *Reasoning:* Spurious `RELEASE` resets ($p_{\text{ro}} + 0.80 p_{2q} \approx 2.8\%$/cycle) + CNOT errors ($\approx 2.0\%$/cycle) wipe out reference-$Q$ entanglement exponentially at $\sim 5\%$/cycle while constantly replenishing $|+_L\rangle \in \mathcal{K}_{+1}$. *Confidence: 85%.*

**QC1-4. Exact Spectator-Qubit `SENSE+ALIGN` Shadow Spectroscopy and Orthogonal Quadrature Splitting Crossover ($1\,X + 1\,Y$ vs. $2\,Y$-only, $p_{\text{ro}} = 0.02 \implies \eta_{\text{ro}} = 0.96$).**
(a) $K_a = 1$ $Y$-spectator at $\sigma = 1.0, \rho \in \{0, 0.5, 0.8, 0.95, 1.0\}$: verify exact coherence and MI gains ($\Delta I(\rho = 0.95) \in [+0.125, +0.138]$ bits; infidelity cut at $\rho = 1.0$ is $32.6\% < 40\%$, far below v1.0's $65\%$; applying $\theta^*(\rho = 0.95)$ at $\rho = 0$ hurts $I$ by $> 0.10$ bits).
(b) $K_a = 2, \rho = 1.0$: compare Bayes-optimal $1\,X + 1\,Y$ against $2\,Y$-only across $\sigma \in \{0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.8\}$ and bisect the crossover $\sigma_\times$ where $C_{XY}(\sigma) = C_{YY}(\sigma)$.
- Central targets: $C_{YY}(0.5) > C_{XY}(0.5)$ (clumped $2\,Y$ wins at weak noise); $C_{XY}(1.5) = 0.7049 \pm 0.002 > C_{YY}(1.5) = 0.6399 \pm 0.002$ (orthogonal $1\,X + 1\,Y$ wins at strong noise by `+0.065`); unique crossover $\sigma_\times \in [0.85, 1.35]$.
- **HOLD:** all clauses in (a) and (b) hold.
- **SNAP:** (a) holds and (b) exhibits the $2\,Y \to 1\,X + 1\,Y$ crossover with $\sigma_\times \in [0.5, 1.8]$ (outside `[0.85, 1.35]`).
- **KILL:** $2\,Y$ beats $1\,X + 1\,Y$ at $\sigma = 1.5$, OR $1\,X + 1\,Y$ already beats $2\,Y$ at $\sigma = 0.5$, OR $\Delta I(\rho = 0.95)$ misses `[+0.12, +0.145]`.
- *Reasoning:* Exact analytical phasor sums at $\sigma = 1.5$; at small $\sigma$, $\sin\phi$ is linear while $\cos\phi$ is quadratic, so $2\,Y$ wins until $\phi \leftrightarrow \pi - \phi$ sign ambiguity triggers the crossover. *Confidence: 85%.*

**QC1-5. Finite-Sample Cotton Schur Damping rescues all-qubit binary-calibrated `ALIGN` feedback ($K_a = 4$ $Y$-spectators, $\sigma = 1.0, p_{\text{ro}} = 0.02$, $S_{\text{MC}} = 2500$ training draws).**
Calibrate $\hat{w} = (M_A^T M_A + 10^{-6}I)^{-1}(M_A^T m_S)$ from $M$ all-qubit $Y$-basis shots and apply Cotton-damped conditional rotation $\theta(m_A) = \gamma\,\hat{w}^T m_A$ across $\gamma \in [0, 1.5]$ (step $0.05$, refined).
Evaluate: (a) weak shadow correlation $\rho = 0.35$ across $M \in \{16, 32, 100\}$; (b) $M = 16$ across $\rho \in \{0.35, 0.70, 0.95\}$.
- Central targets:
  - At $\rho = 0.35, M = 16$: undamped OLS ($\gamma = 1$) gives strictly **negative** expected MI gain $\overline{\Delta} I(\gamma = 1) < -0.04$ bits (worse than forgetting!), whereas optimal Cotton damping $\gamma^* \in [0.10, 0.50]$ flips $\overline{\Delta} I(\gamma^*) > +0.002$ bits strictly positive!
  - Monotonicity: $\gamma^*(M)$ strictly increases across $M = 16 \to 32 \to 100$ at $\rho = 0.35$, AND $\gamma^*(\rho)$ strictly increases across $\rho = 0.35 \to 0.70 \to 0.95$ at $M = 16$.
- **HOLD:** all clauses hold ($\overline{\Delta} I(1) < -0.04$ and $\overline{\Delta} I(\gamma^*) > +0.002$ with $\gamma^* \in [0.10, 0.50]$ at $(\rho=0.35, M=16)$, plus both monotonicity clauses).
- **SNAP:** sign rescue holds at $(\rho=0.35, M=16)$ ($\overline{\Delta} I(1) < 0 < \overline{\Delta} I(\gamma^*)$ with $\gamma^* \in (0, 0.80)$) and at least one monotonicity clause holds.
- **KILL:** undamped OLS beats forgetting at $(\rho=0.35, M=16)$, OR Cotton damping fails to give $\overline{\Delta} I(\gamma^*) > 0$ at $(\rho=0.35, M=16)$.
- *Reasoning:* At $\rho = 0.35, M = 16, K_a = 4$, OLS variance ($\sim 0.33$) overwhelms true signal $R^2$ ($\sim 0.06$), directly mirroring MP1-2's finite-sample overfitting rescue in a discrete qubit circuit. Risk: at $\rho = 0.35$, true max gain is modest ($\sim +0.01$ bits), so binary OLS noise at $M = 16$ could push $\overline{\Delta} I(\gamma^*)$ close to $+0.002\text{--}+0.005$ bits. *Confidence: 75%.*

## Independent check (`indep_qc1.py`)

Imports nothing from `qc1core.py` or `qc1score.py`. Uses completely independent routes:
- Direct **quantum trajectory / Monte Carlo Kraus unraveling** (for collective dephasing, sampling random Gaussian phases $\phi$ directly instead of diagonal Kraus decomposition; for 2Q depolarizing CNOTs, explicitly constructing the 16×16 channel via Pauli conjugation loops);
- Computing $q^*$ and $\eta^*$ by direct optimization over random pure states + basis states instead of eigen-decomposition of the superoperator adjoint $\Phi^\dagger(Q)$;
- Direct Monte Carlo integration of correlated $(\phi_S, \phi_A)$ samples instead of Gauss–Hermite quadrature for `QC1-4` and independent RNG seeds + `np.linalg.lstsq` for `QC1-5`.

## Throwing-bias watch

- **Weight-2 $Q$ states in `QC1-2`:** My hand estimate $q_{\text{D0}}^* \approx 0.028$ checked $|000\rangle$ directly; weight-2 states like $|110\rangle$ also have even parity, and if a CNOT $X$-error flips one qubit of $|110\rangle \to |100\rangle \in \mathcal{K}_{+1}$ while flipping the ancilla, it actually *helps* contraction, whereas flipping $|110\rangle \to |111\rangle$ (caught by D0) still resets — so $q_{\text{D0}}^*$ should stay near `0.028`, but a missed Pauli path could push it outside `[0.018, 0.055]`.
- **Small signal margin in `QC1-5`:** At $\rho = 0.35$, even the oracle 4-spectator gain is modest ($\sim 0.01\text{--}0.02$ bits); finite-sample gain at $M = 16$ could land right near the `+0.002` HOLD edge.
