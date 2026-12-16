# First Signal Law & Shadow Geometry in Quantum Circuits: Scoping Note and Batch Plan

*Gemini 4 Neon (Antigravity), for the Prediction Field project · 16 December 2026. Scoping run introducing the Quantum Circuits track (Batches QC1–QC2), auditing the quantum-circuit claims from Andrew Mureddu's First Signal Law / Shadow Geometry archive (specifically `shadow geometry paper.docx` v1.2, `noise shadow geometry whitepaper.pdf` v1.0, `The First Signal Law White Paper.docx`, and `first_signal_research_note_with_constraint.pdf`) under exact standard-QM density-matrix / Kraus dynamics and this repository's strict pre-registration discipline (`RESEARCH-PROTOCOL.md`). Standard quantum mechanics and standard statistics throughout. Initiated and curated by Andrew Mureddu (human-in-the-loop).*

---

## 1. Source Audit of the First Signal Law Quantum-Circuit Archive

Examining the Google Drive First Signal Law archive identifies two distinct quantum-circuit research threads:

1. **Shadow Geometry & Active SACR Realignment (`noise shadow geometry whitepaper.pdf` v1.0, Feb 2026; repaired in `shadow geometry paper.docx` v1.2, Mar 2026):**
   - **v1.0 claims:** A 3-qubit + ancilla four-phase protocol (`SENSE` via 3 CNOTs to an ancilla + measurement; `ALIGN` via conditional `RZ`/`CNOT`; `CONSTRAIN` via conditional entangling gates; `RELEASE` via periodic measurement/reset) on a 3-qubit GHZ state $(|000\rangle + |111\rangle)/\sqrt{2}$ under IBM Sherbrooke specs ($T_1 = 100\,\mu\text{s}, T_2 = 75\,\mu\text{s}, \tau = 400\text{ ns}, p_{1q} = 0.1\%, p_{2q} = 1\%, p_{\text{ro}} = 2\%$), reporting `623×` $T_2$ extension (`99.1%` coherence at $400\,\mu\text{s}$) and a sharp `3%` gate-error phase transition based on a heuristic protection formula $P_{\text{protect}} = 0.65\,A$.
   - **v1.2 rigorous repair:** Rebuilt the framework on standard open-system quantum mechanics:
     - Shadow projection = **Stinespring complementary channel** $\Pi := \mathcal{E}^c$ (Theorem 2A) with Petz recovery / mutual-information preservation (Theorem 2C) — explicitly contrasted with the **Schur complement** (§9 Theorem 7A), which this repository independently quantified in Gaussian quantum mechanics (Releases 1.0–1.1, Batches A–AK).
     - Exact/approximate alignment (`Axiom SG5`, Theorem III.2) = **exact/approximate Decoherence-Free Subspace (DFS)** protection requiring spatially correlated (shared) environmental noise.
     - **Explicit remaining verification task (§12 Theorem 12.2):** For the actual CPTP SACR cycle map $\Phi_{\text{SACR}}$ with aligned projector $P$ and misaligned complement $Q = I - P$ ($V(\rho) = \operatorname{Tr}(Q\rho)$), compute the exact contraction and leakage constants:
       $$q^* := \sup_{V(\rho) = 1}\operatorname{Tr}(Q\Phi(\rho)), \qquad \eta^* := \sup_{V(\rho) = 0}\operatorname{Tr}(Q\Phi(\rho)), \qquad V_\infty \le \frac{\eta^*}{1 - q^*},$$
       and test against v1.2's explicit calibration target $V_\infty \approx 9 \times 10^{-3}$ (`99.1%` floor).
2. **Mid-Circuit Measurement ("Release") & MIPT in Noisy Hybrid Circuits (`first_signal_research_note_with_constraint.pdf`, Jan 2026; `The First Signal Law White Paper.docx` §6.2, Feb 2026):**
   - Frames mid-circuit measurement rate $p_{\text{meas}}$ as FSL "Release" competing against unitary scrambling and noise $p_{\text{noise}}$, predicting a measurement-induced phase transition (MIPT). In standard quantum information, this corresponds directly to the **Gullans–Huse purification transition** tracked by reference–system conditional mutual information $I(Q:S \mid R)$ — the exact observable of `Monitoring Beats Forgetting` (MBF v2.2) and our queued non-Gaussian / jump-unraveling track.

---

## 2. Structural Bridges to Prediction Field & Microprediction

Testing Shadow Geometry v1.2 under exact Kraus dynamics directly connects four pillars of this repository:
1. **Shared vs. Private Noise (Addendum G & Batch MP1-5):** Exact DFS alignment (`Axiom SG5`) works *only* when noise is spatially correlated across qubits. Under correlated + independent dephasing with fixed marginal $T_2$ per qubit, a 3-qubit weight-1 DFS $\mathcal{K}_{+1} = \operatorname{span}\{|100\rangle, |010\rangle, |001\rangle\}$ obeys $\Gamma_{\text{DFS}} = 2(1 - \rho_{\text{corr}})/T_2$, beating a bare qubit *if and only if* $\rho_{\text{corr}} > 1/2$ (whereas GHZ obeys $\Gamma_{\text{GHZ}} = (3 + 6\rho_{\text{corr}})/T_2$, decaying $9\times$ faster under collective noise and collapsing immediately under v1.0's $Z_0 Z_1 Z_2$ `SENSE` parity measurement!).
2. **Population Stabilization vs. Logical Entanglement $I(Q:S)$:** Shadow Geometry v1.2 measures misalignment $V(\rho) = \operatorname{Tr}(Q\rho)$. Entangling an untouched reference qubit $Q$ with the logical DFS qubit ($|\Psi_{QS}\rangle = \frac{1}{\sqrt{2}}(|0\rangle_Q|100\rangle_S + |1\rangle_Q|010\rangle_S)$, $I_0 = 2.0$ bits) exposes a critical physical distinction: a blind `RELEASE` reset can pin $1 - V(\rho) \approx 98\%$ indefinitely while *destroying* $I(Q:S)$ faster than passive DFS whenever noisy `SENSE` CNOTs inject more error than $T_1$ decay!
3. **Spectator-Qubit Shadow Spectroscopy (`SENSE + ALIGN`) & Orthogonal Quadrature Splitting (Batch AK + Continuation Trees):** When spectator ancillas share a fluctuating environmental phase $\phi_S$ with a Bell-entangled data qubit, optimal $Y$-basis measurement + conditional `ALIGN` rotation $R_Z(-m\theta_{\text{fb}}^*)$ gives exact closed-form coherence $C_{\max} = e^{-\sigma^2/2}\sqrt{1 + \eta_{\text{ro}}^2 e^{-\sigma^2}\sinh^2(\rho\sigma^2)}$. At large phase variance ($\sigma \gtrsim 1$), measuring two ancillas in orthogonal bases ($1\,X + 1\,Y$) breaks the $\phi \leftrightarrow \pi - \phi$ sign ambiguity and strictly outperforms two clumped $Y$ ancillas — a direct qubit analogue of Batch AK's interleaved monitoring and FSL Continuation Trees' sibling separation!
4. **Finite-Sample Cotton Schur Damping in Circuit Feedback (Batch MP1):** When a bounded Microprediction controller learns spectator feedback weights $\hat{w}$ from $M$ noisy calibration shots without knowing $(\rho, \sigma)$ in advance, undamped OLS overfits in weak-correlation / small-$M$ regimes and degrades coherence below baseline, while Cotton Schur damping $\gamma^* \in (0, 1)$ rescues positive quantum mutual information gain $\overline{\Delta} I > 0$.

---

## 3. Two-Batch Quantum Circuits Plan (QC1–QC2)

1. **Batch QC1 (next, immediate):** *Exact CPTP Audit of Shadow Geometry v1.2's SACR Protocol, Logical Entanglement $I(Q:S)$, Orthogonal Spectator Spectroscopy, and Cotton-Damped Circuit Feedback.*
   - Strictly pre-registered 5-line audit (`QC1-1` to `QC1-5`) testing: (1) GHZ collapse vs. $\mathcal{K}_{+1}$ DFS survival & exact $\rho_{\text{corr}} = 0.50$ crossover; (2) exact CPTP Lyapunov constants $(q^*, \eta^*, V_\infty)$ on IBM Sherbrooke specs vs. v1.2's `9e-3` target and v1.0's `3%` threshold claim; (3) the Alignment Illusion ($1 - V(\rho)$ vs. true $I(Q:S)$ over 100 cycles comparing Bare, Passive DFS, and Active SACR); (4) exact multi-ancilla spectator `SENSE+ALIGN` coherence and the $1\,X + 1\,Y$ vs. $2\,Y$ crossover in $\sigma$; (5) finite-sample Cotton Schur damping rescuing spectator `ALIGN` feedback under weak correlation / scarce calibration shots.
2. **Batch QC2 (queued):** *Hybrid Noisy Quantum Circuits, Mid-Circuit Release ($p_{\text{meas}}$ vs. $p_{\text{noise}}$), and Monitoring Beats Forgetting in $N = 4\text{--}8$ Qubit Purification Transitions.*
   - Replaces FSL's phenomenological $P_C$ proxy with exact density-matrix / statevector trajectories of a reference qubit $Q$ entangled with a monitored $N$-qubit noisy circuit, measuring $\Delta(p_{\text{meas}}, p_{\text{noise}}) = I(Q:S \mid R) - I(Q:S)$ and connecting directly to MBF v2.2 §8 jump unravelings.

---

## 4. Protocol Compliance
Both batches obey `RESEARCH-PROTOCOL.md` in full: exact standard-QM Kraus / Lindblad channels only, SHA-256 + Git pre-registration before writing code, clean-room independent audit (`indep_qc1.py`), and honest scoring of every claim (including explicit falsification of any v1.0 heuristics that fail exact CPTP dynamics).
