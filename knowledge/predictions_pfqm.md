# Frozen predictions, batch 2 — the double slit read through PFQM v7 (written before any simulation)

Setting. Path qubit S (slit 1 = |0⟩, slit 2 = |1⟩), reference Q maximally entangled with S (Choi convention, p = ½).
A which-path (QND) environment: |0⟩ → |0⟩|e0⟩, |1⟩ → |1⟩|e1⟩, E = E1…EN. Screen amplitudes ψ1(y), ψ2(y) are the
numerically propagated single-slit fields from batch 1. Visibility is always read off the simulated screen pattern.
Notation follows v7: g(x) = 1 − h((1+x)/2); χ(F) = Holevo information of fragment F about the path;
D_F = trace distance between F's two branch states; V_er(F) = the best average fringe visibility an agent holding F can
recover on the screen by measuring F and sorting hits (quantum eraser).

P8 — Identity. For any pure QND which-path environment (tested on 50 random instances, N = 4, Haar-random entangled
     branch states, all 14 nonempty proper fragments): δ(F) = [1 − χ(F)] + [1 − χ(F̄)] to within 1e-9 bits.
     (Reading: the screening defect is the record F fails to hold plus the record its complement fails to hold.)
P9 — Screening–visibility bound (v7 Question 10.3). V_er(F) measured on the screen equals the fidelity of the
     complement's branch states, Fid(σ0_F̄, σ1_F̄), within 0.005; no randomly sampled sorting basis beats it.
     And δ(F) ≥ g(V_er(F)) + g(√(1 − D_F²)) in every instance, with equality (1e-9) when branch states are product
     across F|F̄ (controlled rotations) and strict inequality for entangled environments (median slack > 0.05 bits).
     Corollary to be checked: V_er(F) ≤ g⁻¹(δ(F)) — a fragment that screens cannot be used to bring the fringes back.
P10 — Verifying vs reopening on the screen (N = 10, θ = 2π/3, controlled rotations). Along |F| = 0…10:
     D_F is nondecreasing (verifying never gets worse with access); V_er(F) is nondecreasing from c^10 ≈ 0.00098
     to 1 (reopening grows with access too); the bystander's screen visibility (no access) is 0.00098 throughout;
     δ is U-shaped and its ε = 0.05 window is exactly |F| ∈ [2, 8], reproducing v7 Fig. 1 from screen-derived numbers.
P11 — Null result on the screen (v7 §7.6 / Q10.7). N = 1, θ = π/3 (c = √3/2). Read E in the pointer basis.
     P(null) = 0.875; null-subset visibility 2c/(1+c²) = 0.990 (higher than the unread 0.866); click subset V < 0.001;
     the pooled pattern is identical to the unread one (V = 0.866). In the null subset the slit-2 intensity weight is
     reduced to c² = 0.75 of slit 1's although nothing interacted in that branch.
P12 — The reader's memory (v7 §7.7). E1 is copied into a memory M (CNOT). Holding E1 and M coherently, V_er = 1.000.
     Holding E1 only, with M traced out, V_er < 0.001. The fringes' fate is decided by who controls the memory.
P13 — Copies are not corroboration (v7 §8.4). An upstream which-path detector with a label-swap fault (ε = 0.1)
     is copied into 6 ideal copies; an ideal reference detector defines the target. 10⁵ particles:
     pairwise agreement among copies = 1.000; accuracy of the copies against the reference = 0.900 ± 0.005;
     an independently calibrated second detector (its own ε = 0.1) agrees with the copies 0.820 ± 0.005, exposing the
     fault rate the copies cannot. Screen visibility is 0 throughout: a wrong record still erases the fringes.
