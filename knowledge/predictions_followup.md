# Follow-up predictions (written after the first run, before these new measurements)

The first run showed: P1 peak spacing 9.49 mm (fit) with raw maxima at 9.79 / 19.52 / 29.02 mm; P2 found 9 local
maxima above 1e-3 inside the envelope; P7 max−min visibility missed sinc by 0.03 near its zeros; P9 product-state
slack was 4e-6 bits, not 1e-9; P11 click subset and P12 "E only" read 0.0013, not < 0.001.
None of the original predictions is edited. These are new lines.

F1 — Readout floor, not fringes. (a) The fringe-free ratio |ψ2|²/(|ψ1|²+|ψ2|²) over |y| ≤ 12 mm has
     (max−min)/(max+min) = 0.0013 ± 0.0001, i.e. the 0.0013 is the 50 µm slit offset tilting the reference.
     (b) A fringe-frequency readout (Fourier amplitude of r(y) at 1/Λ over |y| ≤ 10 mm, two whole periods) gives
     < 1e-4 for the click subset (P11) and for the best "E only" eraser (P12), 0.990 ± 0.002 for the null subset,
     and 1.000 ± 0.002 for the E+M eraser.
F2 — The period is in the interference term. The unwrapped phase of ψ1ψ2* across |y| < 35 mm, and the maxima of
     I/(|ψ1|²+|ψ2|²), both give a period of 10.00 mm within 0.1%. The extra two maxima in P2 are each < 1% of the
     central peak.
F3 — Coherence at the centre. Signed visibility read at the screen centre, r(0) − 1, matches sinc(S·d/(λR)) within
     0.02 for every S. The residual is the single-slit envelope weighting each source point (its envelope is displaced
     by L·s/R): the weighted transform Σ env(L s/R) cos(k d s/R) / Σ env(L s/R) matches r(0) − 1 within 0.003.
F4 — With V_er replaced by the complement fidelity Fid(σ0_F̄, σ1_F̄), the product-state slack of the P9 bound is
     ≤ 1e-12 bits.

F5 — (added after F1–F4 were scored, before this test) P9's bound uses g(√(1−D_F²)). The provable version uses
     fidelity: δ(F) ≥ g(Fid_F) + g(Fid_F̄), and since D ≤ √(1−Fid²) the D-version is stronger and unproven.
     Prediction: it still holds generally — over 10⁵ random pairs of mixed states (dims 2–4, all ranks) and 300 local
     maximisations, χ(ρ0, ρ1) − h((1+√(1−D²))/2) never exceeds 1e-9 bits.

F6 — (added after F5 snapped, before this test) The snap cascades: an optimiser over pure which-path environments
     (N = 4, |F| = 2, e0 and e1 free) finds a slack δ(F) − [g(√(1−D_F²)) + g(V_er(F))] below −0.01 bits, so P9's
     D-form fails as a general bound. The fidelity form δ(F) ≥ g(Fid_F) + g(Fid_F̄) stays ≥ 0 at every optimiser endpoint.
