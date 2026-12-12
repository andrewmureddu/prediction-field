# Frozen predictions — double-slit (written before any simulation was run)

Baseline geometry: λ = 500 nm, slit separation d = 50 µm, slit width a = 12.5 µm (d/a = 4), screen L = 1 m.
Analytic expectations: fringe period Λ = λL/d = 10.00 mm; single-slit envelope first zero at λL/a = 40 mm.

All patterns will be computed by direct numerical summation of cylindrical wavelets from a sampled aperture
(exact path lengths, no paraxial/Fraunhofer approximation), so the analytic formulas are actually being tested.

P1 — Fringe period. Far field (L = 1 m): measured period = 10.00 mm within 1%. Central peak = 4× single-slit peak within 2%.
P2 — Missing order. With d/a = 4, the m = ±4 bright fringe is suppressed below 1% of the central peak,
     and exactly 7 bright fringes (m = -3…3) sit inside the central diffraction envelope.
P3 — Near field (L = 2 mm, two-slit Fresnel number ≈ 3.9). (a) The fringe period, where the two beams overlap,
     still equals λL/d = 20 µm within 2% — the quadratic phase terms cancel in the path difference.
     (b) But the envelope is NOT Fraunhofer: residual intensity in the m = ±4 window exceeds 5% of the central peak.
P4 — Single-particle buildup. Hits drawn one at a time from |ψ|².
     (a) Mean log-likelihood gain of "interference" over "no interference" ≈ 1 − ln2 ≈ 0.307 nats per hit (±10%).
     (b) Median number of hits for that gain to exceed 10 nats is between 25 and 45.
     (c) Fitted visibility V̂ (true V = 1): at N = 100 the 5th percentile of V̂ > 0.85; at N = 10⁴ median |V̂ − 1| < 0.01.
P5 — Which-path markers. Marker states with overlap γ = |⟨m1|m2⟩|: fringe visibility V = γ within 0.01 for
     γ ∈ {0, 0.25, 0.5, 0.75, 1}, and with pure markers V² + D² = 1 (D = trace distance) within 0.01.
     Depolarizing the marker afterwards (p = 0.4) leaves V unchanged (no-signalling) but lowers D, so V² + D² < 1.
P6 — Quantum eraser. Orthogonal markers (V = 0 on the raw screen). Sorting hits by marker outcome in the ± basis gives
     two sub-patterns each with V > 0.99, shifted by half a fringe (π ± 0.05 rad), whose sum stays flat (V < 0.01).
P7 — Source coherence (van Cittert–Zernike). Uniform incoherent source of width S at R = 0.5 m behind the slits:
     signed visibility V(S) = sinc(S·d/(λR)) within 0.02. First zero at S = 5 mm; at S = 7.5 mm, V ≈ −0.21
     (contrast reversal: the centre of the screen becomes dark).
