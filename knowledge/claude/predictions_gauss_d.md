# Registered predictions, addendum D: is the 200 r² plateau a law?

Written 2026-10-11 ~11:20 UTC. Known before writing (from §3 G5 and diagnostic D4 of gaussian-records-pfqm.md):
the balanced QND split reaches δ = 0.05 bits at per-side record strength G* = g²k = 6.25, 24.95, 98.97 for r = 0.25,
0.5, 1.0, i.e. G*·0.05 ≈ 5.0 r²; and N*g²/r² departs from 200 below r = 0.25 and above r = 1 (148.5 at 0.125,
251 at 1.5, 387 at 2.0). Nothing else about δ_bal(G) at other G has been computed.

Model: pure QND, Q–S two-mode squeezed (r), fragment and complement each one collective mode of strength G.
δ_bal(G, r) = I(Q:S|F) at the balanced split.

D1. Inverse law. For each r in {0.125, 0.25, 0.5, 1, 1.5, 2}, G·δ_bal(G, r) converges as G → ∞
    (relative change < 1% between G = 1e5 and G = 1e6). Call the limit A(r).
D2. Quadratic in r. A(r)/r² is the same constant K for all six r, within 2%.
    (If so, the departures from 200 r² at small and large r are finite-G effects, not a different law.)
    KILL: A(r)/r² varies by more than 10% across the six r.
D3. The constant. K is within 5% of 5.0 bits (the value implied at r = 0.5).
D4. Where the plateau breaks (rule fitted to the six known points, tested only on new ones).
    Known: G*/cosh²(2r) = 1.1, 4.9, 10.5, 7.0, 2.8, 1.04 at r = 0.125, 0.25, 0.5, 1, 1.5, 2, with departures from
    200 r² of 26%, 0%, 0%, 1%, 26%, 93%. Rule: N*g²/r² is within 5% of 200 iff G*/cosh²(2r) ≥ 4.
    Test on r ∈ {0.375, 0.75, 1.25, 1.75}, never computed before. SNAP: the rule misclassifies any of the four.
    (A first draft said "G* ≥ 10·cosh 2r"; the known r = 2 point already contradicts it, so it was replaced
    before freezing.)
