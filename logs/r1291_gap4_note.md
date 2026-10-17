# R1291 GAP-4 small-n note: two Bethe descriptions of the pseudoforest model

Authoritative statements (main doc "random-graph decycling notes"):
- L133 (multiplicity lemma; there verified on 32767 (graph, subset) pairs):
  for pseudoforest A, M(A) = # injections tau: E(G[A]) -> A with tau(e) in e
  = prod_{tree components} (size) * 2^{#unicyclic components}; M(A)=0 else.
- L1640 R884-A: A induces a pseudoforest <=> A is an independent set of H_G
  (defect hypergraph: hyperedges = minimal non-pseudoforest vertex sets).
- L1117 GAP-4: "H_G version vs factor-graph version Bethe free energy
  consistency" - already downgraded to a finite-beta cross-check.
- L1608 R956: Z_or = sum_A lam^|A| M(A) => the two free energies differ in
  general; max-solution side M = e^{o(n)} => crisis point insensitive.
- L1389: the registered small-n plan for GAP-4.

Exact objects computed (this script; lam = e^beta):
  Z_set(lam) = sum_{A: G[A] pseudoforest} lam^|A|      (SET / H_G-IS version)
  Z_or(lam)  = sum_A lam^|A| M(A)                      (orientation version)
  Z_strict(beta) = e^{-n beta} Z_or(e^beta) = the project's factor-graph
  model (states {empty, root, ->x}; edge factor = cavity.py _edge_ok).

Gates (all passed; residuals):
  G1 M(A) formula vs brute-force injection enumeration: 11017 checks,
     0 mismatch (atlas n<=6 exhaustive + selected n=8,9 samples).
  G2 IS polynomial of H_G == pseudoforest-subset histogram: 0 mismatched
     graphs (all atlas n<=7 connected graphs + n=8,9 samples, n<=9).
  G3 brute-force Z_strict == e^{-n beta} Z_or: 39 checks, max rel diff 6.7e-16.
  G4 orientation-BP on trees == (1/beta) ln Z_or - n: 43 checks, max 2.8e-10.
  G5 H_G-IS BP when the H_G incidence graph is a forest == (1/beta) ln Z_set:
     32 checks, max 1.8e-15.

Exact finite-beta comparison (families; R = ln(Z_or/Z_set) > 0):
  lam grid: 0.2, 0.5, 1, 2, 5, 12.182494, 100 (n up to 14).
  Path P14 R:  0.339 1.148 2.062 2.830 3.248 3.173 2.762
  Cycle C14 R: 0.363 1.204 2.106 2.780 2.944 2.526 1.259
  R/n plateaus at fixed moderate lam (cycles, n=6..14): 0.1505 (lam=1),
  0.2103 (lam=5), 0.1804 (lam=12.18): strictly positive per-vertex rate.
  Paths grow to the same rate (R/n at lam=1: P6 0.143 -> P14 0.147).
  At lam=100, R/n decreases in n (cycles 0.129 -> 0.090; paths 0.297 ->
  0.197) toward the max-solution-side track R -> log M(A_max) = O(log n)
  (P14: R(100)=2.762 vs log 14 = 2.639).
  R > 0 on EVERY tested graph with >= 1 edge and every lam > 0, since
  M(A) >= 1 with equality exactly for edge-free (= independent) A.
  R is non-monotone in lam (peak near lam=5) for fixed graph.

BP (ports only; no existing file modified):
  Orientation factor-graph BP converged on 44/182 runs (all tree-like, error
  2.8e-10); on most cyclic graphs loopy BP does not converge, so the
  finite-beta BP-level comparison is decisive only on trees, where the two
  Bethe values differ by exactly (1/beta) ln R.
  H_G-IS BP converged on 161/175 runs; on loopy H_G it deviates from exact
  by up to 0.599 (beta=1): the H_G Bethe is itself only approximate there.

Verdict (GAP-4): at finite beta the two descriptions do NOT agree - they are
two exact descriptions of two different partition functions, and the gap has
a strictly positive per-vertex rate at any fixed moderate lam, hence is
Theta(n): GAP-4 cannot be upgraded to an exact finite-beta consistency
statement. The registered downgrade is justified only on the max-solution /
large-lam side, where the gap is O(log n) = e^{o(n)} (R956) and the crisis
point is insensitive. Finite-beta use of the orientation factor graph for
the target Z_set must carry the explicit error term (n/beta) * rate(lam).

Files: research/finiten/r1291_gap4_smalln.py;
       decycling_results/finiten/r1291_gap4_smalln.json; this note.


## ERRATUM (added by team lead, 2026-10-07)
The multiplicity rule used in v1 was wrong: tree components were given (v-1) instead of v.
Authoritative rule (random-graph doc, R746 lemma; gated 32767 cases, file finiten/orient_multiplicity.json):
  M(A) = prod over tree components v_i * prod over unicyclic components 2.
Direct definition check (injections tau: E(G[A]) -> V, tau(e) in e, distinct images): single edge -> 2 (=v), path-3 -> 3 (=v).
Verified by lead: injection gate on atlas n<=5 (2738 checks) + K4 (57) + K3,3 (460), zero mismatches.
Corrected results (script research/r1291b_gap4_corrected.py, data finiten/r1291b_gap4_corrected.json):
  - ring family at lambda=1: R/n = 0.2693 (constant over C6..C14), NOT 0.1505; lambda=2 peak 0.2877.
  - P14 lambda=100: R = 2.815 (vs log M(A_max)=log 14=2.639); large-lambda trend log M(A_max)=O(log n) survives.
  - Qualitative verdict (finite-beta mismatch with positive Theta(n) rate; large-lambda e^{o(n)} agreement) is UNCHANGED,
    with a LARGER corrected rate. All R/Z_or numbers in v1 must be replaced by the r1291b tables.
