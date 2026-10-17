# R1289b - Salez "additive + Lipschitz + cnd/concave" condition for E_0

Date: 2026-10-07.  Agent: salez-cnd.  Python: C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
Scope: bounded mission - pin down the Salez hypotheses and test the cnd/concavity
condition for E_0 = n - f_pf (pseudoforest deletion number, vertex version).
No existing files were modified; new files only.

--------------------------------------------------------------------------------
1. DEFINITIONS RECOVERED (status tags: VERIFIED-SNIPPET / NOT-FOUND)
--------------------------------------------------------------------------------
Paper: J. Salez, "The interpolation method for random graphs with prescribed
degrees", arXiv:1404.6647, Combin. Probab. Comput. 25 (2016) 436-447
(HAL hal-00983930; ar5iv mirror ar5iv.arxiv.org/html/1404.6647).

(D1) Delta matrix (VERTIFIED-SNIPPET, Huang arXiv:1802.01619, Sec. 2.2 LaTeX
     source, restating Salez's theorem [Sal]):
       "Delta^{G,f}_{ij} = f(G+ij) - f(G)  for i,j in V(G)"        (eq. 2.3)
     i.e. add the pair ij to G; Salez's own text says (VERIFIED-SNIPPET):
       "All graphs considered here are finite and undirected, with loops and
        multiple edges allowed."
     hence "G+ij" may create a loop (i=j) or a parallel edge (i!=j already
     adjacent).  Index set is V x V (Salez snippet: "{Delta_ij}_{(i,j) in V x V}").

(D2) additive (VERIFIED-SNIPPET): f(G) = f(G1) + f(G2) for vertex-disjoint unions.

(D3) Lipschitz:  Huang restatement: "1-Lipschitz if ... |Delta^{G,f}_{ij}| <= 1"
     (eq. 2.5) - VERIFIED-SNIPPET.  Salez's own Lipschitz bullet is truncated in
     all retrieved snippets (NOT-FOUND for exact wording).

(D4) concave = cnd (VERIFIED-SNIPPET, Huang eq. 2.6):
       "x . 1 = 0  =>  x^T Delta^{G,f} x <= 0",
     x real, 1 = all-ones vector on V(G).  This is exactly conditional negative
     definiteness of the matrix Delta.  Standard cnd definition confirmed from
     independent sources (2102.12792 Def. 3.1; 2602.08164 Def. 9.1, Lemma 9.3
     Schoenberg) - VERIFIED-SNIPPET.

(D5) Salez's own remark (VERIFIED-SNIPPET, ar5iv 1404.6647):
       "(ii) The cnd matrices {Delta_ij} ... form a convex cone."
       "(iv) A sufficient condition for {Delta_ij} to be cnd is that
        {e^{Delta_ij}} is cnd"  (citing [1, Thm 4.4.4], [1, Cor 4.1.5]).
     Salez's own bullet defining "Concave:" is truncated in every snippet:
     NOT-FOUND.  Huang's (D1)+(D4) restatement (attributed to Salez) was used as
     the operational definition.  To be robust we tested BOTH loop conventions
     (see Section 3).

Context snippet (2609.19057): for a cut functional the paper verifies the same
condition: "Delta^G is the 0-1 separation matrix ... On the subspace sum_v z_v=0
its quadratic form is a negative sum of squares" (VERIFIED-SNIPPET) - confirms
that cnd is meant on the sum-zero subspace, as in (D4).

--------------------------------------------------------------------------------
2. QUERY LOG (tool: WebSearch; all run 2026-10-07; WebFetch/curl unavailable)
--------------------------------------------------------------------------------
Q1 "Salez interpolation method random graphs prescribed degrees conditional
    negative definite Delta_ij"
    -> HIT ar5iv 1404.6647 (props ii,iii,iv; loops/multiedges; 1404.6647 page);
       arxiv 2609.19057 (2026, uses Salez framework; cnd check example);
       hal.inria.fr draft.pdf. VERIFIED-SNIPPETS.
Q2 "Salez arXiv 1404.06647 interpolating prescribed degrees graph parameter
    concave Lipschitz additive"
    -> abstract/repository pages (adsabs, scixplorer, MaRDI, HAL, spacefrontiers):
       "any additive, Lipschitz and concave graph parameter"; limits "Lipschitz
       and concave in mu". (1404.06647 in the query is a typo; hits name the
       correct arXiv:1404.6647.) VERIFIED-SNIPPETS.
Q3 "1404.6647 OR ar5iv Salez concave definition Delta_ij cnd graph parameter"
    -> HIT ar5iv 1802.01619 (Huang) with eqs. (2.3)-(2.6) partially visible.
       VERIFIED-SNIPPET.
Q4 "Panchenko combinatorial interpolation diluted spin systems conditionally
    negative definite matrix definition Delta"
    -> NOT-FOUND (only irrelevant hits; no usable definition).
Q5 "1802.01619 ... conditionally negative cnd concave Lipschitz theorem Salez"
    -> HIT arxiv.org/pdf/1802.01619 page 1 (intro describing Salez conditions).
Q6 "Salez interpolation prescribed degrees we say that concave cnd ... x_i sum
    zero definition"
    -> partial: ar5iv 1404.6647 again, truncated at the Lipschitz bullet;
       Salez's own "Concave" bullet NOT-FOUND.
Q7 "Salez interpolation graph parameter concave if cnd G+ij definition arXiv"
    -> HIT export.arxiv.org/pdf/1404.6647 plain-text extract: "loops and
       multiple edges allowed", Additive bullet, cnd list (ii)-(iv).
       Lipschitz/Concave bullets truncated. Partial.
Q8 "right-convergence OR interpolation cnd ... f(G+e) OR f(G+ij) graph parameter"
    -> HITS generic cnd definitions (2102.12792 Def 3.1; 2602.08164 Def 9.1 /
       Lemma 9.3 Schoenberg). VERIFIED-SNIPPETS.
Q9 "f(G+ij) f(G) concave Salez configuration model OR interpolation 2016 cnd
    delta matrix"
    -> HIT full LaTeX source of Huang arXiv:1802.01619 Sec 2.2: complete
       definitions (D1) (2.3), (D3) (2.5), (D4) (2.6), Salez cited as [Sal].
       VERIFIED-SNIPPET. This is the decisive snippet.

--------------------------------------------------------------------------------
3. TEST DESIGN (research/r1289b_salez_cnd.py)
--------------------------------------------------------------------------------
f = E_0, computed by the brute-force routine E0(n, edges) of
research/r1287_e0_admissibility.py (imported, not modified).  The multigraph
extension is natural: a set A is feasible iff every component of G[A] has
e(C) <= |C|; loops count as one cycle, two parallel edges as one 2-cycle
(bicircular-matroid semantics).

Graphs: ALL connected graphs of networkx.graph_atlas_g() with n <= 6 (143
graphs, as requested; the script's filter accidentally also covers n = 7
(853 more graphs) - reported separately, harmless bonus).

Two readings of Delta (both exhaustive over the graph list):
  faithful: Delta_ij = E0(G+ij) - E0(G) for all ordered pairs incl. i=j
            (loop added) and i!=j (parallel edge added if already adjacent).
  diag0   : same off-diagonal, diagonal forced to 0 (loop increments ignored).
Exact cnd test: B = (nI-J) Delta (nI-J) (integer); x^T B x = y^T Delta y with
y = (nI-J)x ranging over the sum-zero hyperplane, so cnd(Delta) <=> B is
negative semidefinite.  NSD decided EXACTLY by principal minors:
(-1)^|S| det(B[S]) >= 0 for every nonempty S, Fraction arithmetic.
Additionally, for every failure an integer witness x (sum 0, x^T Delta x > 0)
was found by brute force over {-1,0,1}^n (then {-2..2}^n if needed); numeric
largest eigenvalue of B recorded as evidence.

--------------------------------------------------------------------------------
4. RESULTS (raw data: decycling_results/finiten/r1289b_salez_cnd.json)
--------------------------------------------------------------------------------
Pairs tested: 26627 (faithful), 19846 (diag0).  Delta values observed:
0 (x21214) and 1 (x5413) only.  NO negative Delta and NO |Delta| > 1 anywhere
=> E_0 is edge-monotone and 1-Lipschitz in the full multigraph reading
(extends R1287 from simple add/remove to loops and parallel edges).

cnd/concavity violations (graph counts):
  n <= 6 (143 graphs): 34 faithful, 29 diag0      <-- requested scope
  n = 7  (853 graphs): 320 faithful, 287 diag0    <-- bonus scope
  n <= 4: ZERO violations in both readings; first violations at n = 5.
Largest positive eigenvalue of B: n<=6: 54.0 (faithful), 36.0 (diag0);
n<=7: 84.0 (faithful), 63.0 (diag0).

Smallest faithful counterexample (n = 5, hand-checked):
  edges 01,03,04,12,14,23,24,34;  E0 = 1
  Delta = 1 on the whole block {0,1,2,3} x {0,1,2,3} (diagonal included),
          row/column of vertex 4 entirely 0.
  x = (-1,-1,0,1,1) (sum 0):  x^T Delta x = (sum over block of x_i)^2 = 1 > 0.
Smallest diag0 counterexample (same graph, diagonal zeroed):
  x = (-1,-1,0,0,2):  x^T Delta x = 2 > 0.
Another clean diag0 failure (n = 6): Delta = off-diagonal ones on the vertex
triangle {2,3,5} only; x = (-1,-1,0,1,0,1): q = 2 > 0.

--------------------------------------------------------------------------------
5. VERDICT
--------------------------------------------------------------------------------
* E_0 is additive (R1287) and 1-Lipschitz (R1287 + this run, loops/parallels
  included).
* E_0 is NOT concave in Salez's sense: the cnd condition of the recovered
  definition FAILS already at n = 5, in both loop conventions.  Since the
  hypothesis is a universal "for every finite graph G" condition, a single
  exact counterexample REFUTES class membership (this is a proof modulo the
  fidelity of the recovered definition, not mere numerical evidence).
* Consequence: Salez's theorem (arXiv:1404.6647, in the Huang 1802.01619
  restatement) CANNOT be applied to E_0: one hypothesis (concavity/cnd of
  Delta^G) is false for E_0.
* Caveats: (a) the operational definition comes from Huang's restatement;
  Salez's own "Concave" bullet was NOT-FOUND in snippets (all retrieved copies
  truncate there); however both the loop-included and loop-free readings fail,
  and all witnesses are integer vectors with entries in {-1,0,1,2}, so any
  minor convention change does not rescue cnd.  (b) Scope checked n <= 7;
  irrelevant for the refutation (universal hypothesis).  (c) The dominant,
  n=7 data are bonus, clearly separated from the n<=6 counts.

--------------------------------------------------------------------------------
6. FILES
--------------------------------------------------------------------------------
research/r1289b_salez_cnd.py                          (script, ASCII)
decycling_results/finiten/r1289b_salez_cnd.json       (raw counts + per-graph rows)
logs/r1289b_salez_note.md                             (this note)
