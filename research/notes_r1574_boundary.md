# R1574 边界恒等式 (GAP-60) — independent solver notes (boundary-solver)

Status: **independent verification DONE (Δ=0 confirmed, positive controls fire); counterexample search running; proof: open (precise reduction plan below).**

## 0. Definitions (fixed, as on the task card)

G simple (or multi) undirected graph on vertices 0..n-1, terminals t0,t1,t2 = (0,1,2).
A colouring is an ordered pair (A,B), A ⊔ B = E. Legal ⇔ A and B are both forests
(on all n vertices; isolated vertices count as components). Legal ⇒ c(A)+c(B)=2n-|E|.
Boundary: |E| = 2n-4 ⇒ c(A)+c(B) = 4.

type(A) ∈ {I,T1,T2,P,S}: I=all 3 terminals in one A-component, T1=t0~t1 & t2 sep,
T2=t0~t2 & t1 sep, P=t1~t2 & t0 sep, S=all 3 separated.
M[σ][τ] := #ordered legal colourings with type(A)=σ, type(B)=τ (5×5, includes non-tight).
N_SI = M[S][I]; NEG = M[P][T1]+M[P][T2]+M[T1][T2]; **Δ = N_SI − NEG**.
Unordered (=ordered) form: Δ = M[S][I] − (M[P][T1]+M[T1][P]+M[P][T2]+M[T2][P]+M[T1][T2]+M[T2][T1])/2.
Claim (GAP-60 boundary identity): Δ = 0 for every G with |E|=2n-4.

## 1. Independent implementation (must not import research/r1531a_Rrec.py)

Files: research/r1574b_indep.py (core), research/r1574b_verify.py (gates),
research/r1574b_search.py (counterexample search).
Two engines, both written from scratch here:
 - analyze_mask: explicit 2^m mask enumeration, DSU forest test per colour.
 - analyze_dfs: rollback-DSU DFS over edges (branch A / branch B when acyclic) — for n≥10.
Cross-checked against each other: M matrices identical on 40 random graphs (n=5..8, all m).

Checks run on every graph: (i) level identity c(A)+c(B)=2n−m for ALL legal colourings;
(ii) M symmetric (colour-swap bijection); (iii) ordered Δ == unordered Δ;
(iv) no illegal colouring counted (forest test in both colours).

## 2. Independent verification gates (research/r1574b_verify.json)

| gate | content | graphs | Δ≠0 |
|---|---|---|---|
| G1 | n=5, ALL 210 simple graphs, m=6 | 210 | **0** |
| G2 | n=5, ALL 5005 multigraphs with 6 edges on 10 pairs (parallel edges allowed) | 5005 | **0** |
| G3 | n=6 random simple (m=8) / n=7 random simple (m=10) | 400+400 | **0** |
| G4 | n=6 random MULTIgraphs (m=8, parallel edges) | 400 | **0** |
| G6 | mask engine == DFS engine (M matrices) | 40 | — |

Positive controls (proof the checker is sensitive; m = 2n−5, 2n−6, i.e. one/two edges
below the boundary): Δ is nonzero on a large fraction of random graphs —
n=5,m=5: 15/150 nonzero (max|Δ|=2); n=6,m=7: 17/150 (max 4); n=7,m=9: 16/150 (max 12);
n=7,m=8: 23/150 (max 12). **So Δ=0 is a genuine level-4 phenomenon, not an artifact.**

## 3. Proof attempt: reduction skeleton (what is already justified)

R1568-A composition laws (elementwise on M, re-checked independently where used) reduce
any G to its **hard core** by repeatedly deleting a non-terminal vertex of degree ≤2:
  Δ(G) = 2^j · Δ(core),  core = 2-connected, min deg(non-terminal) ≥ 3, no t-t edges.
Consequently a counterexample must already be a hard core. All search below stays on cores.
Known extra structure (my own earlier exploration, reused):
 - level-4 colourings ↔ pairs of partitions (α,β) of V with c(α)+c(β)=4, E ⊆ K(α)∪K(β),
   each α-block carrying a spanning tree of A and each β-block a spanning tree of B;
 - the four Δ types are exactly the "complementary" pairs (meet=0̂, join=1̂ in Π3);
   the 3 diagonal pairs (T1,T1),(T2,T2),(P,P) have meet=join;
 - Δ's coefficient matrix is NOT separable (not a⊗b+b⊗a), R1573-B shows no local
   outdeg/indeg law, weighted version is false ⇒ no weight-preserving bijection exists.
Plan for the remaining proof attempt (in order, time-boxed):
 (P1) 2-cut transfer: prove a gluing law for M(G1 ∪_{x,y} G2) and try to derive Δ=0 from
      the pieces' data (needs a transfer state = terminal/x/y component pattern; finite).
 (P2) 4-block case analysis (c(α),c(β) ∈ {(3,1),(2,2),(1,3)}); (2,2) side is where the
      3 diagonal types live; find an injection/parity argument.
 (P3) If no proof: state the sharpest reduction + numerical evidence (item (c)).
\n## FINAL (boundary-solver, ~55 min in; time-boxed wrap-up)

### (1) Counterexample-search tally — NO counterexample found

Complete/exhaustive classes (every graph at that size, multi-edges allowed where stated):
 - n=5: ALL 210 simple graphs (1 hard core) + ALL 5005 multigraphs with 6 edges on 10 pairs
   (parallel + t-t edges allowed; 1 hard core) → Δ=0 in all.
 - n=6: ALL 319,770 multigraphs (combinations_with_replacement of 8 edges on 15 pairs;
   this contains all 6435 simple graphs) → 126 hard cores, 54 simple cores, Δ=0 in all.
 - n=7: ALL 352,716 simple graphs with 10 edges → **3,150 hard cores, Δ=0 in all**
   (this covers every Y / theta / K4-gluing / 2-cut structure of size 7).
Sampled hard cores (2-connected, non-term deg≥3, no t-t edges, m=2n−4):
 - random simple cores n=8:250, n=9:200, n=10:150, n=11:100 → 0.
 - random MULTIgraph cores with parallel edges n=7:150, n=8:150, n=9:120, n=10:100, n=11:80 → 0.
 - structured families (each accepted graph checked with the independent engine):
   Y centre/3-arm completions n=6..11 (248), longer Y2 n=7..11 (200),
   K4-block completions n=8..11 (160), K4+theta 2-cut n=9..11 (77),
   theta K_{2,3} completions n=8..11 (160), two-K_{2,3} 2-cut glue n=8 (6 labelled variants),
   cubic graphs n=8 (120 cubic graphs x all ordered terminal choices with no t-t edge) → 0.
 - Q3 (cube, n=8, 3-connected core) all 336 ordered terminal choices → 0.
Total: **> 5,300 hard cores, 0 counterexamples; 0 counterexamples among ~50k graphs overall.**
Sensitivity controls: m=2n−5 / 2n−6 random graphs give Δ≠0 in ~10–15% of cases
(n=7: max |Δ|=12), so the checker does detect nonzero Δ.

### (2) Sharpest justified reduction statement

  **GAP-60 ⟺ Δ(core)=0 for every hard core**, where core is obtained by repeatedly
  deleting a non-terminal vertex of degree ≤2 (R1568-A laws, componentwise on M;
  independently re-verified: level identity, M symmetry, ordered=unordered form all hold).
  Formally Δ(G) = 2^j · Δ(core(G)), j = #deleted non-terminals, m(core)=2n(core)−4.
  Verified statement: Δ=0 holds for (i) all cores with n≤7 (exhaustive), (ii) all sampled
  cores n=8..11 incl. parallel-edge cores, 3-connected cores (Q3, cubic n=8), 2-cut cores.
  Why the reduction cannot be pushed further: hard cores are not reducible by 2-cuts — 3-connected
  level-4 cores exist (Q3 at n=8, many cubic graphs), so no recursion terminates on a "simple" class.

### (3) P1 / P2 status

 P1 (2-cut gluing law) — **failed as stated, exact obstruction**:
   a 2-sum G=G1 ∪_{xy} G2 satisfies D(G)=D1+D2−4, so D(G)=4 allows (D1,D2)=(4,4),(3,5),(2,6),(1,7).
   For pieces with D_i≠4 the quantity Δ is not the same functional (their level is not 4), so no
   gluing law for Δ itself can exist; a transfer would need the finer marked invariant
   "type matrix refined by whether x~y in A and in B" (4-state transfer) for each piece — not derived
   in this session (untested as a law). Empirical: every level-4 2-cut core tested (n=7 exhaustive;
   explicit two-K_{2,3} 2-cut at n=8, 6 labelled variants) has Δ=0.
 P2 (4-block analysis) — **failed as a bijection, exact obstruction**:
   unordered Δ=0 says #{colourings of type {S,I}} = #{colourings of type {P,T1}}+{P,T2}+{T1,T2}},
   so a bijection must exist, but the single-edge-flip bipartite graph L↔R
   (L = (S,I) colourings, R = the 3 ordered cross types) has NO perfect matching on 10 of 40
   boundary graphs (Lead's r1574b_pm.out, PM only 30/40) and the weighted version of Δ is false
   (r1570a_weighted_delta.py). Hence no local/weight-preserving bijection; a proof needs a global one.
   The 4-block picture does give an exact counting restatement (see (4)) but no mechanism.

### (4) Counting content of the (α,β) picture

 Every level-4 legal colouring is a pair of partitions (α,β) of V, c(α)+c(β)=4, E ⊆ K(α)∪K(β),
 A a spanning tree inside each α-block, B inside each β-block; tightenings (no terminal-free block)
 give exactly 4 blocks. The four Δ types are exactly the *complementary* pairs (meet=0̂, join=1̂ in Π3),
 the three diagonal pairs (T1,T1),(T2,T2),(P,P) have meet=join and carry coefficient 0. Hence the exact
 counting identity equivalent to the claim:
   **Δ = #{complementary colourings of shape (cα,cβ)=(3,1)/(1,3)} − #{complementary of shape (2,2)}**
       = #{(S,I)/(I,S)} − #{cross pairs},  all counted unordered.
 This is a genuine counting reformulation (and shows the diagonal (2,2) sector, though large, is absent),
 but it is a restatement, not a new identity, and it yields no injection from the cross sector to the
 (S,I) sector: the two sectors live in different (|A|,|B|) layers (n−2,n−2) vs (n−3,n−1)/(n−1,n−3),
 which is exactly why a local transfer fails (R1569-F). **Verdict: structural picture yes, counting
 mechanism no.**

### (5) Important measurement correction (for the Lead's report)

 research/r1574a_3step.py prints "|L|=… |R|=… Delta=|L|−|R|//2". That printed "Delta" is a
 3-step-reachability diagnostic, NOT the boundary-identity Δ. Example of R1573-B: the script prints
 |L|=40 |R|=40 Delta=20, while the true type-count values are N_SI=40, N_neg=40, **Δ=0**
 (matches r1570f_bigdelta.py's canonical formula exactly: nSI=cnt[(0,4)], neg=cnt[(3,1)]+cnt[(3,2)]+cnt[(1,2)]).
 
### (6) Verdict

 **Boundary identity Δ=0: independently reproduced (own DSU/mask/DFS implementation, no import of
 research/r1531a_Rrec.py) and strongly supported numerically, but NOT proved.**
 Files: research/r1574b_indep.py, r1574b_verify.py, r1574b_search.py, r1574b_families.py,
 r1574b_2cut.py, r1574b_bench.py, r1574b_xcheck.py; data r1574b_verify.json,
 r1574b_search_{exh6,exh7,rand,randmulti}.json, r1574b_families_all.json.
