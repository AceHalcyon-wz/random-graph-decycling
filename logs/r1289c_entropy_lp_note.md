# R1289c -- Entropy-corrected LP certificate for the E_0 lower bound: exploratory note

Agent: entropy-lp (sub-agent, team _auto_c6c08a26). Date: 2026-10-07.
Mission source: openai_math_<kejiejian>_method.md (Chinese filename rendered in ASCII)
sec.2.6, family 113 (AO-G-V matching
entropy / max-entropy-at-marginals counting bound), registered idea "entropy certificate
LP" for N_k coupled with the ownership LP relaxation.
Scope: paper derivation attempt + bounded numerics (n <= 16). No existing file modified.
All script sources ASCII. Status labels follow AGENT.md sec.8.

## 0. Verdict (honest summary)

No concrete entropy-correction candidate survives scrutiny. The required statement
    k_max <= LP* - c(G)   [<=>   E_0 >= n - LP* + c]
is EXACTLY a positive lower bound on the integrality gap of the ownership polytope P.
Entropy / max-entropy-at-marginals bounds are counting UPPER bounds; they are >= 0 on
every nonempty family and therefore can never certify the emptiness of the near-optimal
slab {integer points of P with value > LP* - c}. This is a structural (definitional)
obstruction, independent of how clever the entropy functional is. Additional project-
internal obstructions (Sec.5): the vertex pseudoforest family is not a matroid (R961),
its ULC/log-concavity analog is falsified (R971/R974), real-rootedness route closed
(R980), and the leading-order entropy/first-moment certificates in this project are
strictly weaker than the LP at c=3 (l(2core)=0.12676 < l_LP=0.1324).

Two by-products (new here, both bounded and checkable):
  (P) exact characterization: LP* = max{sum x : x in P_Hall}, integral points of P_Hall
      = pseudoforest indicators; so LP*-k_max = integrality gap of P_Hall.
  (F) floor lemma: for EVERY feasible ownership solution x, {v : x_v = 1} induces a
      pseudoforest. Hence k_max >= |floor(x*)| and
          gap := LP* - k_max <= sum_v frac(x*_v) <= #{v : 0 < x*_v < 1}
      for every optimal x*. Any correction c must satisfy c <= sum_v frac(x*_v).
      i.e. the integrality gap of this polytope is "rounding-limited".

## 1. Setup and the exact target

G = (V,E), |V| = n. A subset A is feasible iff G[A] is a pseudoforest. k_max = max|A|.
E_0 = n - k_max. Ownership LP (R1036/R1179-A):
    LP* = max sum_v x_v  s.t.  y_{e,a}+y_{e,b} >= x_a+x_b-1 (e=ab),
          0 <= y_{e,v} <= x_v,  sum_{e incident to v} y_{e,v} <= x_v,  0 <= x_v <= 1.
Load form (dual): LP* = min_{s>=0} [ sum_e s_e + sum_v (1+M_v-A_v)^+ ].
Project-internal locked facts used: LP* >= k_max per graph (R1179-A; regressed here
80/80); at c=3, 1-LP*/n -> 0.1324, theta_RS = 0.1348, gap density ~0.0018 (R1044-C/
R1046; NOT re-verified here). Improving E_0 >= n-LP* by c is equivalent to k_max <=
LP*-c, i.e. to a lower bound on the integrality gap. There is no other logical route:
any counting statement enters only through the size of the integer point set.

## 2. Characterization of the certificate polytope (PROOF_CANDIDATE + verified)

Claim (P). x satisfies the ownership LP iff x in P_Hall:
    0 <= x <= 1,  and for all F subset of E:  sum_{e in F} (x_a+x_b-1)^+ <= sum_{v in V(F)} x_v,
(equivalently: for all U subset of V over induced edge sets). Hence LP* = max sum x on
P_Hall, and the integral points of P_Hall are exactly the indicators 1_A of pseudoforest
sets. So LP* - k_max is exactly the integrality gap of P_Hall.

Derivation sketch (PROOF_CANDIDATE). For fixed x, the y-system is a transportation
problem: edge e = ab has supply d_e = (x_a+x_b-1)^+, to be absorbed at its endpoints;
vertex capacities are x_v (both the absorption cap and the per-pair cap y_{e,v} <= x_v
are implied by the cut condition). Max-flow/min-cut gives Gale-Hoffman feasibility:
for all F subset E, sum_{e in F} d_e <= sum_{v in V(F)} x_v. Integrality: for x = 1_A
the condition becomes |F cap E(G[A])| <= |V(F) cap A| for all F; restricted to
F subset E(G[A]) this is the pseudoforest Hall condition (every subgraph e <= v).
Conversely pseudoforest implies it for all F.
GAP: the transportation/LP-duality step is standard but was NOT written out in full
here; a full proof should also handle loops/multi-edges (absent in this project).
Verification: direct LP over P_Hall (linearized with per-edge w_e) equals load-form LP*
on 7/7 sampled graphs (c=3,4; n<=14), max relative deviation 3.6e-15. Status:
COMPUTATIONALLY_VERIFIED on the sample; elementary in nature.

## 3. Floor lemma (PROVED, elementary) and its consequence

Lemma (F). Let x be feasible for the ownership LP and B = {v : x_v = 1}. Then G[B]
is a pseudoforest. Proof. Let F subset E(G[B]) and y a feasible assignment. For e in F,
y_{e,a}+y_{e,b} >= x_a+x_b-1 = 1. Summing and using the vertex caps:
    |F| <= sum_{e in F}(y_{e,a}+y_{e,b}) <= sum_{v in V(F)} sum_{e incident to v} y_{e,v}
        <= sum_{v in V(F)} x_v = |V(F)|
(the last equality: V(F) subset B, so x = 1 there). Hall condition for all F subset
E(G[B]) holds, so G[B] is a pseudoforest.  QED
Consequences. For any optimal x*: k_max >= |{v : x*_v = 1}| = sum_v floor(x*_v), hence
    gap = LP* - k_max <= sum_v frac(x*_v) <= #{v : 0 < x*_v < 1}.
So the LP gap admits a rounding-side upper bound: it can never exceed the total
fractional mass of any optimal solution. Equivalently: every correction c(G) proposed
must satisfy c(G) <= sum_v frac(x*_v); a proof of gap >= cn must first explain why
every optimal x* has Omega(n) fractional mass AND why that mass is not recoverable.
Status: PROOF_CANDIDATE (elementary, AI-derived; the 4-line proof was re-checked but
not human-audited) + COMPUTATIONALLY_VERIFIED (50/50 sampled graphs: floor set is a
pseudoforest; gap <= sum frac in 50/50; equality in 29/50, exactly the cases
k_max = |floor set|).

## 4. Candidate mechanisms examined, and where they die

M1 (Kahn subadditivity / max-entropy at marginals; the AO-G-V shape).
Statement attempt: for k > LP* - c show no pseudoforest of size k, via
    log N_k <= sum_v h(p_v),  p = marginals of the uniform pf-measure of size k (p in P_Hall),
and a coupled quantity sup{entropy at feasible marginals}. Death: positivity wall.
For A_k nonempty, N_k >= 1 and any entropy-type bound has RHS >= log N_k >= 0
(subadditivity is itself an upper bound); the marginal polytope form is equal:
p in P_Hall, sum p = k. To contradict existence at k one would need the bound < 0.
GAP: what would be needed to close: an upper bound on a REWEIGHTED (signed or
conditional) count that can vanish -- e.g. bounding the number of integer points of the
optimal face of P_Hall carrying a specific deficiency pattern. No such functional was
found; see M2 for the only precise reformulation obtained.
Note on the AO-G-V framework itself: it uses log-concavity of the matroid basis
polynomial (entropy superadditivity). Our family has no such foothold: the vertex
pseudoforest family is not a matroid (R961: 13-vertex counterexample) and the ULC /
log-concavity analog is falsified (R971/R974: K_{2,5} + two n=9 graphs; weakest form
conj:Hqconcave). So the 'AO-G-V style bound adapted to the bicircular matroid' has no
matching hypothesis: the edge-side bicircular matroid is a matroid (R955) but the
certificate variables live on vertices (the vertex-filling map is not a matroid).

M2 (non-upgradable residual mass; floor-lemma-based; concrete but not closing).
Exact decomposition for any optimal x*:
    gap = sum_v frac(x*_v) - U,   U := k_max - |floor(x*)| >= 0  (integer),
where U is the "upgraded residual mass" (how much of the fractional support can be
added back while keeping pseudoforest feasibility). Proving gap >= c is equivalent to
U <= sum frac(x*) - c. GAP: closing requires a rigidity statement about optimal x* on
ER graphs (e.g. an exposed tight deficiency set F with |F| = |V(F)| blocking the
upgrade of Omega(n) residual mass). No independent characterization of U was found;
small-n data are consistent with both U ~ sum frac (gap 0) and U ~ 0 (gap = sum frac).

## 5. Obstruction routes: why entropy does not couple to LP*

O1 Positivity wall (Sec.4/M1): counting upper bounds are >= 0 on nonempty families;
they cannot certify emptiness of the slab. The gap lower bound is an integrality-gap
lower bound -- a geometric obstruction statement, not a counting statement.
O2 Scale mismatch. Target correction density at c=3 is ~0.0018-0.0024 n (1.4-1.8% of
LP*). Entropy asymptotics in this area carry (1+o(1))-type or FPRAS-multiplicative
errors (Cuckler-Kahn graph entropy; AO-G-V 2^{O(r)}) -- the error scale exceeds the
target margin by orders of magnitude. The project's own sharp entropy route (needle /
quenched entropy H_q, R951-R966, R1062, R1078) provides thresholds of density scale
0.13-0.4, far coarser than 0.002.
O3 Direction / circularity. Existing entropy-flavored lower bounds certify ABUNDANCE
near the top: KK envelope N_{k_max-j} >= C(k_max, j) (R1130-A), needle law
N_{k_max} = e^{o(n)} with heavy tail (R1078), N_{k_max}/N_{k_max-1} ~ 0.036 (R1062, i.e.
the next layer is ~28x larger). If anything these force the integer optimum to sit at a
genuine plateau and are
anti-correlated with a gap-type scarcity statement. The one sharp counting identity
that could couple (H_q(kappa_q) = 0, single-point contact, R951/R1062) is the (L)-side
conjecture itself; using it to prove the LP correction would be circular.
O4 Staircase weakness (numerical-context, not re-verified here): the leading-order
first-moment/entropy certificates reach l(2core) = 0.12676 < 0.1324 = l_LP at c=3
(AGENT.md sec.2). A counting-coupled certificate would have to beat the entire
first-moment staircase AND the LP simultaneously; nothing in family 113 supplies that.

## 6. Numerics performed (bounded; scripts + JSON delivered)

All runs: system Python 3.13, HiGHS, exact k_max via bitmask max-zeta (R1048-A).

Part A (gap regression): c in {3,4}, n in {10,12,14,16}, 10 seeds each (80 graphs).
  - violations of LP* >= k_max: 0/80 (min gap -3.6e-15, floating-point zero).
  - gap range: [0, 1.0] (max = 1.0 at c=4, n=14); at n=16, c=4 up to 0.92. No trend
    discrimination between O(1) and 0.0018n at these sizes (finite-size dominated;
    see Sec.1 caveat).
Part B (floor lemma / SumFrac): c in {3,4}, n in {10,12,14}, 10 seeds each (50 graphs).
  - floor set is a pseudoforest: 50/50.
  - gap <= sum_v frac(x*_v): 50/50. Equality: 29/50, and equality holds exactly when
    k_max = |floor set| (29/50). #frac(x*) ranges 0..10 (i.e. up to 0.3n at n=14),
    much larger than gap (<=1) at these sizes.
Part C (P_Hall characterization): 7 graphs (c=3,4; n<=14): load LP* = max-on-P_Hall,
  max deviation 3.6e-15.
Part D (diagnostic, 4 graphs; NOT evidence): entropy deficit of the top measure,
  sum_v h(p_v) - log N_top = 1.29..1.88 nats at n<=14, same order as the gaps
  (0.33..0.83) but no stable relation (corr(gap, sumfrac) ~ 0.52). Reported only to
  document that the naive entropy-deficit-vs-gap comparison does not even dimension-
  match consistently at small n.

## 7. What would have to be true for this idea to work (targeted summary)

Either (a) a rigidity theorem: every optimal/duality-certifying object of the ownership
LP on ER c=3 forces Omega(n) non-upgradable residual mass (blocks U, Sec.4/M2) --
no entropy mechanism for this exists to date; or (b) an integrality-gap lower bound
for P_Hall proven by obstruction construction (in the style of odd-hole arguments),
which is a combinatorial optimization result, not an entropy result. Family 113
(AO-G-V) supplies entropy superadditivity for matroid bases; our family fails both the
matroid hypothesis (R961) and its analytic proxy (R974), so the registered idea, in
its literal "sup{entropy at marginals} <= ... < 0" form, is not implementable.

## 8. Files

- research/finiten/r1289c_entropy_lp.py        (probes A/B/C, ASCII, new file)
- decycling_results/finiten/r1289c_entropy_lp.json (all rows + summary, new file)
- logs/r1289c_entropy_lp.log                  (full run log)
- Reused unchanged: research/finiten/lp_load_field.py (load_form_lp, sample_er)
- Project-internal facts cited (read, not recomputed): R961, R971/R974, R980, R1044-C,
  R1046/R1047, R1048-A, R1078, R1130-A, R1179-A/B, R1062, AGENT.md sec.2 tables.
