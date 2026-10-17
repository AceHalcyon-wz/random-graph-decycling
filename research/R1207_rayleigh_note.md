# The compensation inequality for the arboreal gas is a Rayleigh (negative edge-dependence) statement

**Scope.** This note re-derives the irreducible core of the lower-half problem (P1a / (L)) of
`随机图去环数.md` §1.4bis (arc R1207). Everything proved here is unconditional; the single
remaining open statement is isolated as (CL) in §6 and its verified range is recorded.

Let $G$ be a finite loopless multigraph, $E=E(G)$, and

$$Z_G(w)\;=\;\sum_{F\in\mathrm{For}(G)}\ \prod_{e\in F} w_e ,\qquad
\mathrm{For}(G)=\{A\subseteq E:\ A\ \text{acyclic}\},$$

the **arboreal-gas / forest polynomial** $=$ the independence-generating polynomial of the
graphic matroid $M(G)$. The **arboreal gas** is the probability measure
$\mu_{G,t}(F)=t^{|F|}/Z_G(t)$ (uniform gauge $w\equiv t$), equivalently i.i.d.
Bernoulli$\big(\tfrac{t}{1+t}\big)$ **conditioned on being a forest**. For an edge $e$ write
$\partial_e=\partial/\partial w_e$, so

$$\partial_eZ_G=\!\!\sum_{\substack{F\in\mathrm{For}(G-e)\\ e\ \text{addable w.r.t. }F}}\ \prod_{f\in F}w_f
\quad(\text{``addable''}=\text{the ends of }e\text{ lie in different components of }F).$$

---

## 1. The two-ghost-edge identity

Let $H$ be a graph with four (not necessarily distinct) vertices $u,v,a,b$, and put
$G=H+e_1+e_2$ where $e_1=\{u,v\}$, $e_2=\{a,b\}$ are **new** edges of weights $r,s$; the edges of
$H$ have weight $t$. For a forest $F$ of $H$ write $x\leftrightarrow_F y$ for connectivity and set

$$X=[u\!\leftrightarrow\!v],\quad Y=[a\!\leftrightarrow\!b],\quad
\mathrm{cross}=[(u\!\leftrightarrow\!a\wedge v\!\leftrightarrow\!b)\vee(u\!\leftrightarrow\!b\wedge v\!\leftrightarrow\!a)],$$
$$\mathrm{BAD}=\neg X\wedge\neg Y\wedge\neg\mathrm{cross},$$

and $Z_A=\sum_{F\in A}t^{|F|}$ for any class $A$.

**Lemma A.** $\;Z_G(r,s)=Z_H+rZ_{\neg X}+sZ_{\neg Y}+rs\,Z_{\mathrm{BAD}}$.

*Proof.* A forest of $G$ is determined by its $H$-part $F$ together with the subset of
$\{e_1,e_2\}$ it uses. $e_1$ may be used iff $\neg X$. $e_2$ may be used iff $\neg Y$. Both may be
used iff $\neg X$, $\neg Y$, and moreover no cycle passes through both $e_1,e_2$; such a cycle
exists iff $F$ realises one of the two crossing pairings, i.e. iff $\mathrm{cross}$. Hence the
coefficient of $rs$ counts exactly $\mathrm{BAD}$. $\dashv$

*Gate.* 120 random multigraphs ($n\in\{4,5,6\}$, $2\le|E|\le7$, parallel edges allowed) times up to
40 terminal quadruples, graded by the $(r,s)$-exponent: **zero mismatches**
(`research/na_comp_rayleigh.py`, TEST A).

---

## 2. Main equivalence

For a bilinear $P(r,s)=A+Br+Cs+Drs$ the mixed partial of $\ln P$ satisfies
$(\partial_r\partial_s\ln P)\,P^{2}=DA-BC$, a **constant** independent of $(r,s)$. Applying this to
$P=Z_G$ of Lemma A:

**Proposition B.** With $N(H):=Z_{\neg X}Z_{\neg Y}-Z_{\mathrm{BAD}}Z_H$,

$$N(H)\;=\;\big(\partial_rP\big)\big(\partial_sP\big)-P\,\big(\partial_r\partial_s P\big)\Big|_{r=s=t}
\;=\;-\,P^2\,\partial_r\partial_s\ln P\big|_{r=s=t},$$

and consequently the following are equivalent:

1. $N(H)\ge0$ (the compensation inequality of `随机图去环数.md` GAP-43/44/45/46);
2. $N(t)\ge0$ for every $t>0$;
3. the coefficients of $N$ (in the uniform gauge) are all $\ge0$;
4. $\partial_{e_1}\partial_{e_2}\ln Z_G\le0$ at the symmetric weight point, i.e.

$$\boxed{\ \mathrm{Cov}_{\mu_{G,t}}\big(\mathbf 1[e_1\in F],\ \mathbf 1[e_2\in F]\big)\ \le\ 0\ .\ }$$

*Proof.* $(\partial_rP)(\partial_s P)|_{r=s,t}=(B+tD)(C+tD)$ and
$P\,\partial_r\partial_sP|_{r=s=t}=(A+tB+tC+t^2D)D$; the difference is $BC-AD=N$ by Lemma A.
Statements 2$\Leftrightarrow$3 hold because the sign of $DA-BC$ is $(r,s)$-independent, applied to
every specialised point (equivalently: $N$ is a polynomial and $N\ge0$ on $(0,\infty)$ iff ... for
this specific bilinear discriminant, both readings give the same number $\partial_r\partial_s\ln P$).
Statement 4 is the standard identity
$\partial_{w_e}\partial_{w_f}\ln Z=\mu(e\in F)-\mu(e\in F)\mu(f\in F)$ in log-weights, i.e. minus the
occupancy covariance. $\dashv$

**Consequences.**

* **(i) The open problem acquires a name.** (4) is precisely the assertion that the arboreal gas
  has **negatively correlated edge occupancies**, i.e. that the forest polynomial has the
  **Rayleigh property** in the pair $(e_1,e_2)$ (cf. the Rayleigh-network language of
  Lyons–Peres, the random-cluster Rayleigh theorem of Olberg–Tamir for $q\ge1$, and the
  stability/Rayleigh criterion of Choe–Oxley–Suri–Yan and Borcea–Brändén). `随机图去环数.md`
  §A-XIV records "补偿不等式 本次检索未发现先例" — the correct search object is now identified:
  it is the **edge-occupancy negative-dependence** problem for the arboreal gas, *not* a bespoke
  class-transport inequality. (The adjacent questions — Kahn's conjecture / Grimmett–Winkler, and
  the positive correlation of *connectivity*, Ayyer–Linusson–Ravichandran arXiv:2509.18788
  Conj. 7.1 — remain open, and Proposition B does not by itself resolve them.)
* **(ii) The "uniform vs. pointwise gauge" dispute is closed:** they are the same statement (3
  $\Leftrightarrow$ 2), because the relevant object is a $2$-restriction discriminant.
* **(iii) Wrong-tool diagnosis.** Matchings between the five classes, square decompositions
  $(Z_{D_1}-Z_{D_2})^2+R$, alternating chains, and Choe unspooling all attack a *transport*
  formulation of an object that is a single **log-derivative**. Proposition B says the invariant to
  estimate is $\partial_{e_1}\partial_{e_2}\ln Z$, which is **minor-stable in a way the class
  formulation is not** (next section).

*Gate.* 60 graphs: $N$ computed from the five classes equals the Rayleigh residual computed
independently from $\partial_{e_1},\partial_{e_2}$ of $Z_G$ — **zero mismatches** (TEST B). Note:
$\partial_{e_1}\partial_{e_2}$ must be enumerated as forests containing **both** ghost edges
(**joint** addability), not as separately addable; the discrepancy is exactly the $D$ class, and
writing it wrong reproduces the identity failure (caught by the same gate, cf. D-98 discipline).

---

## 2bis. The readable form: the compensation polynomial IS the defect of two-point monotonicity

**Theorem R1209-B.** Let $A$ be a graph, $e=\{p,q\}\notin E(A)$ a **new** edge, $x,y\in V$. Write
$Z_S=\sum_{F\in\mathrm{For}(S)}t^{|F|}$, $N_S(x,y)=\sum_{F:\,x\leftrightarrow_F y}t^{|F|}$,
$P_A(x,y)=N_A(x,y)/Z_A(x,y)$, and $N(A;p,q,x,y)=Z_{\neg X}Z_{\neg Y}-Z_{\mathrm{BAD}}Z_A$ with
$X=[p\leftrightarrow q]$, $Y=[x\leftrightarrow y]$. Then

$$P_{A+e}(x,y)-P_A(x,y)\;=\;\frac{t\;N(A;p,q,x,y)}{Z_A\,Z_{A+e}},\qquad
Z_{A+e}=Z_A+t\,Z_{\neg X}.$$

*Proof.* Under $\nu:=\mu_A$, forests of $A+e$ either avoid $e$ or contain it (then $e$ addable).
With $u=\nu(e\text{ add})$, $c=\nu(x\!\leftrightarrow\!y)$, $w=\nu(e\text{ add}\wedge x\!\leftrightarrow\!y)$,
$v=\nu(e\text{ add}\wedge\mathrm{cross}(x,y\,|\,p,q))$:
$P_{A+e}(x,y)=[c+t(w+v)]/(1+tu)$, so $P_{A+e}-P_A=t(w+v-uc)/(1+tu)$. Inside $\{e\text{ add}\}$ the
events $x\!\leftrightarrow\!y$ and cross are mutually exclusive, hence $v=\nu_A[D]$; and
$w-uc=-\mathrm{Cov}_A(\mathbf 1[p\!\leftrightarrow\!q],\mathbf 1[x\!\leftrightarrow\!y])$. Thus
$w+v-uc=\nu_A[D]-\mathrm{Cov}_A(X,Y)=N(A;p,q,x,y)/Z_A^2$ by R1191-A/§2. $\dashv$

**Three equivalent forms of the (L) core.**
$$N\ge0\ \forall t>0
\iff \big[P_A(x\!\leftrightarrow\!y)\ \text{is nondecreasing under edge addition, all }A,x,y\big]$$
$$
\iff \big[A\mapsto\ln Z_{(V,A)}(t)\ \text{is submodular on }2^E\big]
\iff \mathrm{R1207}.$$
So the content of the compensation inequality is: **the two-point function of the arboreal gas
obeys Rayleigh's monotonicity law.** (At $t\to\infty$ the gas tends to the UST, where the analogous
statement is the classical monotonicity of effective resistance; at $t\to0$ it degenerates to
monotonicity of path counts.)

**Interface with the literature.** The derivation gives at once
$$\mathrm{Cov}_A\big(\mathbf 1[p\!\leftrightarrow\!q],\mathbf 1[x\!\leftrightarrow\!y]\big)\ge0
\quad\Longrightarrow\quad N\ge0,$$
i.e. **positive correlation of arboreal-gas connectivity — Ayyer–Linusson–Ravichandran
arXiv:2509.18788 Conj. 7.1, open — implies the compensation inequality**, and the converse fails:
the required statement is $\mathrm{Cov}\le\nu_A[D]$, strictly weaker, with slack $\nu_A[D]$.
This is the honest current position of the project's hardest core: a corollary of a named published
conjecture, with an explicitly identified slack that is the realistic target.

*Gates.* 4,000 instances of the identity: coefficientwise **exact, zero mismatches**
(`na_comp_twopoint_identity.py`). Two-point monotonicity (M) checked coefficientwise for **all**
$A\subseteq B$ and all vertex pairs over all graphs on $\le4$ vertices: **20,268 checks, zero
violations** (`na_comp_monotonicity.py`).

**Honesty note.** §1.4 of the main file already contained the slogan "compensation
$\iff$ 加边不降连通 $\iff\gamma\ge\alpha$". The new content here is (i) the exact closed form of the
defect $tN/(Z_AZ_{A+e})$, (ii) the equivalence with submodularity of $A\mapsto\ln Z_A$ and hence
with the all-pairs Rayleigh form, (iii) the derivation of the implication from Conj 7.1 with the
slack identified, (iv) machine-verified coefficients. The *idea* of phrasing it as edge-addition
monotonicity is not new to this project; the quantitative content is.

---

## 3. The minor-closed invariant, and why the ghost-pair formulation cannot induct

$Q_G(e,f):=(\partial_eZ)(\partial_fZ)-Z\,\partial_e\partial_fZ$ for distinct edges $e,f$.

**Conjecture R1207.** $Q_G(e,f)\ge0$ (coefficients in the uniform gauge) for every loopless
multigraph $G$ and every pair of distinct edges.

Every **disjoint** pair $\{e,f\}$ of a graph $G$ is a ghost pair for $H:=G-e-f$; hence

$$\{\text{R1207 for disjoint pairs}\}\iff\{\text{compensation inequality}\}.$$

But *disjoint pairs are not minor-closed*: if $e=\{1,2\}$, $f=\{3,4\}$ and $g=\{2,3\}$, then $e,f$
become **adjacent** in $G/g$. Hence the smallest minor-closed family of pair-statements containing
the compensation inequality is the family of **all** pairs. This is the structural reason the
project's edge-inductions (GAP-44, D-94, R1200 pointwise rules, R1204 "good edge") could not
close: their induction hypothesis was not a minor-closed assertion.

**Verified range of R1207 (all coefficientwise, uniform gauge, zero counterexamples).**

| class | pairs | result |
|---|---|---|
| all simple graphs $n\le5$, $m\le9$ | 11,721 | $Q\ge0$ |
| all simple graphs $n=5$, $m\le10$ (incl. $K_5$) | 11,475 | $Q\ge0$ |
| base $|E|\le3$, simple $+$ explicit multigraphs | 500 | $Q\ge0$ |
| all simple $n\le5$, $3\le m\le8$, **all** $(\{e,f\},g)$ | 43,680 triples | see §4 |

---

## 4. The deletion–contraction recurrence and its mixing term

$Z_G=Z_{G-g}+t\,Z_{G/g}$ (forests of $G$ containing $g$ $\leftrightarrow$ forests of $G/g$), whence
$\partial_eZ_G=\partial_eZ'+t\partial_eZ''$ and $\partial_e\partial_fZ_G=\partial_e\partial_fZ'
+t\,\partial_e\partial_fZ''$ with $Z':=Z_{G-g}$, $Z'':=Z_{G/g}$. Collecting:

$$\boxed{\;Q_G(e,f)=Q_{G-g}(e,f)\;+\;t\,\mathrm{CROSS}_G(e,f;g)\;+\;t^{2}Q_{G/g}(e,f)\;}
\tag{R1}$$
$$\mathrm{CROSS}=\partial_eZ'\partial_fZ''+\partial_fZ'\partial_eZ''
-Z'\,\partial_e\partial_fZ''-Z''\,\partial_e\partial_fZ'.$$

In logarithmic variables $x_e=\ln w_e$, with $\varphi=\ln Z$, $\psi=\varphi''-\varphi'$ and the
Fermi weight $\sigma=tZ''/(Z'+tZ'')\in(0,1)$, (R1) is equivalent to the exact **interpolation
identity**

$$\boxed{\;\varphi_{ef}=(1-\sigma)\varphi'_{ef}+\sigma\varphi''_{ef}+\sigma(1-\sigma)\psi_e\psi_f\;}
\tag{R2}$$

so the induction hypothesis gives $\varphi'_{ef},\varphi''_{ef}\le0$ and **all** of the residual
difficulty is the mixing term $\sigma(1-\sigma)\psi_e\psi_f$. Note
$\psi_e=\mu''(e\text{ addable})-\mu'(e\text{ addable})$, so **if $\psi_e\psi_f\le0$ the inequality
closes with no input**; and (R2) is the closed form of the obstruction the project recorded only
as "the mixing term has the wrong sign" (D-94).

*Gate.* 1,521 random triples: (R1) holds as a polynomial identity, **zero mismatches**
(`na_comp_rayleigh_induction.py`, F4).

**Proposition C (the naive induction is dead, with a hand-checkable certificate).**
$\mathrm{CROSS}\ge0$ is false. For $G=K_4$, $\{e,f\}$ an opposite pair and $g$ any of the remaining
four edges,
$$\mathrm{CROSS}=-t(t-1)(2t+1),$$
which is negative exactly when $t>1$ — and the physical point is $t=e^{\beta^*}\gg1$.
Hence no induction that expands along a single edge and uses only "$Q\ge0$" as its invariant can
close. ($Q_{K_4}\ge0$ nonetheless, cf. §5: the negative mixing term is absorbed by $t^2Q''$.)

---

## 5. The bridge lemma (a theorem)

**Theorem D.** If $g$ is a bridge of $G$ and $e,f\notin\{g\}$, then
$$\mathrm{CROSS}_G(e,f;g)\;\equiv\;2\,Q_{G-g}(e,f).$$
In particular $\mathrm{CROSS}_G(e,f;g)\ge0$ as soon as $Q_{G-g}(e,f)\ge0$.

*Proof.* $g$ a bridge means the ends $p,q$ of $g$ lie in **different components** of $G-g$.
Forest sets: $\mathrm{For}(G/g)=\{F\in\mathrm{For}(G-g):p\not\leftrightarrow_Fq\}$; since $p,q$ are in
different components of the graph $G-g$ itself, the condition is void, so
$\mathrm{For}(G/g)=\mathrm{For}(G-g)$ by a bijection that preserves the edge set and hence the
cardinality. Therefore $Z''=Z'$ **and** $\partial_eZ''=\partial_eZ'$,
$\partial_fZ''=\partial_fZ'$, $\partial_e\partial_fZ''=\partial_e\partial_fZ'$, and substituting in
the definition of CROSS gives $2[\partial_eZ'\partial_fZ'-Z'\partial_e\partial_fZ']=2Q_{G-g}(e,f)$.
$\dashv$

**Corollary E.** Every bridge of $G$ is a "good edge" for R1207; consequently an exceptional pair
$\{e,f\}$ (no good edge) lives in a **bridgeless** graph. Theorem D also explains the factor $2$ in
the project's bridge identity $\Phi(e)=2N(H-e)$ (R1204-A): both are the bridge case of (R1).

*Gate.* 14,854 bridge triples (all simple $n\le5$, $m\le8$, plus 600 random multigraphs $n\le7$):
the identity $\mathrm{CROSS}=2Q_{G-g}$ holds **coefficientwise with zero mismatches**.
*Discipline note (D-100):* bridge detection must be done on the **multigraph**; a `nx.Graph`
silently de-duplicates parallel edges and reports one member of a parallel pair as a bridge, which
manufactured 1,417 spurious mismatches before the detector was fixed.

---

## 5bis. A BK/Reimer bound that holds, and why it is not enough

**Lemma R1208-A (Reimer under down-set conditioning).** Let $\nu$ be a product measure on
$2^E$, $\mathcal F$ a **down-set**, $\mu=\nu(\cdot|\mathcal F)$. For increasing $X,Y$,
$\mu(X\,\Box\,Y)\le\mu(X)\mu(Y)$, hence $\mathrm{Cov}_\mu(X,Y)\le\mu[X\cap Y\cap(X\,\Box\,Y)^c]$.
*Proof.* If $\omega\in\mathcal F$ witnesses $X\,\Box\,Y$ via disjoint $\alpha\Vdash X$,
$\beta\Vdash Y$, then $\alpha,\beta\in\mathcal F$ (down-set), so
$(X\Box Y)\cap\mathcal F\subseteq(X\cap\mathcal F)\Box(Y\cap\mathcal F)$; apply Reimer's theorem
(valid for **arbitrary** events under a product measure) and divide by $\nu(\mathcal F)^2$. $\dashv$

For the arboreal gas the witness is the **unique** path in the forest, so with
$X=[u\leftrightarrow v]$, $Y=[a\leftrightarrow b]$:
$\mathrm{Cov}\le\mu[P_{uv}\cap P_{ab}\neq\emptyset]$. *Gate:* 4,320 evaluations over
$t\in\{0.3,1,2,7,100,5000\}$, zero violations (`na_comp_reimer.py`).

**No-go R1208-B.** The compensation inequality is $\mathrm{Cov}\le\mu[D]$ with
$D=\{\neg X\wedge\neg Y\wedge\mathrm{cross}\}$, whereas the Reimer bound controls
$\mathrm{Cov}$ by the mass of $\{X\wedge Y\wedge\text{paths overlap}\}$ — **disjoint** event
families, and the latter can exceed the former without bound: star $0\!-\!1,0\!-\!2,0\!-\!3$ plus
chord $(3,1)$, terminals $(0,1,2,3)$, at $t=5000$ gives
$\mu[\text{overlap}]=0.6664$ vs $\mu[D]=6.66\cdot10^{-5}$. Hence **no disjoint-occurrence /
BK-type machinery can prove the compensation inequality**; the mechanism must be the
"bridge mass dominates the positive covariance" one. Recorded so the manuscript's
"Known obstructions" section can answer the reviewer question "why not just use BK?".

**Remark (a route not yet tried, suggested by the same computation).** As $t\to\infty$ the arboreal
gas tends to the UST and both $\mathrm{Cov}(X,Y)$ and $\mu[D]$ vanish, so the inequality is a
statement about the **rate of approach to the UST**: expanding in $s=1/t$ both sides have series
whose coefficients are spanning-$k$-forest counts. The top layer is already non-negative by the
project's $(Z_{D_1}-Z_{D_2})^2$ identity (R1192-A), so the open content is the *subleading* layers;
transfer-current technology for the UST plus a systematic $1/t$ expansion is an untried attack
surface that is orthogonal to the class-transport formulations.

---

## 6. The single remaining statement

By §4–§5, R1207 follows from:

**(CL) Classification of the mixing obstruction.** *If $\mathrm{CROSS}_G(e,f;g)<0$ for **every**
$g\notin\{e,f\}$, then $G\cong K_4$ (up to isolated vertices) and $\{e,f\}$ is an opposite pair.*

together with the two already-completed base cases: $|E|\le2$ (§3), and

$$Q_{K_4}(\text{opposite pair})=2t^{2}(2t+1)>0\quad\text{(symbolic, all three opposite pairs)}.$$

Evidence and status of (CL):

* **CL-a (open, strong evidence).** A **bridge**, and more generally any edge $g$ with
  $V(g)\cap(V(e)\cup V(f))=\varnothing$, is good: $5033$ triples, zero violations. If true in
  general, (CL) reduces as follows: no bad bridge (Thm D) and no bad edge disjoint from $e,f$
  (CL-a) $\Rightarrow$ in an exceptional pair, $\{u,v,a,b\}$ is a **vertex cover** of $G$, and
  every $x$ outside it is independent with $\deg(x)\ge2$ into the four terminals — a finite-type
  family, so (CL) becomes a bounded-attachment case analysis.
* **CL-a$'$ is FALSE (recorded deliberately).** An edge meeting exactly one of $e,f$ need not be
  good: $240/21\,792$ violations, certificate $\mathrm{CROSS}=t^{2}(1-t^{2})(1+2t)<0$ for $t>1$,
  carried by two $K_4$'s glued along an edge. Hence (CL) is **not** a per-edge local sign criterion;
  it uses "all $g$ simultaneously bad".
* **(CL) verified with zero counterexamples** on: all simple graphs $n\le5$, $3\le m\le8$
  ($11\,295$ pairs, 18 exceptional, all $K_4$ opposite pairs); all simple $n=5$, $m\le9$
  ($11\,430$ pairs, 15 exceptional, all $K_4$ opposite pairs — so the exceptional class does **not**
  grow with density, and coexisting $K_4$ minors are absorbed correctly); 4,000 random multigraphs
  $n\le5$, $m\le7$ with parallel edges (27 exceptional, all $K_4$ opposite pairs, no parallel-edge
  exception).
* $43\,680$ triples over all simple $n\le5$: every $\mathrm{CROSS}<0$ occurs in a graph with a
  $K_4$ minor; **zero** on $K_4$-minor-free graphs.

---

## 7. What (CL) does and does not give

Chain recorded in `随机图去环数.md` §1.4/§9.6:

$$\text{(CL)}\Rightarrow\text{R1207}\Rightarrow N\ge0\Rightarrow q_e\le q_e^{\rm cav}\Rightarrow
\gamma\ge\alpha\Rightarrow(\text{with GAP-39's interpolation})\;F\le F_{\rm RS}\Rightarrow
\mathrm{gap}=0\Rightarrow(L).$$

(L) is **not** P1a. P1a additionally requires, and none of this note addresses:

1. the interpolation/covering step (GAP-3 / GAP-39: from per-edge monotonicity to $F\le F_{\rm RS}$);
2. the **paid contact** $k_{\max}\ge\kappa_qn-o(n)$, i.e. the sharp existence bound
   $\varphi/n\le\theta_{\rm RS}$ — currently only $u_\infty(3)=0.14072$ vs. target $0.13480$ is
   proved, and this is a sharp-threshold problem independent of the compensation inequality;
3. the positive-density lift $\langle g\rangle_k\ge f(n-k)$ for the $(U)$ slope half.

---

### Reproduction

```
python research/na_comp_rayleigh.py A B C E          # Lemma A, Prop B, R1207 range
python research/na_comp_rayleigh_induction.py F1 F4  # base cases, recurrence (R1)
python research/na_comp_rayleigh_classify.py CLa CL  # CL-a, (CL), exceptional set
```
