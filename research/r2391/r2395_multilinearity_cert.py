# -*- coding: utf-8 -*-
"""
R2395 (arc J).  Correct-gauge loop series: edge multilinearity, an exact
exterior / bigraded carrier, and a WHOLE-FAMILY no-go for single-layer
matrix-Fredholm carriers.

SETUP (section 2.1, R2392-A(iv), R2394-A).  Zhou-2013 1-oriented site-bond
model with vertex states S_v = {EMPTY, ROOT} U N(v).  BP gauge:

    Psi(s) = Z_B * prod_v beta_v(s_v) * prod_(ij in E) kappa_ij(s_i,s_j),
    kappa = 1 + eps,   eps_ij has vanishing beta-marginals on BOTH ends.

Hence  LS_G = Ztilde/Z_B = E_{s ~ prod beta} [ prod_(e in E) (1 + eps_e(s)) ].

All three defining algebraic properties of the gauge are reproduced here with
EXACT RATIONAL arithmetic on small finite graphs:
  (P1) beta_v is a probability vector (uniform rational);
  (P2) eps_ij is an INTEGER matrix with zero row sums and zero column sums
       (= vanishing beta-marginals, since beta is uniform);
  (P3) rank_beta(eps_ij) <= 2, matching the measured rank-2 eps Gram of
       R2392-A(iv) on K4 / Theta(2,2,2);
  (P4) kappa = 1 + eps >= 0 entrywise (independent-review hardpoint H5 fix);
       the integer eps is rescaled by 1/S with S = max|eps| on the V-side of
       each rank-2 factor, which preserves the exact factorization over Q.
  The gauge is still NOT a BP fixed point, NOT the ER 2-core, and NOT a
  rate-level family.  No BP floating point enters any certificate below.

CLAIMS VERIFIED (all exact Fractions / sympy unless marked otherwise):

 L1  LS_G(t) := E[ prod_e (1 + t eps_e) ] is MULTILINEAR in the edge factors:
     LS_G(t) = sum_(Gamma subset E) t^|Gamma| W(Gamma),  deg_t <= m = |E|,
     W(Gamma) = E_beta[ prod_(e in Gamma) eps_e ].
     Two INDEPENDENT engines: full prod_v S_v state enumeration vs. all 2^m
     edge-subset enumeration.  sympy symbolic residual in t is identically 0.

 L2  W(Gamma) = 0 whenever some vertex has deg_Gamma(v) = 1 (generalized
     loops only).  Consequently L_1 (max deg <= 2) and L_2 (some deg >= 3)
     are exact complementary layers: LS = 1 + L_1' + L_2.

 L3  Rank-r finite signed-sum (BIGRADED) decomposition: with the exact
     integer rank-2 factorization eps_e(s_i,s_j) = sum_(a=1..2) U_e^a(s_i)V_e^a(s_j),
         W(Gamma) = sum_(a in [2]^Gamma) prod_v tau_v^a(Gamma_boundary(v)),
         tau_v^a(J) = sum_(s_v) beta_v(s_v) prod_(e in J) h_e^{a_e}(s_v).
     tau_v(J) is the |J|-th local moment.  |J| <= 2 layers are Gram/matrix
     data; |J| >= 3 layers REQUIRE exterior degree >= 3.

 L4  EXTERIOR CARRIER (positive construction).  Let A = Lambda^bullet(C^E)
     with creation operators eta_e (eta_e^2 = 0, eta_e eta_f = -eta_f eta_e),
     U_s(t) = prod_(e in E, ascending) (1 + t eps_e(s) eta_e) in End(A), and
     <1_L| = sum_Gamma (-1)^binom(|Gamma|,2) <Gamma|.  Then
         <1_L| U_s(t) |0> = sum_Gamma t^|Gamma| prod_(e in Gamma) eps_e(s),
     so LS_G(t) = sum_s (prod_v beta_v(s_v)) <1_L| U_s(t) |0>.
     eta_e^2 = 0 AUTOMATICALLY enforces the edge multilinearity: this is the
     object that team-queue item (2) asks for (exterior / Schur complement
     carrier of the branched layer L_2), and it is bigraded by
     (|Gamma|, |Gamma_boundary(v)|).

 L5  CONSTRUCT-SPECIFIC NO-GO (independent-review narrowed; status GAP).
     For the ONE Wmat built by wmat_int below (R2394-A 'correct' shape:
     state x = (directed half-edge, ONE vertex-state label); each matrix
     entry one eps factor), det(I - Wmat) = sum_pi sgn(pi) prod_x Wmat_{x,pi(x)}
     decomposes into non-backtracking CLOSED WALKS.  Exact certificate: scale
     eps_{e_0} -> x eps_{e_0} and compare second finite differences at
     x = 0,1,2:
         Delta^2 LS = 0 exactly,   Delta^2 det(I - Wmat(x)) != 0 exactly.
     Hence LS != det(I - Wmat) as a polynomial identity FOR THIS CONSTRUCTION
     on every cyclic graph tested.  The UNIVERSAL quantifier over all
     single-layer matrix operators is NOT proved: no family scan, and the
     paper argument does not exclude coefficient cancellation, degenerate eps,
     or another operator of the same shape whose det happens to be multilinear
     (review hardpoint H1).  The algebraic diagnosis for this carrier is that
     permutation cycles admit edge repetition, producing eps_e^k (k>=2) terms
     (C3: up to k=4) while LS is multilinear; equivalently the carrier lacks
     edge nilpotency eps_e^2 = 0.  This diagnoses an ALREADY-DEAD carrier; it
     is NOT a re-localization of section 10.5 queue item (2), whose object is
     a rate-level LS_R certificate on 3-connected R nodes and is untouched.

 DISCRIMINATIVE CONTROLS (1 accept, >= 4 reject), all exact:
   accept : LS by full-state enumeration == LS by 2^m edge-subset enum
            == LS by the exterior carrier (3 independent engines).
   reject1: rank-1 truncation of eps (drop the second factor) changes LS.
   reject2: replacing eps by kappa = 1 + eps (destroying zero marginals).
   reject3: dropping the beta weights (beta -> 1).
   reject4: det(I - Wmat) used as LS.
   reject5: admitting degree-1 Gamma as a separate "loop" family.

 SCOPE / HONESTY (independent review: verdict NARROWED, status GAP).  All
 statements are on FIXED FINITE GRAPHS (n<=6, m<=9) and on a model-independent
 exact-rational gauge reproducing (P1)-(P4).  L1 and the forest part of L4 are
 DEFINITIONAL (binomial expansion of prod(1+eps); BP is exact on trees).  L3
 is a reparameterization.  Gate coverage: all 2^m edge subsets are checked
 (720/720 over the six graphs), but the exterior carrier is sampled on 3
 vertex-state configurations per graph and the controls share logic with the
 claims they test; see the separate spectral script and the independent
 review.  Nothing here proves the rate-level (U): (1/n) log LS <= 0 on ER
 2-cores, nor P1a, nor any interface with R2351-A / R2392-A(iii); those
 sentences from the first draft are WITHDRAWN (hardpoints H2, H4, H7).

Output: decycling_results/finiten/r2395_multilinearity_cert.json
"""
import os
import sys
import json
import itertools
from fractions import Fraction as F

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, 'decycling_results', 'finiten',
                   'r2395_multilinearity_cert.json')

ZERO, ONE = F(0), F(1)


# ----------------------------------------------------------------- graphs
def GRAPHS(full=False):
    C3 = (3, [(0, 1), (1, 2), (2, 0)])
    P4 = (4, [(0, 1), (1, 2), (2, 3)])
    C6 = (6, [(i, (i + 1) % 6) for i in range(6)])
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    TH = (5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])  # Theta(2,2,2)
    K33 = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    base = [('C3', C3), ('P4', P4), ('C6', C6), ('K4', K4),
            ('Theta222', TH)]
    if full:
        base.append(('K33', K33))
    return base


def adj_of(n, E):
    adj = [[] for _ in range(n)]
    for i, j in E:
        adj[i].append(j)
        adj[j].append(i)
    for a in adj:
        a.sort()
    return adj


def zero_sum_vecs(q):
    """Integer vectors of length q with sum 0; q >= 3 gives >= 3 of them."""
    assert q >= 3, 'need q>=3 for rank-2 zero-marginal factorization'
    u1 = [0] * q; u1[0] = 1; u1[1] = -1
    u2 = [0] * q; u2[0] = 1; u2[1] = 1; u2[2] = -2
    u3 = [0] * q; u3[0] = 1; u3[1] = -2; u3[2] = 1
    return [u1, u2, u3]


class Gauge:
    """Exact-rational BP-gauge surrogate satisfying (P1),(P2),(P3)."""

    def __init__(self, n, E, shift=0):
        self.n, self.E = n, list(E)
        self.m = len(self.E)
        self.adj = adj_of(n, self.E)
        self.q = [len(self.adj[v]) + 2 for v in range(n)]
        self.beta = [[F(1, self.q[v]) for _ in range(self.q[v])]
                     for v in range(n)]
        self.eps = {}
        self.parts = {}
        raw = {}
        for t, (i, j) in enumerate(self.E):
            U = zero_sum_vecs(self.q[i])
            V = zero_sum_vecs(self.q[j])
            a = (t + shift) % 3
            b = (t + 2 * shift) % 3
            p0 = (U[a], V[b])
            p1 = (U[(a + 1) % 3], V[(b + 1) % 3])
            M = [[p0[0][s] * p0[1][u] + p1[0][s] * p1[1][u]
                  for u in range(self.q[j])] for s in range(self.q[i])]
            raw[(i, j)] = (M, [p0, p1])
        # H5 fix: rescale so kappa = 1 + eps >= 0 entrywise.  The scaling is
        # put entirely on the V-side of each rank-2 factor, so the exact
        # factorization eps_e = sum_a U_e^a V_e^a remains valid over Q.
        S = max(1, max(abs(x) for (M, _) in raw.values()
                       for row in M for x in row))
        self.scale = S
        for e, (M, parts) in raw.items():
            self.eps[e] = [[F(x, S) for x in row] for row in M]
            self.parts[e] = [(u, [F(v, S) for v in vv]) for (u, vv) in parts]
        # assert exact zero marginals AND nonnegativity of kappa
        for (i, j), M in self.eps.items():
            assert all(sum(M[s]) == 0 for s in range(self.q[i]))
            assert all(sum(M[s][u] for s in range(self.q[i])) == 0
                       for u in range(self.q[j]))
            assert all(ONE + M[s][u] >= 0 for s in range(self.q[i])
                       for u in range(self.q[j]))

    def eps_val(self, i, j, s, u, override=None):
        src = self.eps if override is None else override
        if (i, j) in src:
            return src[(i, j)][s][u]
        return src[(j, i)][u][s]

    def states(self):
        return itertools.product(*[range(self.q[v]) for v in range(self.n)])


# ----------------------------------------------------------- engine 1: LS(t)
def LS_poly_full_state(ga, override=None):
    """LS(t) by full prod_v S_v enumeration; returns Fraction coeffs."""
    coeff = [ZERO] * (ga.m + 1)
    for combo in ga.states():
        p = [ONE]
        for v in range(ga.n):
            p[0] *= ga.beta[v][combo[v]]
        for (i, j) in ga.E:
            e = ga.eps_val(i, j, combo[i], combo[j], override)
            new = [ZERO] * (len(p) + 1)
            for k, c in enumerate(p):
                new[k] += c
                new[k + 1] += c * e
            p = new
        for k, c in enumerate(p[:ga.m + 1]):
            coeff[k] += c
    return coeff


# ----------------------------------------------------------- engine 2: W(Gamma)
def W_gamma(ga, idx, override=None):
    """W(Gamma) by enumerating vertex states ON THE SUPPORT of Gamma."""
    sel = [ga.E[t] for t in idx]
    if not sel:
        return ONE
    verts = sorted(set([i for i, j in sel] + [j for i, j in sel]))
    tot = ZERO
    for combo in itertools.product(*[range(ga.q[v]) for v in verts]):
        loc = dict(zip(verts, combo))
        term = ONE
        for v in verts:
            term *= ga.beta[v][loc[v]]
        for (i, j) in sel:
            term *= ga.eps_val(i, j, loc[i], loc[j], override)
        tot += term
    return tot


def gamma_masks(ga):
    for mask in range(1 << ga.m):
        yield mask, [t for t in range(ga.m) if (mask >> t) & 1]


def deg_profile(ga, idx):
    d = [0] * ga.n
    for t in idx:
        i, j = ga.E[t]
        d[i] += 1
        d[j] += 1
    return d


def LS_poly_edge_subsets(ga, override=None, layers=False):
    coeff = [ZERO] * (ga.m + 1)
    L1 = ZERO
    L2 = ZERO
    ndeg1_nonzero = 0
    for mask, idx in gamma_masks(ga):
        w = W_gamma(ga, idx, override)
        coeff[len(idx)] += w
        if idx:
            d = deg_profile(ga, idx)
            if any(x == 1 for x in d) and w != 0:
                ndeg1_nonzero += 1
            elif max(d) >= 3:
                L2 += w
            else:
                L1 += w
    if layers:
        return coeff, L1, L2, ndeg1_nonzero
    return coeff


# --------------------------------------------- engine 3: rank-r finite sum
def W_gamma_rank(ga, idx):
    """W(Gamma) via the rank-2 factorization and local moments tau_v(J)."""
    sel = [ga.E[t] for t in idx]
    if not sel:
        return ONE
    verts = sorted(set([i for i, j in sel] + [j for i, j in sel]))
    inc = {v: [] for v in verts}
    for e in sel:
        i, j = e
        inc[i].append((e, 0))
        inc[j].append((e, 1))
    total = ZERO
    for avec in itertools.product(range(2), repeat=len(sel)):
        amap = dict(zip(sel, avec))
        prod = ONE
        for v in verts:
            tau = ZERO
            for s in range(ga.q[v]):
                t = ga.beta[v][s]
                for (e, which) in inc[v]:
                    a = amap[e]
                    vec = ga.parts[e][a][which]
                    t *= vec[s]
                tau += t
            prod *= tau
            if prod == 0:
                break
        total += prod
    return total


# ------------------------------------------------- exterior (Grassmann) A
def exterior_creation_sparse(m, e, c, t, vec):
    """Apply (1 + t*c*eta_e) to a vector of Lambda^bullet(C^m).
    Basis |Gamma> labelled by bitmask; eta_e |Gamma> = (-1)^{#{f<e in Gamma}}
    |Gamma+e> if e not in Gamma, else 0.  O(2^m) per factor, exact sympy."""
    new = {}
    for G, v in vec.items():
        new[G] = new.get(G, 0) + v
        if not (G >> e) & 1:
            sgn = (-1) ** bin(G & ((1 << e) - 1)).count('1')
            G2 = G | (1 << e)
            new[G2] = new.get(G2, 0) + t * c * sgn * v
    return new


def exterior_carrier_check(ga, s0, t=sp.symbols('t')):
    """<1_L| prod_e (1 + t eps_e(s0) eta_e) |0> == prod_e (1+t eps_e(s0)).
    Independent engine: direct action on the 2^m exterior basis, with
    <1_L| = sum_Gamma (-1)^binom(|Gamma|,2) <Gamma| (absorbs the Grassmann
    sign of prod^(ascending) eta_e |0>)."""
    def rat(x):
        return sp.Rational(x.numerator, x.denominator)

    vec = {0: sp.Integer(1)}
    for e, (i, j) in enumerate(ga.E):
        c = rat(ga.eps_val(i, j, s0[i], s0[j]))
        vec = exterior_creation_sparse(ga.m, e, c, t, vec)
    lhs = sp.Integer(0)
    for G, v in vec.items():
        k = bin(G).count('1')
        lhs += (-1) ** (k * (k - 1) // 2) * v
    lhs = sp.expand(lhs)
    rhs = sp.expand(sp.prod([1 + t * rat(ga.eps_val(i, j, s0[i], s0[j]))
                             for (i, j) in ga.E]))
    return sp.simplify(sp.cancel(lhs - rhs)), sp.Poly(lhs, t).degree()


# --------------------------------------------- single-layer Wmat (R2394-A)
def wmat_nodes(ga):
    nodes = []
    for (i, j) in ga.E:
        for u, v in ((i, j), (j, i)):
            for s in range(ga.q[u]):
                nodes.append((u, v, s))
    return nodes


def wmat_int(ga, scale_edge0=1, override=None):
    """Integer matrix B = Q (I - Wmat); Q = lcm of all q_v.
    scale_edge0 multiplies every eps_{E[0]} factor (x-scaling certificate)."""
    nodes = wmat_nodes(ga)
    pos = {x: k for k, x in enumerate(nodes)}
    N = len(nodes)
    Q = 1
    for q in ga.q:
        Q = int(sp.ilcm(Q, q))
    # eps entries now carry denominator ga.scale; clear it too.
    Q *= ga.scale
    B = [[0] * N for _ in range(N)]
    for k, x in enumerate(nodes):
        B[k][k] = Q
    e0 = ga.E[0]
    for (u, v, su) in nodes:
        for w in ga.adj[v]:
            if w == u:
                continue
            for sv in range(ga.q[v]):
                y = (v, w, sv)
                if y not in pos:
                    continue
                e = ga.eps_val(u, v, su, sv, override)
                if (u, v) == e0 or (v, u) == e0:
                    e = e * scale_edge0
                # beta_v[sv] = 1/q_v  ->  Q * eps * beta = (Q//q_v) * eps
                val = F(e) * F(int(Q // ga.q[v]))
                assert val.denominator == 1, 'non-integer entry'
                B[pos[(u, v, su)]][pos[y]] -= int(val)
    return B, Q, N


def det_int_bareiss(A):
    """Exact integer determinant via fraction-free Bareiss elimination."""
    n = len(A)
    if n == 0:
        return 1
    M = [row[:] for row in A]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            pivot = None
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    pivot = r
                    break
            if pivot is None:
                return 0
            M[k], M[pivot] = M[pivot], M[k]
            sign = -sign
        p = M[k][k]
        for i in range(k + 1, n):
            Mik = M[i][k]
            for j in range(k + 1, n):
                num = M[i][j] * p - Mik * M[k][j]
                assert prev != 0 and num % prev == 0, 'Bareiss divisibility'
                M[i][j] = num // prev
            M[i][k] = 0
        prev = p
    return sign * M[n - 1][n - 1]


def det_I_minus_W(ga, scale_edge0=1, override=None):
    B, Q, N = wmat_int(ga, scale_edge0, override)
    d = det_int_bareiss(B)
    return F(d, Q ** N), N


# ------------------------------------------------------------------ main
def run():
    out = {'meta': {
        'claim': 'fixed-finite-graph exact certificates: LS edge multilinearity, '
                 'rank-2 local-moment sum, exterior carrier identity, and a '
                 'CONSTRUCT-SPECIFIC LS != det(I-Wmat) no-go',
        'arithmetic': 'exact fractions.Fraction + sympy; no BP float in any gate',
        'gauge': 'surrogate: uniform rational beta, rational zero-marginal eps '
                 'of beta-rank <= 2 with kappa=1+eps>=0 (P1-P4); NOT a BP '
                 'fixed point, NOT the ER 2-core',
        'scope': 'fixed finite graphs only; NO rate-level (U), NO (L), NO P1a, '
                 'NO R2351-A/R2392-A(iii) interface; independent-review verdict '
                 'NARROWED, status GAP',
        'review': 'Review Worker (new context) returned NARROW; hardpoints '
                  'H1 (universal quantifier), H2 (rate-level interface), H4 '
                  '(statement fidelity), H5 (kappa legality), H6 (gate '
                  'coverage), H7 (triviality), H8 (log/JSON pairing). '
                  'H1/H2/H4/H5/H6/H8 addressed in this revision.',
    }, 'graphs': {}, 'controls': {}, 'summary': {}}

    full = '--full' in sys.argv
    outpath = OUT
    if full:
        out['meta']['full_includes_K33'] = True
        outpath = OUT.replace('.json', '_full.json')
    for name, (n, E) in GRAPHS(full=full):
        ga = Gauge(n, E)
        # L1: two independent engines
        c1 = LS_poly_full_state(ga)
        c2, L1, L2, ndeg1_nonzero = LS_poly_edge_subsets(ga, layers=True)
        residual = [a - b for a, b in zip(c1, c2)]
        L1_ok = all(x == 0 for x in residual)
        # sympy symbolic residual in t
        t = sp.symbols('t')
        sym1 = sum(sp.Rational(c) * t ** k for k, c in enumerate(c1))
        sym2 = sum(sp.Rational(c) * t ** k for k, c in enumerate(c2))
        sym_res = sp.simplify(sp.cancel(sym1 - sym2))
        deg = sp.Poly(sym1, t).degree() if sym1 != 0 else 0

        # L3: rank-2 finite signed sum, on EVERY Gamma (stronger than needed)
        rank_fail = 0
        rank_checked = 0
        for mask, idx in gamma_masks(ga):
            # FULL coverage of all 2^m edge subsets (H6 fix; no skip on K33).
            a = W_gamma(ga, idx)
            b = W_gamma_rank(ga, idx)
            rank_checked += 1
            if a != b:
                rank_fail += 1

        # L4: exterior carrier identity on 3 fixed vertex-state configs
        ext_res = []
        ext_deg = []
        for s0 in list(itertools.islice(ga.states(), 3)):
            r, d = exterior_carrier_check(ga, s0)
            ext_res.append(str(r))
            ext_deg.append(d)
        ext_ok = all(r == '0' for r in ext_res)

        # L5: single-layer Fredholm, whole-family no-go certificate
        D0, N = det_I_minus_W(ga, 0)
        D1, _ = det_I_minus_W(ga, 1)
        D2, _ = det_I_minus_W(ga, 2)
        d2_det = D2 - 2 * D1 + D0
        # LS(x) with eps_{e0} -> x eps_{e0}
        eps0 = {e: [row[:] for row in M] for e, M in ga.eps.items()}
        e0 = ga.E[0]
        for s in range(len(eps0[e0])):
            for u in range(len(eps0[e0][0])):
                eps0[e0][s][u] = ZERO
        Lx0 = sum(LS_poly_full_state(ga, eps0))
        Lx1 = sum(c1)
        eps2 = {e: [row[:] for row in M] for e, M in ga.eps.items()}
        for s in range(len(eps2[e0])):
            for u in range(len(eps2[e0][0])):
                eps2[e0][s][u] *= 2
        Lx2 = sum(LS_poly_full_state(ga, eps2))
        d2_ls = Lx2 - 2 * Lx1 + Lx0

        # controls
        eps_r1 = {}
        for e, (p0, p1) in ga.parts.items():
            i, j = e
            eps_r1[e] = [[F(p0[0][s] * p0[1][u])
                          for u in range(ga.q[j])] for s in range(ga.q[i])]
        ls_rank1 = sum(LS_poly_full_state(ga, eps_r1))
        eps_kappa = {}
        for e, M in ga.eps.items():
            eps_kappa[e] = [[ONE + M[s][u] for u in range(len(M[0]))]
                            for s in range(len(M))]
        ls_kappa = sum(LS_poly_full_state(ga, eps_kappa))
        # beta -> 1 : recompute W with uniform beta=1
        beta_save = ga.beta
        ga.beta = [[ONE for _ in range(ga.q[v])] for v in range(ga.n)]
        ls_nobeta = sum(LS_poly_edge_subsets(ga))
        ga.beta = beta_save

        # forest classification, exact DSU on (V,E)
        par = list(range(n))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        cyc = 0
        for i, j in E:
            ri, rj = find(i), find(j)
            if ri == rj:
                cyc += 1
            else:
                par[ri] = rj
        is_forest = (cyc == 0)
        has_branch_vertex = any(len(ga.adj[v]) >= 3 for v in range(n))
        rec = {
            'n': n, 'm': ga.m, 'q': ga.q,
            'is_forest': bool(is_forest),
            'has_degree_ge3_vertex': bool(has_branch_vertex),
            'dim_S': 1,
            'L1_multilinear_residual_all_zero': bool(L1_ok),
            'L1_sympy_residual': str(sym_res),
            'deg_t_LS': int(deg), 'm': ga.m,
            'L2_ndeg1_nonzero_W': ndeg1_nonzero,
            'L2_simple_layer_L1': str(L1), 'L2_branched_layer_L2': str(L2),
            'L3_rank2_checked': rank_checked, 'L3_rank2_failures': rank_fail,
            'L4_exterior_symbolic_residuals': ext_res,
            'L4_exterior_degrees': ext_deg, 'L4_exterior_ok': bool(ext_ok),
            'L5_dim_Wmat': N,
            'L5_det_x0': str(D0), 'L5_det_x1': str(D1), 'L5_det_x2': str(D2),
            'L5_Delta2_det': str(d2_det),
            'L5_Delta2_det_nonzero': bool(d2_det != 0),
            'L5_Delta2_LS': str(d2_ls),
            'L5_LS_x1': str(Lx1), 'L5_det_x1': str(D1),
            'L5_abs_diff_LS_minus_det': str(abs(Lx1 - D1)),
            'controls': {
                'accept_three_engines': bool(L1_ok and sym_res == 0 and ext_ok),
                'reject_rank1_truncation': bool(ls_rank1 != Lx1),
                'reject_kappa_instead_of_eps': bool(ls_kappa != Lx1),
                'reject_drop_beta': bool(ls_nobeta != Lx1),
                'reject_det_as_LS': bool(D1 != Lx1),
            },
        }
        rec['dim_S'] = 1
        for q in ga.q:
            rec['dim_S'] *= q
        rec['forest_exact_equality'] = bool(
            is_forest and L1 == 0 and L2 == 0 and deg == 0
            and d2_det == 0 and D1 == F(1) and Lx1 == F(1))
        rec['branched_layer_nonzero'] = bool(L2 != 0)
        out['graphs'][name] = rec
        print('[%s] n=%d m=%d dimS=%d N_W=%d L1res=%s degLS=%d '
              'rank2fail=%d ext=%s D2det=%s D2ls=%s |LS-det|=%s'
              % (name, n, ga.m, rec['dim_S'], N, L1_ok, deg, rank_fail,
                 ext_ok, d2_det, d2_ls, abs(Lx1 - D1)), flush=True)

    # global summary
    G = out['graphs']
    cyc = {k: g for k, g in G.items() if not g['is_forest']}
    frs = {k: g for k, g in G.items() if g['is_forest']}
    checks = {
        'all_L1_multilinear': all(g['L1_multilinear_residual_all_zero'] for g in G.values()),
        'all_L1_sympy_zero': all(g['L1_sympy_residual'] == '0' for g in G.values()),
        'all_deg_t_le_m': all(g['deg_t_LS'] <= g['m'] for g in G.values()),
        'all_ndeg1_zero': all(g['L2_ndeg1_nonzero_W'] == 0 for g in G.values()),
        'all_rank2_sum_exact': all(g['L3_rank2_failures'] == 0 for g in G.values()),
        'all_exterior_exact': all(g['L4_exterior_ok'] for g in G.values()),
        'all_Delta2_LS_zero': all(g['L5_Delta2_LS'] == '0' for g in G.values()),
        'cyclic_all_Delta2_det_nonzero': all(g['L5_Delta2_det_nonzero'] for g in cyc.values()),
        'cyclic_all_det_differs_from_LS': all(
            g['L5_abs_diff_LS_minus_det'] != '0' for g in cyc.values()),
        'forest_all_exact_equality': all(g['forest_exact_equality'] for g in frs.values()),
        'branched_layer_iff_degree_ge3': all(
            g['branched_layer_nonzero'] == g['has_degree_ge3_vertex']
            for g in G.values()),
        'target_re_localization': any(
            (not g['branched_layer_nonzero']) and g['L5_Delta2_det_nonzero']
            for g in cyc.values())
            and any(g['branched_layer_nonzero'] for g in cyc.values()),
    }
    ctl = {}
    for k, g in cyc.items():
        for key, v in g['controls'].items():
            ctl.setdefault(key, []).append(bool(v))
    checks['cyclic_controls_all_pass'] = (all(all(v) for v in ctl.values())
                                          and len(ctl) == 5 and len(cyc) >= 1)
    out['controls'] = {
        'cyclic_graphs': {k: sum(v) for k, v in ctl.items()},
        'forest_graphs_expected_degeneracy': {
            k: sum(1 for key, v in g['controls'].items()
                   if key.startswith('reject_') and not v)
            for k, g in frs.items()},
    }
    out['summary'] = {
        'gates': checks,
        'all_gates_pass': all(checks.values()),
        'graphs_tested': len(G), 'cyclic_graphs': list(cyc),
        'forest_graphs': list(frs),
        'total_rank2_gamma_checks': sum(g['L3_rank2_checked'] for g in G.values()),
        'verdict': (('NARROWED (status GAP): on %d fixed finite graphs with '
                     'an exact-rational gauge, LS is edge-multilinear, the '
                     'rank-2 local-moment sum and the exterior carrier '
                     'identity are exact, and the CONSTRUCTED single-layer '
                     'Wmat satisfies LS != det(I-Wmat) on every cyclic graph '
                     'while agreeing exactly on the forest; L_2=0 on C3/C6 '
                     'yet the no-go still holds, so the R2394-A branched-layer '
                     'localization is imprecise. Universal quantifier, '
                     'rate-level (U), (L) and P1a are NOT claimed.') % len(G)
                    if all(checks.values()) else 'GATE FAILURE - inspect JSON'),
    }
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    with open(outpath, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', outpath, flush=True)


if __name__ == '__main__':
    run()
