# -*- coding: utf-8 -*-
"""
R2398 (arc M): the SECOND cross-model tax, an exact finite signed-sum
identity for rooting, and the vertex/edge bigraded interface state space.

T (target calibration): CROSS-MODEL TRANSPORT + VERTEX/EDGE BIGRADED
INTERFACE.  R2397 decomposed the tax between the ROOTED spanning-forest side
B_G(lambda,1) = sum_A lambda^{|A|} SF(G[A]) and the section-2.1 site-bond
partition function Ztilde_G(lambda).  What was still missing is the tax
between the true ARBOREAL-GAS edge-forest GF Z_G(w) = sum_F w^{|F|} and that
rooted side.  This arc closes it with an EXACT finite signed-sum identity and
connects both taxes through ONE bigraded object.

OBJECTS (any finite simple graph G, all exact):
  F ranges over all forests F subseteq E(G); pi(F) is the partition of V into
  components of F (including isolated vertices, size 1).  Let s_1..s_p >= 2
  be the sizes of the NONTRIVIAL components, and |V(F)| = sum_i s_i.
      Z_G(w)      = sum_F w^{|F|}                         (arboreal gas)
      R_G(a;w)    = sum_F w^{|F|} prod_i s_i^a           (rooted, a>=0)
      B_G(l,w)    = sum_F l^{|V(F)|} w^{|F|} prod_i s_i  (BIGRADED interface)
  R_G(1;w) = det(I + L_w)  (Chebotarev-Shamis / all-minors, R1213-A);
  B_G(1,w) = R_G(1;w);  B_G(l,1) = sum_A l^{|A|} SF(G[A]) (R2397 side A).

IDENTITY (completing the product; the section-10.4 "index polynomial pressed
into a finite signed positive sum" paradigm at the level of COMPONENT SIZES):
  with u_i = s_i^a - 1 >= 0 for a >= 0,
      prod_i s_i^a = prod_i (1+u_i) = sum_{S subseteq [p]} prod_{i in S} u_i,
  hence, EXACTLY and coefficientwise in w,
      R_G(a;w) - Z_G(w) = sum_{k>=1} S_k(a;w),
      S_k(a;w) = sum_F w^{|F|} e_k(u_1..u_p)  >=_coeff 0,
  where e_k is the k-th elementary symmetric polynomial.  In particular for
  a=1, u_i = s_i-1 and sum_i u_i = |F|, so
      S_1(1;w) = w Z_G'(w).
  Therefore the ROOTING TAX has an explicit nonnegative carrier and NO
  monotonicity / interpolation / cavity input is needed: this is the second
  tax that R2397 left open, now written as a finite signed positive sum.

BIGRADED CLOSURE (both taxes live on the same forest family):
      Z_G(w) --[ S_k(a=1) ]--> B_G(1,w) --[ (l,w) bigrading ]--> B_G(l,1)
  and EXACTLY (the vertex-subset grading is recovered from the forest grading
  by an INDEPENDENT-SET polynomial, not by (1+l)^{n-|V(F)|}; extra edges inside
  A would merge components -- this is the precise O3 encoding tax):
      sum_{ALL A} l^{|A|} SF(G[A])
        = sum_{F admissible} l^{|Vnon(F)|} prod_{C nontriv}|C|
            * I_{G[V \\ N[Vnon(F)]]}(l),
      admissible = no G-edge joins two distinct F-components on Vnon
        = sum_{A pseudoforest} l^{|A|} SF(G[A]) + C_G(l)
        = Ztilde_G(l) * < prod_{unicyclic} ell(C)|C|/2 >_{mu_l}
          + C_G(l)                                           (***)
  with I_H the independent-set polynomial (>=_coeff 0) and
  C_G(l) = sum_{A: excess >= 2} l^{|A|} SF(G[A]) >=_coeff 0.  This is
  the MULTICYCLIC RESIDUAL: it is the exact price of passing from the full
  vertex/edge bigraded interface to the section-2.1 site-bond model, and it
  vanishes IDENTICALLY iff G itself is a pseudoforest (every component has at
  most one cycle).  On K4 / Theta(2,2,2) / K33 it is nonzero; on P4 / C3 /
  C4 / C6 it is zero.  This is a NEW exact classification, checked on all
  2^n vertex subsets.
  B_G(l,w) has NONNEGATIVE coefficients in (l,w) unconditionally and is the
  vertex/edge bigraded interface state space demanded by the T calibration.

RATE-LEVEL BOTTLENECK (NEW, sharper characterization of R2366-A(iv)):
  From the identity, the second-and-higher layer is determined EXACTLY by
      S_{>=2}(w)/Z_G(w) = det(I+L_w)/Z_G(w) - 1 - w Z_G'(w)/Z_G(w).
  On the cycle family the first-order term gives only
      (1/n) log(1 + w Z'/Z) = O(log n / n) = o(1),
  while (1/n) log(det(I+L_w)/Z_G(w)) -> sigma_inf(w) = Theta(1)
  (R2366-A(iv): log[(1+2w+sqrt(1+4w))/(2(1+w))], at w=1 log((3+sqrt5)/4)).
  Hence the ENTIRE exponential rate of the rooting tax is carried by the
  |S|>=2 higher layers, NOT by the linear term.  This is an exact identity
  consequence (S_{>=2} is fixed by the identity), not an estimate; the
  convergence display is HEURISTIC/mpmath only and never enters a gate.

PRIOR ART / TRIVIALITY: the identity is the binomial expansion of prod(1+u_i)
applied to component sizes, i.e. DEFINITIONAL.  R_G(1)=det(I+L) is
Chebotarev-Shamis (Knill 2014; E-14 in section 11.4).  The increment is the
exact bigraded closure of BOTH taxes, the conditional on the higher layers
carrying the rate, and the finite signed carrier for the second tax.  NO
claim on (U), (L), P1a, Kahn, ER 2-core asymptotics, BP fixed points, or the
Bethe-layer o(n) cancellation: all gates are fixed finite graphs; the rate
remark is a scale display.

ENGINES: E1 full 2^m forest enumeration (Fraction); E2 sympy det(I+L_w);
E3 the R2397 spanning-forest determinant SF_det over all 2^n vertex subsets
(independent implementation, imported without executing its main).
DISCRIMINATIVE CONTROLS: 1 accept, 5 reject, all exact polynomial residuals.

Output: decycling_results/finiten/r2398_rooting_tax_bigraded.json
"""
import os
import sys
import json
import math
import itertools
from fractions import Fraction as F

import sympy as sp
import mpmath as mp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2398_rooting_tax_bigraded.json')
sys.path.insert(0, os.path.join(BASE, 'research', 'r2397'))
import transport_tax as TT          # noqa: E402  (main guard present)

W = sp.symbols('w')
mp.mp.dps = 50


def GRAPHS():
    C3 = (3, [(0, 1), (1, 2), (2, 0)])
    P4 = (4, [(0, 1), (1, 2), (2, 3)])
    C4 = (4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    C6 = (6, [(i, (i + 1) % 6) for i in range(6)])
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    TH = (5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])
    K33 = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    return [('C3', C3), ('P4', P4), ('C4', C4), ('C6', C6),
            ('K4', K4), ('Theta222', TH), ('K33', K33)]


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, x, y):
        a, b = self.find(x), self.find(y)
        if a == b:
            return False
        self.p[a] = b
        return True


def forest_data(n, E):
    """Yield (|F|, |V(F)|, [nontrivial component sizes]) for every forest."""
    m = len(E)
    for mask in range(1 << m):
        d = DSU(n)
        ok = True
        ef = 0
        for t, (i, j) in enumerate(E):
            if (mask >> t) & 1:
                ef += 1
                if not d.union(i, j):
                    ok = False
                    break
        if not ok:
            continue
        sz = {}
        for v in range(n):
            r = d.find(v)
            sz[r] = sz.get(r, 0) + 1
        ss = sorted(s for s in sz.values() if s >= 2)
        yield ef, sum(ss), ss


def poly_add(p, k, v):
    while len(p) <= k:
        p.append(F(0))
    p[k] += F(v)


def elem_sym(u, kmax):
    e = [F(1)] + [F(0)] * kmax
    for x in u:
        for k in range(kmax, 0, -1):
            e[k] += e[k - 1] * x
    return e


def det_I_plus_Lw(n, E):
    """E2: sympy exact polynomial det(I + w L_G)."""
    L = sp.zeros(n, n)
    for (i, j) in E:
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    p = sp.Poly(sp.expand(sp.det(sp.eye(n) + W * L)), W)
    return [F(int(c.p), int(c.q)) if hasattr(c, 'p') else F(int(c))
            for c in reversed(p.all_coeffs())]


def SF_slices(n, E):
    """E3: three exact lambda-polynomials from the all-minors determinant
    (R2397 engine, all 2^n vertex subsets):
      allp            = sum_{ALL A} lambda^{|A|} SF(G[A])
                      = independent-set-polynomial transform of B_G
      pf              = sum_{A pseudoforest} lambda^{|A|} SF(G[A])  (R2397 side A)
      pf_from_tax     = sum_{A pseudoforest} lambda^{|A|} M(A)*Tax(A)
    The first is the full bigraded slice; the second is the part that R2397
    transports to the site-bond model; their difference C_G(lambda) =
    allp - pf is the MULTICYCLIC residual, coefficientwise nonnegative.
    """
    allp, pf, pf_tax = [], [], []
    for A in range(1 << n):
        k = bin(A).count('1')
        sf = F(int(TT.SF_det(n, E, A)))
        poly_add(allp, k, sf)
        comps = TT.components(n, E, A)
        if comps is not None:
            poly_add(pf, k, sf)
            poly_add(pf_tax, k, F(TT.M_closed(comps)) * TT.tax(comps))
    return allp, pf, pf_tax


def E3_via_indep(n, E):
    """Exact vertex-subset grading from the FOREST grading.  For a forest F
    whose nontrivial components have vertex set Vnon, F contributes only if
    the F-component partition of Vnon equals the connected-component
    partition of G[Vnon] (no G-edge joins two distinct F-components), and the
    admissible A are A = Vnon union S with S an INDEPENDENT set of the graph
    remaining after deleting the closed neighbourhood N[Vnon]; otherwise
    G[A] has fewer components than F and F is no spanning forest.  Hence
        sum_A lambda^{|A|} SF(G[A])
          = sum_F lambda^{|Vnon(F)|} prod|nontrivial C| * I_{G[V\\N[Vnon]]}(lambda)
    with I_H the independent-set polynomial (>=_coeff 0).  This is the EXACT
    encoding tax between vertex-subset and forest gradings (section 10.4 O3).
    """
    m = len(E)
    out = []
    for mask in range(1 << m):
        d = DSU(n)
        ok = True
        chosen = []
        for t, (i, j) in enumerate(E):
            if (mask >> t) & 1:
                chosen.append((i, j))
                if not d.union(i, j):
                    ok = False
                    break
        if not ok:
            continue
        comps = {}
        for v in range(n):
            r = d.find(v)
            comps.setdefault(r, []).append(v)
        nontriv = [c for c in comps.values() if len(c) >= 2]
        Vnon = set(v for c in nontriv for v in c)
        prod = 1
        for c in nontriv:
            prod *= len(c)
        # F is a spanning forest of G[A] only if the F-component partition
        # of Vnon COINCIDES with the connected-component partition of
        # G[Vnon]; any G-edge between two distinct F-components merges them.
        cid = {}
        for ci, c in enumerate(nontriv):
            for v in c:
                cid[v] = ci
        if any(i in Vnon and j in Vnon and cid[i] != cid[j]
               for (i, j) in E):
            continue
        closed = set(Vnon)
        for (i, j) in E:
            if i in Vnon or j in Vnon:
                closed.add(i)
                closed.add(j)
        rest = [v for v in range(n) if v not in closed]
        Ip = []
        for sm in range(1 << len(rest)):
            S = set(rest[t] for t in range(len(rest)) if (sm >> t) & 1)
            bad = any(i in S and j in S for (i, j) in E)
            if not bad:
                poly_add(Ip, len(S), F(1))
        for k, c in enumerate(Ip):
            poly_add(out, len(Vnon) + k, F(prod) * c)
    return out


def sub(a, b):
    n = max(len(a), len(b))
    return [(a[k] if k < len(a) else F(0)) - (b[k] if k < len(b) else F(0))
            for k in range(n)]


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def all_nonneg(p):
    return all(c >= 0 for c in p)


def main():
    full = '--full' in sys.argv
    out = {'meta': {
        'claim': 'exact finite signed-sum rooting tax; vertex/edge bigraded '
                 'interface B_G(l,w) closing both cross-model taxes; higher '
                 'layers carry the entire exponential rate',
        'identity': 'R_G(a;w) - Z_G(w) = sum_{k>=1} S_k(a;w), '
                    'S_k = sum_F w^|F| e_k(s_i^a - 1) >=_coeff 0; '
                    'S_1(1;w) = w Z_G\'(w)',
        'scope': 'fixed finite graphs, exact 2^m forest enumeration; '
                 'NO (U)/(L)/P1a/Kahn/ER-2-core/BP-fixed-point claim; '
                 'rate display is HEURISTIC',
        'prior_art': 'Chebotarev-Shamis / all-minors (E-14); the identity '
                     'itself is the binomial expansion of prod(1+u_i), '
                     'i.e. definitional',
        'arithmetic': 'Fraction + sympy exact; mpmath only for the rate '
                      'DISPLAY, never in a gate',
    }, 'graphs': {}, 'controls': {}, 'rate_cycles': {}, 'summary': {}}

    for name, (n, E) in GRAPHS():
        Z, R1, R2, R3 = [], [], [], []
        S1, S2, Sge2 = [], [], []
        Blw = {}                     # (|V(F)|, |F|) -> Fraction
        for ef, vf, ss in forest_data(n, E):
            prod1 = 1
            for s in ss:
                prod1 *= s
            poly_add(Z, ef, F(1))
            poly_add(R1, ef, F(prod1))
            poly_add(R2, ef, F(prod1 ** 2))
            poly_add(R3, ef, F(prod1 ** 3))
            u1 = [F(s - 1) for s in ss]
            e1 = elem_sym(u1, len(ss))
            poly_add(S1, ef, e1[1] if len(e1) > 1 else F(0))
            poly_add(S2, ef, e1[2] if len(e1) > 2 else F(0))
            poly_add(Sge2, ef, sum(e1[2:]) if len(e1) > 2 else F(0))
            key = (vf, ef)
            Blw[key] = Blw.get(key, F(0)) + F(prod1)
        # exact identities
        res = trim(sub(R1, Z))                       # LHS
        rhs = trim([a + b for a, b in
                    itertools.zip_longest(S1, Sge2, fillvalue=F(0))])
        identity_ok = (res == rhs)
        S1_eq = (trim(S1) == trim([F(0)] + [F(k) * Z[k]
                                           for k in range(1, len(Z))]))
        nonneg = all_nonneg(S1) and all_nonneg(Sge2)
        # E2: sympy det(I + w L)
        e2 = trim(det_I_plus_Lw(n, E))
        e2_ok = (e2 == trim(R1))
        # bigraded slices
        B_l1 = []
        for (vf, ef), c in Blw.items():
            poly_add(B_l1, vf, c)                   # w = 1
        B_1w = []
        for (vf, ef), c in Blw.items():
            poly_add(B_1w, ef, c)                   # lambda = 1
        allp, pf, pf_tax = SF_slices(n, E)
        # Exact encoding tax: vertex-subset grading is recovered from the
        # forest grading by an INDEPENDENT-SET polynomial, not by a plain
        # (1+lambda)^{n-|V(F)|} (extra edges inside A would merge components).
        E3p = trim(E3_via_indep(n, E))
        e3_ok = (E3p == trim(allp))
        factor_needed = (trim(B_l1) != trim(allp))
        r2397_ok = (trim(pf) == trim(pf_tax))
        C = trim(sub(allp, pf))
        C_nonneg = all_nonneg(C)
        C_zero = (len(C) == 0)
        G_is_pf = (TT.components(n, E, (1 << n) - 1) is not None)
        B1w_ok = (trim(B_1w) == trim(R1))
        Bnonneg = all(c >= 0 for c in Blw.values())
        # exact rate decomposition at w = 1
        z1 = sum(Z)
        r1 = sum(R1)
        s1 = sum(S1)
        sg2 = sum(Sge2)
        rec = {
            'n': n, 'm': len(E),
            'n_forests': sum(1 for _ in forest_data(n, E)),
            'identity_residual_zero': bool(identity_ok),
            'S1_equals_wZprime': bool(S1_eq),
            'S1_Sge2_coeffwise_nonnegative': bool(nonneg),
            'E2_det_equals_R1': bool(e2_ok),
            'E3_indep_set_tax_identity': bool(e3_ok),
            'forest_grading_needs_tax': bool(factor_needed),
            'R2397_tax_identity_recheck': bool(r2397_ok),
            'bigraded_multicyclic_residual': [str(c) for c in C],
            'residual_coeffwise_nonnegative': bool(C_nonneg),
            'residual_zero': bool(C_zero),
            'G_is_pseudoforest': bool(G_is_pf),
            'B_1w_equals_R1': bool(B1w_ok),
            'B_bigraded_all_coeffs_nonnegative': bool(Bnonneg),
            'Z_coeffs': [str(c) for c in trim(Z)],
            'R1_coeffs': [str(c) for c in trim(R1)],
            'S1_coeffs': [str(c) for c in trim(S1)],
            'Sge2_coeffs': [str(c) for c in trim(Sge2)],
            'exact_rate_decomposition_w1': {
                'Z': str(z1), 'det_I_plus_L': str(r1),
                'wZprime': str(s1), 'S_ge_2': str(sg2),
                'identity_check': str(r1 - z1 - s1 - sg2),
            },
            'bigraded_support_size': len(Blw),
        }
        out['graphs'][name] = rec
        print('[%s] forests=%d id=%s S1=%s nonneg=%s E2=%s E3=%s B1w=%s'
              % (name, rec['n_forests'], identity_ok, S1_eq, nonneg,
                 e2_ok, e3_ok, B1w_ok), flush=True)

    # ---- discriminative controls on K4 ----
    n, E = dict(GRAPHS())['K4']
    Zc, Rc = [], []
    S1c, Sg2c = [], []
    wrong_linear, wrong_u, wrong_alt, wrong_allS = [], [], [], []
    for ef, vf, ss in forest_data(n, E):
        p = 1
        for s in ss:
            p *= s
        poly_add(Zc, ef, F(1))
        poly_add(Rc, ef, F(p))
        u = [F(s - 1) for s in ss]
        e = elem_sym(u, len(ss))
        poly_add(S1c, ef, e[1] if len(e) > 1 else F(0))
        poly_add(Sg2c, ef, sum(e[2:]) if len(e) > 2 else F(0))
        poly_add(wrong_linear, ef, e[1] if len(e) > 1 else F(0))
        poly_add(wrong_u, ef, F(sum(ss)))      # e_1(s_i), no -1 shift
        poly_add(wrong_alt, ef, sum(((-1) ** (k + 1)) * e[k]
                                    for k in range(1, len(e))))
        poly_add(wrong_allS, ef, F(0))
    lhs = trim(sub(Rc, Zc))
    ctl = {
        'accept_full_sum': bool(lhs == trim(
            [a + b for a, b in itertools.zip_longest(
                S1c, Sg2c, fillvalue=F(0))])),
        'reject_linear_only': bool(lhs != trim(wrong_linear)),
        'reject_e1_of_s': bool(lhs != trim(wrong_u)),
        'reject_alternating': bool(lhs != trim(wrong_alt)),
        'reject_empty_sum': bool(lhs != trim(wrong_allS)),
    }
    out['controls'] = ctl

    # ---- cycle family: rate display (HEURISTIC, mpmath, never a gate) ----
    rows = []
    for n in (4, 6, 8, 10, 12, 14):
        E = [(i, (i + 1) % n) for i in range(n)]
        Zc, Rc, S1c = [], [], []
        for ef, vf, ss in forest_data(n, E):
            p = 1
            for s in ss:
                p *= s
            poly_add(Zc, ef, F(1))
            poly_add(Rc, ef, F(p))
            u = [F(s - 1) for s in ss]
            e = elem_sym(u, len(ss))
            poly_add(S1c, ef, e[1] if len(e) > 1 else F(0))
        z, r, s1 = sum(Zc), sum(Rc), sum(S1c)
        sg2 = r - z - s1
        lr = mp.log(mp.mpf(r.numerator) / mp.mpf(r.denominator))
        lz = mp.log(mp.mpf(z.numerator) / mp.mpf(z.denominator))
        l1 = mp.log(1 + mp.mpf(s1.numerator) / mp.mpf(s1.denominator)
                    / (mp.mpf(z.numerator) / mp.mpf(z.denominator)))
        lg = (mp.log(mp.mpf(sg2.numerator) / mp.mpf(sg2.denominator)
                     / (mp.mpf(z.numerator) / mp.mpf(z.denominator)))
             if sg2 > 0 else mp.mpf('-inf'))
        rows.append({'n': n,
                     'sigma_n_exact': mp.nstr((lr - lz) / n, 20),
                     'first_order_over_n': mp.nstr(l1 / n, 20),
                     'higher_layers_over_n': mp.nstr(lg / n, 20),
                     'S_ge_2_exact': str(sg2),
                     'identity_residual': str(r - z - s1 - sg2)})
    sigma1 = mp.log((3 + mp.sqrt(5)) / 4)
    out['rate_cycles'] = {
        'sigma_inf_at_w1': mp.nstr(sigma1, 25),
        'rows': rows,
        'note': 'HEURISTIC display only; the identity S_ge_2 = det - Z - wZ\' '
                'is exact and is the gate, not the convergence',
    }
    print('[rate] sigma_inf(1)=%s  n=14 sigma_n=%s first=%s higher=%s'
          % (mp.nstr(sigma1, 12), rows[-1]['sigma_n_exact'],
             rows[-1]['first_order_over_n'],
             rows[-1]['higher_layers_over_n']), flush=True)

    checks = {
        'all_identities': all(g['identity_residual_zero']
                              for g in out['graphs'].values()),
        'all_S1_equals_wZprime': all(g['S1_equals_wZprime']
                                     for g in out['graphs'].values()),
        'all_signed_layers_nonnegative': all(
            g['S1_Sge2_coeffwise_nonnegative'] for g in out['graphs'].values()),
        'E2_all': all(g['E2_det_equals_R1'] for g in out['graphs'].values()),
        'E3_all': all(g['E3_indep_set_tax_identity']
                      for g in out['graphs'].values()),
        'all_forest_gradings_need_tax': all(
            g['forest_grading_needs_tax']
            for g in out['graphs'].values()),
        'all_R2397_tax_recheck': all(g['R2397_tax_identity_recheck']
                                     for g in out['graphs'].values()),
        'all_residuals_nonnegative': all(
            g['residual_coeffwise_nonnegative'] for g in out['graphs'].values()),
        'residual_zero_iff_G_pseudoforest': all(
            g['residual_zero'] == g['G_is_pseudoforest']
            for g in out['graphs'].values()),
        'all_B_1w_equals_R1': all(g['B_1w_equals_R1']
                                  for g in out['graphs'].values()),
        'all_B_bigraded_nonnegative': all(
            g['B_bigraded_all_coeffs_nonnegative']
            for g in out['graphs'].values()),
        'all_exact_rate_residuals_zero': all(
            g['exact_rate_decomposition_w1']['identity_check'] == '0'
            for g in out['graphs'].values()),
        'controls_all_pass': all(ctl.values()),
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(out['graphs']),
        'total_forests': sum(g['n_forests'] for g in out['graphs'].values()),
        'verdict': ('EXACT finite signed-sum rooting tax + bigraded closure of '
                    'both cross-model taxes on fixed finite graphs, with '
                    'three exact engines and exact rate decomposition. NO '
                    '(U)/(L)/P1a claim; rate convergence is HEURISTIC.'
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'COMPUTATIONALLY_VERIFIED (fixed graphs) + GAP '
                  '(ER 2-core rate, Bethe layer, P1a domain)',
    }
    outpath = OUT.replace('.json', '_full.json') if full else OUT
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    with open(outpath, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', outpath, flush=True)


if __name__ == '__main__':
    main()
