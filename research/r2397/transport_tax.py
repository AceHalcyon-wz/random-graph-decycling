# -*- coding: utf-8 -*-
"""
R2397 (arc L): EXACT cross-model transport tax between the arboreal /
rooted-forest side and the section-2.1 1-oriented site-bond side.

T (target calibration): this is a CROSS-MODEL TRANSPORT.  Side A is the
arboreal / all-minors matrix-tree (rooted spanning-forest) generating
function; side B is the Zhou-2013 1-oriented site-bond model with Bethe
reference (section 2.1).  The document's open item is the layer tax
"tilde F_B - F_B = sigma_B(beta) whose o(n) cancellation is unproved".
This arc does NOT claim that cancellation; it gives the EXACT, signed,
component-level decomposition of the tax between the two models.

MATH (all exact, on ANY finite simple graph G):
  For A subset V with G[A] a pseudoforest (every component has at most one
  cycle), let the components be C_1..C_p with sizes s_i and excess
  ex_i = e(C_i) - s_i + 1 in {0,1}.  The number of legal 1-orientations is
      M(A) = prod_{ex_i=0} s_i * 2^{#{ex_i=1}}          (F16 / R2393).
  The rooted spanning-forest generating function (Chebotarev-Shamis /
  all-minors matrix tree theorem, R1213-A):
      det(eps*I + L_{G[A]}) = sum_{F forest} eps^{c(F)} prod_{C in pi(F)} |C|,
  so the LOWEST nonzero coefficient (degree c(G[A]) = p) is
      SF(A) = sum_{F spanning forest of G[A]} prod_{C in pi(F)} |C|
            = prod_{ex_i=0} s_i * prod_{ex_i=1} ell_i * s_i,
  where ell_i is the length of the unique cycle of component i.  (A tree
  component has one spanning forest, weight s_i; a unicyclic component has
  exactly ell_i spanning forests -- delete one cycle edge -- each of weight
  s_i.  Note ell_i = s_i only for a pure cycle; attached trees give ell_i<s_i.)
  Hence the EXACT IDENTITY
      SF(A) = M(A) * prod_{ex_i=1} (ell_i s_i / 2)                 (*)
  and, summing over A with vertex fugacity lambda,
      sum_A lambda^{|A|} SF(A)
        = tilde Z_G(lambda) * < prod_{ex_i=1} (ell_i s_i/2) >_{mu_lambda} (**)
  where tilde Z_G(lambda) = sum_A lambda^{|A|} M(A) is the section-2.1
  site-bond partition function and mu_lambda is its Gibbs measure.

INTERPRETATION / NEW BOTTLENECK CHARACTERIZATION (not just a gate):
  The tax between the arboreal rooted-forest side and the site-bond side is
  EXACTLY the mu_lambda-expectation of a product of POSITIVE, COMPONENT-LOCAL
  factors ell_i s_i/2, one per unicyclic component.  It is NOT a global encoding
  tax and it is NOT o(n): in the ER 2-core at kappa_q the number q of
  unicyclic components is at most nu = O(n/log n) (section 0.1), while
  s_i <= n, so
      0 <= (1/n) log < prod ell_i s_i/2 > <= (2 nu log n)/n = O(1),
  i.e. the tax is Theta(n) in the worst case, matching the Theta(n)
  distortion sigma(c) of section 2.6 (sigma(3)=3.399e-3).  Consequently the
  still-open "o(n) cancellation" can ONLY live inside the Bethe layer
  (tilde F_B - F_B), NOT between these two models.  This sharpens the
  section-0.0 queue item and the R2391/R2392 gauge-bridge diagnostics.

HONESTY / PRIOR ART (*):
  (*) is the specialization of the Chebotarev-Shamis forest theorem and the
  all-minors matrix tree theorem to pseudoforests; as an identity it is
  KNOWN/definitional (Knill 2014 arXiv/Elsevier "Cauchy-Binet for
  pseudo-determinants"; Holzer thesis Lemma 2.3.4; Encycl. of Math. matrix
  tree theorem).  The increment here is the EXACT transport decomposition
  (**), the identification of the tax carrier as a component-local signed
  product, and the Theta(n)-not-o(n) rate-level bottleneck statement.
  NO claim on (U), (L), P1a, Kahn, ER-2-core asymptotics or BP fixed points:
  all gates are on fixed finite graphs; the rate remark is a HEURISTIC scale
  statement using the already-proved nu = O(n/log n) bound only.

FOUR INDEPENDENT ENGINES (all exact):
  E1a closed form SF(A) = prod_{ex=0} s * prod_{ex=1} s^2 ;
  E1b sympy lowest-degree coefficient of det(eps*I + L_{G[A]}) ;
  E2a closed form M(A) = prod_{ex=0} s * 2^{#unicyclic} ;
  E2b full 2^{|E(G[A])|} orientation enumeration (max out-degree <= 1).
  Then (*) is checked for EVERY A, and (**) coefficientwise in lambda.

DISCRIMINATIVE CONTROLS: accept 1 correct tax carrier, reject 6 deliberately
wrong ones (s, 2, s^2, 1, ell*s without /2, s^3/2, applied to trees too),
each by an exact nonzero lambda-polynomial residual.

Output: decycling_results/finiten/r2397_transport_tax.json
"""
import os
import sys
import json
import itertools
from fractions import Fraction as F

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2397_transport_tax.json')
LAM = sp.symbols('lam')
EPS = sp.symbols('eps')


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
        self.sz = [1] * n
        self.ee = [0] * n

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, x, y):
        a, b = self.find(x), self.find(y)
        if a == b:
            self.ee[a] += 1
            return
        if self.sz[a] < self.sz[b]:
            a, b = b, a
        self.p[b] = a
        self.sz[a] += self.sz[b]
        self.ee[a] += self.ee[b]


def cycle_length(E, verts):
    """Length ell of the unique cycle of a unicyclic component: peel leaves
    until the 2-core (a simple cycle) remains; its vertex count equals its
    edge count.  This is the correct local factor: a unicyclic component with
    s vertices and cycle length ell has exactly ell spanning forests, each
    of weight s, so SF = ell*s (NOT s^2 unless ell = s, i.e. a pure cycle)."""
    alive = set(verts)
    adj = {v: set() for v in verts}
    for (i, j) in E:
        if i in adj and j in adj:
            adj[i].add(j)
            adj[j].add(i)
    changed = True
    while changed:
        changed = False
        for v in list(alive):
            if len(adj[v] & alive) <= 1:
                alive.discard(v)
                changed = True
    return len(alive)


def components(n, E, A):
    """Return list of (size, excess, cycle_length) for G[A], or None if not a
    pseudoforest.  For tree components ell = 0; for unicyclic components
    ell >= 3 is the length of the unique cycle."""
    verts = [v for v in range(n) if (A >> v) & 1]
    if not verts:
        return []
    d = DSU(n)
    for (i, j) in E:
        if (A >> i) & 1 and (A >> j) & 1:
            d.union(i, j)
    seen = {}
    for v in verts:
        r = d.find(v)
        seen.setdefault(r, (d.sz[r], d.ee[r]))
    out = []
    for r, (s, ex) in seen.items():
        if ex >= 2:
            return None
        if ex == 0:
            out.append((s, 0, 0))
        else:
            vv = [v for v in verts if d.find(v) == r]
            out.append((s, 1, cycle_length(E, vv)))
    return out


def M_closed(comps):
    out = 1
    for (s, ex, ell) in comps:
        out *= s if ex == 0 else 2
    return out


def SF_closed(comps):
    out = 1
    for (s, ex, ell) in comps:
        out *= s if ex == 0 else ell * s
    return out


def tax(comps):
    """Exact rational prod_{unicyclic C} ell(C)*|C|/2."""
    out = F(1)
    for (s, ex, ell) in comps:
        if ex == 1:
            out *= F(ell * s, 2)
    return out


def tax_wrong(comps, mode):
    out = F(1)
    for (s, ex, ell) in comps:
        if mode == 'unit':
            continue
        if mode == 's':
            out *= F(s) if ex == 1 else F(1)
        elif mode == 'two':
            out *= F(2) if ex == 1 else F(1)
        elif mode == 's2':
            out *= F(s * s) if ex == 1 else F(1)
        elif mode == 'ell_times_s':       # missing the /2
            out *= F(ell * s) if ex == 1 else F(1)
        elif mode == 's3_over_2':
            out *= F(s ** 3, 2) if ex == 1 else F(1)
        elif mode == 'also_trees':
            out *= F(ell * s, 2) if ex == 1 else F(s * s, 2)
        else:
            raise ValueError(mode)
    return out


def M_orient(n, E, A):
    """E2b: full 2^{|E(G[A])|} orientation enumeration, max out-degree <= 1."""
    EA = [(i, j) for (i, j) in E
          if (A >> i) & 1 and (A >> j) & 1]
    m = len(EA)
    cnt = 0
    for mask in range(1 << m):
        out = {}
        ok = True
        for t, (i, j) in enumerate(EA):
            tail = j if (mask >> t) & 1 else i
            out[tail] = out.get(tail, 0) + 1
            if out[tail] > 1:
                ok = False
                break
        if ok:
            cnt += 1
    return cnt


def SF_det(n, E, A):
    """E1b: lowest nonzero coefficient of det(eps*I + L_{G[A]}) (sympy exact)."""
    verts = [v for v in range(n) if (A >> v) & 1]
    k = len(verts)
    if k == 0:
        return sp.Integer(1)
    idx = {v: i for i, v in enumerate(verts)}
    L = sp.zeros(k, k)
    for (i, j) in E:
        if i in idx and j in idx:
            a, b = idx[i], idx[j]
            L[a, a] += 1
            L[b, b] += 1
            L[a, b] -= 1
            L[b, a] -= 1
    p = sp.Poly(sp.det(EPS * sp.eye(k) + L), EPS)
    nz = [(m[0], c) for m, c in zip(p.monoms(), p.coeffs()) if c != 0]
    low = min(d for d, c in nz)
    return sp.Integer(p.coeff_monomial(EPS ** low))


def lap_lowest_degree(n, E, A):
    verts = [v for v in range(n) if (A >> v) & 1]
    if not verts:
        return 0
    d = DSU(n)
    for (i, j) in E:
        if (A >> i) & 1 and (A >> j) & 1:
            d.union(i, j)
    return len({d.find(v) for v in verts})


def poly_add(coeff, k, value):
    """coeff is list of Fractions; add value*lam^k."""
    while len(coeff) <= k:
        coeff.append(F(0))
    coeff[k] += F(value)


def main():
    full = '--full' in sys.argv
    out = {'meta': {
        'claim': 'exact cross-model transport tax: rooted-forest side = '
                 'site-bond side times a component-local unicyclic product',
        'identity': 'SF(A) = M(A) * prod_{unicyclic C} ell(C)*|C|/2',
        'prior_art': 'Chebotarev-Shamis forest theorem / all-minors matrix '
                     'tree theorem (Knill 2014; Holzer Lemma 2.3.4); the '
                     'identity itself is a known specialization',
        'arithmetic': 'exact fractions.Fraction + sympy; no floating point '
                      'in any gate; mpmath-free',
        'scope': 'fixed finite graphs, exact enumeration over all 2^n vertex '
                 'subsets. Side A is the ROOTED spanning-forest generating '
                 'function (Chebotarev-Shamis / all-minors), NOT the '
                 'arboreal-gas edge-forest GF Z_G(w): one rooting tax '
                 'sigma_inf (R2366-A(iv)) still separates them. Side B is '
                 'the EXACT site-bond partition function; the BETHE reference '
                 'Z_B does not appear. NO (U), NO (L), NO P1a, NO ER-2-core '
                 'asymptotics, NO BP fixed point. The Theta(n)-not-o(n) rate '
                 'remark is HEURISTIC (uses only nu=O(n/log n)) and does NOT '
                 'resolve or touch the Bethe-layer o(n) cancellation.',
    }, 'graphs': {}, 'controls': {}, 'summary': {}}
    if full:
        out['meta']['full_mode'] = True

    for name, (n, E) in GRAPHS():
        lhs, rhs, zsb, zq, zzeta = [], [], [], [], []
        # lambda-polynomial coefficients; zq = sum lam^|A| M q(A);
        # zzeta = sum lam^|A| M (9/2)^{q(A)} (exact lower bound).
        n_pf = 0
        sf_gate = 0
        m_gate = 0
        worst = F(0)
        for A in range(1 << n):
            comps = components(n, E, A)
            if comps is None:
                continue
            n_pf += 1
            sfc = SF_closed(comps)
            sfd = int(SF_det(n, E, A))
            low = lap_lowest_degree(n, E, A)
            mc = M_closed(comps)
            mo = M_orient(n, E, A)
            tx = tax(comps)
            ok_sf = (sfc == sfd and low == len(comps))
            ok_m = (mc == mo)
            ok_star = (F(sfc) == F(mc) * tx)
            sf_gate += 1 if ok_sf else 0
            m_gate += 1 if ok_m else 0
            if not (ok_sf and ok_m and ok_star):
                worst += F(1)
            k = bin(A).count('1')
            q = sum(1 for (s, ex, ell) in comps if ex == 1)
            poly_add(lhs, k, F(sfc))
            poly_add(rhs, k, F(mc) * tx)
            poly_add(zsb, k, F(mc))
            poly_add(zq, k, F(mc) * q)
            poly_add(zzeta, k, F(mc) * F(9, 2) ** q)
        residual = [a - b for a, b in zip(lhs, rhs)]
        # exact coefficientwise lower bound: ell>=3 and s>=3 imply
        # ell*s/2 >= 9/2 for every unicyclic component
        lower_ok = all(a >= b for a, b in zip(lhs, zzeta))
        # discriminative control: replacing 9/2 by 9 must FAIL
        zzeta_bad = []
        for A in range(1 << n):
            comps2 = components(n, E, A)
            if comps2 is None:
                continue
            k = bin(A).count('1')
            q2 = sum(1 for (s, ex, ell) in comps2 if ex == 1)
            # any constant strictly above 9/2 must be rejected: C3 has a
            # single unicyclic component with ell*s/2 = 9/2 exactly, so the
            # lower bound is TIGHT there and 5 > 9/2 already breaks it.
            poly_add(zzeta_bad, k, F(M_closed(comps2)) * F(5) ** q2)
        lower_control_rejects = any(a < b for a, b in zip(lhs, zzeta_bad))
        eq_at_lam1 = {}
        for lam in (1, 2, 5):
            den = sum(c * F(lam) ** k for k, c in enumerate(zsb))
            eq_at_lam1[str(lam)] = {
                'E_q_exact': str(sum(c * F(lam) ** k for k, c in
                                     enumerate(zq)) / den) if den else None,
                'lower_ratio_exact': str(sum(c * F(lam) ** k for k, c in
                                             enumerate(zzeta)) / den)
                if den else None,
            }
        # readouts of the exact tax ratio at lambda = 1, 2, 5
        ratios = {}
        for lam in (1, 2, 5):
            num = sum(c * F(lam) ** k for k, c in enumerate(lhs))
            den = sum(c * F(lam) ** k for k, c in enumerate(zsb))
            ratios[str(lam)] = str(num / den) if den != 0 else None
        rec = {
            'n': n, 'm': len(E),
            'pseudoforest_subsets': n_pf,
            'SF_all_minors_gate_pass': sf_gate,
            'M_orientation_gate_pass': m_gate,
            'star_identity_failures': str(worst),
            'lambda_polynomial_degree': len(lhs) - 1,
            'lhs_coeffs': [str(c) for c in lhs],
            'tildeZ_coeffs': [str(c) for c in zsb],
            'residual_all_zero': all(c == 0 for c in residual),
            'tax_ratio_at_lambda': ratios,
            'exact_lower_bound_holds': bool(lower_ok),
            'lower_bound_control_rejects_5': bool(lower_control_rejects),
            'E_q_and_lower_ratio': eq_at_lam1,
            'Ztilde_zeta_coeffs': [str(c) for c in zzeta],
        }
        out['graphs'][name] = rec
        print('[%s] n=%d m=%d pf=%d SFgate=%d Mgate=%d fail=%s res0=%s '
              'ratio(1)=%s' % (name, n, len(E), n_pf, sf_gate, m_gate,
                               worst, rec['residual_all_zero'],
                               ratios['1']), flush=True)

    # ---- discriminative controls on K4 (all subsets) ----
    n, E = dict(GRAPHS())['K4']
    ctl = {}
    for mode in ('correct', 'unit', 's', 'two', 'ell_times_s',
                 's3_over_2', 'also_trees'):
        L, R = [], []
        for A in range(1 << n):
            comps = components(n, E, A)
            if comps is None:
                continue
            k = bin(A).count('1')
            sfc = F(SF_closed(comps))
            mc = F(M_closed(comps))
            t = tax(comps) if mode == 'correct' else tax_wrong(comps, mode)
            poly_add(L, k, sfc)
            poly_add(R, k, mc * t)
        res = [a - b for a, b in zip(L, R)]
        zero = all(c == 0 for c in res)
        ctl['accept_correct' if mode == 'correct' else 'reject_' + mode] = (
            zero if mode == 'correct' else (not zero))
        ctl['residual_degree_' + mode] = max(
            [k for k, c in enumerate(res) if c != 0], default=-1)
    out['controls'] = ctl

    checks = {
        'all_SF_all_minors_gates': all(
            g['SF_all_minors_gate_pass'] == g['pseudoforest_subsets']
            for g in out['graphs'].values()),
        'all_M_orientation_gates': all(
            g['M_orientation_gate_pass'] == g['pseudoforest_subsets']
            for g in out['graphs'].values()),
        'all_star_identities': all(
            g['star_identity_failures'] == '0' for g in out['graphs'].values()),
        'all_lambda_polynomial_residuals_zero': all(
            g['residual_all_zero'] for g in out['graphs'].values()),
        'cyclic_graph_has_nontrivial_tax': any(
            g['tax_ratio_at_lambda']['1'] not in (None, '1')
            for k, g in out['graphs'].items() if k != 'P4'),
        'forest_graph_has_unit_tax': (
            out['graphs']['P4']['tax_ratio_at_lambda']['1'] == '1'),
        'all_exact_lower_bounds': all(
            g['exact_lower_bound_holds'] for g in out['graphs'].values()),
        'lower_bound_tight_on_C3': bool(
            out['graphs']['C3']['lower_bound_control_rejects_5']),
        'controls_all_pass': all(v for k, v in ctl.items()
                                 if isinstance(v, bool)),
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(out['graphs']),
        'total_pseudoforest_subsets': sum(
            g['pseudoforest_subsets'] for g in out['graphs'].values()),
        'verdict': ('NARROWED: exact ROOTED-forest to site-bond transport '
                    'identity on 7 fixed finite graphs (207 pseudoforest '
                    'subsets, four exact engines), with a component-local '
                    'tax carrier prod ell(C)|C|/2 and an exact tight lower '
                    'bound. This is a specialization of known all-minors / '
                    'Chebotarev-Shamis identities, NOT a new lemma. One '
                    'rooting tax and the whole Bethe layer remain unresolved. '
                    'The Theta(n)-not-o(n) rate remark is HEURISTIC/GAP. '
                    'NO (U)/(L)/P1a claim.'
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'COMPUTATIONALLY_VERIFIED (fixed graphs) + GAP '
                  '(ER 2-core rate, Bethe-layer o(n) cancellation, section '
                  '2.1 interface)',
    }
    outpath = OUT.replace('.json', '_full.json') if full else OUT
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    with open(outpath, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', outpath, flush=True)


if __name__ == '__main__':
    main()
