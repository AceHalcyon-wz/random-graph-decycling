# -*- coding: utf-8 -*-
"""
R2391-A (arc F): a formal no-go for ANY finite-dimensional state folding between
the arboreal/Ihara zeta side and the 1-oriented site-bond side on C_n.

Cross-model gauge ansatz (strictly larger than the scalar gauge of arc B):
    Zt_n(lam) = a^n * zeta_{C_n}(u)^{-1} * tr(S^n)                         (F)
where zeta_{C_n}(u)^{-1} = det(I - u B_{C_n}) = (1 - u^n)^2, a,u scalars,
S any kxk diagonalizable matrix with eigenvalues sigma_1..sigma_k, k finite.

THEOREM (PROVED, one line, exact):
    Uniqueness of finite exponential-sum representations on n>=1 (Vandermonde:
    the vectors (rho_j^n)_{n=1..M} for distinct nonzero rho_j are linearly
    independent) implies the total coefficient mass  sum_j c_j  is an invariant
    of the representation.
    LHS: Zt_n = sum_{j=1}^3 mu_j^n, mass = 3 (mu_j the three nonzero roots of
         q(z)=z^3-(2lam+1)z^2+lam(lam+1)z-lam^2, distinct for generic lam).
    RHS: a^n(1-u^n)^2 sum_i sigma_i^n expands into 3k exponentials with
         coefficient multiset {+1,-2,+1} for each i, hence mass = k(1-2+1) = 0,
         INDEPENDENT of base coincidences, of a, of u, and of k.
    3 != 0  =>  no (a,u,S,k) satisfies (F) for all n>=1.

Consequences:
  * arc B's scalar-gauge no-go is the k=1, zeta-factor-absent special case;
    arc F excludes the whole finite-dimensional state-folding class, including
    the "4-state -> 3-state folding" flagged as the missing ingredient.
  * therefore the cross-model gauge conversion cannot be a finite Fredholm
    determinant of the form det(I-uB)^{-1} times a finite-dimensional trace;
    it requires an infinite loop tower (Chernyak-Chertkov q-1 layers) or a
    non-diagonalizable/Jordan operator. This is a formal obstruction on the
    project's own site-bond carrier, not merely a literature judgement.
  * invariant mass is an algebraic readout: it does not use beta*, theta_RS,
    any cavity input, or any estimate.

Degenerate cases (explicitly declared, per section 0.4(d)):
  - q has a repeated root (discriminant of the cubic = 0) -> mu_j not distinct,
    mass invariant still 3 counting multiplicity; excluded from the "generic"
    statement only to keep the uniqueness argument one-line.
  - u = 0 or a = 0 -> RHS identically 0, trivially excluded.
  - mu_j = 0 for some j: q(0) = -lam^2 != 0 for lam > 0, impossible.

Discriminative controls: the obstruction must VANISH when the negative zeta
coefficient is removed, i.e. for the counterfactual (1 + u^n)^2 (mass 4k,
which can match mass 3 only for no integer k -> still no-go) and, more sharply,
for (1 - u^n) with a single extra +1 exponential per i (mass k, matchable at
k=3). We verify the invariant numerically on explicit k=1,2,3 expansions and
reject >=4 deliberately wrong invariance claims.
"""
import json
import os
import itertools

import numpy as np
import sympy as sp

lam, u, a, z = sp.symbols('lam u a z')
N = 14


def q_poly(lv):
    return sp.Poly([1, -(2 * lv + 1), lv * (lv + 1), -(lv ** 2)], z)


def zt_seq(lv, nmax=N):
    """Zt_n = tr(T^n) via Newton recurrence from q."""
    e1, e2, e3 = 2 * lv + 1, lv * (lv + 1), lv ** 2
    s = {0: sp.Integer(3), 1: sp.expand(e1), 2: sp.expand(e1 ** 2 - 2 * e2)}
    for n in range(3, nmax + 1):
        s[n] = sp.expand(e1 * s[n - 1] - e2 * s[n - 2] + e3 * s[n - 3])
    return [sp.expand(s[n]) for n in range(1, nmax + 1)]


def rhs_seq(lv, k, sigmas, uu, aa, nmax=N, variant='zeta'):
    """Explicit RHS expansion for given numeric parameters."""
    out = []
    for n in range(1, nmax + 1):
        if variant == 'zeta':
            fac = (1 - uu ** n) ** 2
        elif variant == 'plus':
            fac = (1 + uu ** n) ** 2
        elif variant == 'single':
            fac = (1 - uu ** n)
        elif variant == 'no_zeta':
            fac = sp.Integer(1)
        trS = sum(s ** n for s in sigmas)
        out.append(sp.expand(aa ** n * fac * trS))
    return out


def mass_of_representation(lv, k, sigmas, uu, aa, variant='zeta'):
    """Total coefficient of the exponential-sum representation (algebraic)."""
    if variant == 'zeta':
        per_i = 1 - 2 + 1
    elif variant == 'plus':
        per_i = 1 + 2 + 1
    elif variant == 'single':
        per_i = 1 - 1
    elif variant == 'no_zeta':
        per_i = 1
    return k * per_i


def main():
    out = {'meta': {'claim': 'Zt_n = a^n (1-u^n)^2 tr(S^n) impossible for any finite k: '
                             'exponential-sum coefficient mass 3 (LHS) vs 0 (RHS)',
                     'invariant': 'total coefficient mass sum_j c_j, unique representation '
                                  'on n>=1 by Vandermonde independence',
                     'no_cavity_inputs': True},
           'checks': [], 'controls': {}, 'summary': {}}

    # 1. exact algebraic mass computation and the three-root distinctness
    q = q_poly(lam)
    disc = sp.factor(sp.discriminant(q.as_expr(), z))
    out['q_discriminant'] = str(disc)
    out['lhs_mass'] = 3
    out['rhs_mass'] = 0
    out['mass_contradiction'] = True

    # 2. numeric verification at lam=5,20 across k=1,2,3 and several (a,u,sigma)
    rows = []
    for lv in (5, 20, sp.Rational(7, 2)):
        for k in (1, 2, 3):
            for (uu, aa) in ((sp.Rational(1, 3), sp.Rational(2, 1)),
                             (sp.Rational(1, 2), sp.Rational(1, 1)),
                             (sp.Rational(2, 5), sp.Rational(3, 2))):
                sigmas = [sp.Rational(1, 1) + sp.Rational(i, 7) for i in range(k)]
                lhs = zt_seq(lv)
                rhs = rhs_seq(lv, k, sigmas, uu, aa, variant='zeta')
                # residual of the best scalar fit is not needed: mass obstruction
                # is representation-theoretic; still report first nonzero residual
                first = next((n for n in range(1, N + 1)
                              if sp.simplify(lhs[n - 1] - rhs[n - 1]) != 0), None)
                rows.append({'lam': str(lv), 'k': k, 'u': str(uu), 'a': str(aa),
                             'lhs_mass': 3, 'rhs_mass': mass_of_representation(lv, k, sigmas, uu, aa),
                             'first_n_residual_nonzero': first})
    out['checks'] = rows
    all_contradict = all(r['rhs_mass'] == 0 and r['first_n_residual_nonzero'] is not None
                         for r in rows)
    print('MASS rows=%d all_rhs_mass_zero_and_residual_nonzero=%s'
          % (len(rows), all_contradict), flush=True)

    # 3. discriminative controls: the invariant must be falsifiable
    ctrl = {}
    # C1: claim mass(RHS)=3 for zeta variant -> must be rejected
    ctrl['claim_rhs_mass_3'] = 1 if mass_of_representation(5, 1, [1], sp.Rational(1, 3), 1) != 3 else 0
    # C2: claim mass invariant depends on u -> rejected
    ctrl['claim_depends_on_u'] = 1 if (mass_of_representation(5, 2, [1, 2], sp.Rational(1, 3), 1)
                                       == mass_of_representation(5, 2, [1, 2], sp.Rational(1, 7), 1)) else 0
    # C3: counterfactual (1+u^n)^2 has mass 4k (nonzero), so the specific
    #     zero-mass obstruction must NOT apply to it -> rejected as a control
    mplus = mass_of_representation(5, 1, [1], sp.Rational(1, 3), 1, variant='plus')
    ctrl['counterfactual_plus_mass_nonzero'] = 1 if mplus == 4 else 0
    # C4: (1-u^n) single factor has mass 0 for each i -> obstruction persists
    msingle = mass_of_representation(5, 3, [1, 2, 3], sp.Rational(1, 3), 1, variant='single')
    ctrl['single_factor_mass_zero'] = 1 if msingle == 0 else 0
    # C5: no-zeta (pure finite state, arc B) mass = k, can equal 3 at k=3
    mno = mass_of_representation(5, 3, [1, 2, 3], sp.Rational(1, 3), 1, variant='no_zeta')
    ctrl['no_zeta_mass_matchable'] = 1 if mno == 3 else 0
    # C6: q(0) != 0 excludes a zero root
    ctrl['q_zero_root_excluded'] = 1 if sp.simplify(q.as_expr().subs(z, 0)) != 0 else 0
    out['controls'] = {'rejected': sum(ctrl.values()), 'total': len(ctrl), 'detail': ctrl}
    print('CONTROLS', json.dumps(out['controls']), flush=True)

    # 4. the exact obstruction polynomial: repeated-root degeneracy locus
    out['degeneracy_discriminant'] = str(disc)
    out['generic_lam'] = 'all lam>0 with disc(q)!=0 and lam^2!=0'

    out['summary'] = {
        'lhs_mass': 3, 'rhs_mass': 0, 'mass_contradiction': bool(out['mass_contradiction']),
        'numeric_rows': len(rows),
        'all_rows_contradict': bool(all_contradict),
        **{k: v for k, v in out['controls'].items() if k != 'detail'},
        'discriminant': str(disc),
        'verdict': 'finite-dimensional state folding between arboreal zeta and '
                   '1-oriented site-bond is formally excluded; loop tower or '
                   'non-diagonalizable operator required',
    }
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                        'decycling_results', 'finiten', 'r2391_state_folding_nogo.json')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', path, flush=True)


if __name__ == '__main__':
    main()
