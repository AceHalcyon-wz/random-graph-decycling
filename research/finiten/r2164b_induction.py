# -*- coding: utf-8 -*-
"""R2164b: end-to-end check of the deletion-contraction induction for T_c.

For a graph H, recursively split on an edge e with <=1 terminal endpoint:
  z(H)=z(H-e)+t z(H/e);  Q(z(H))=Q(z(H-e))+2t B+t^2 Q(z(H/e)).
Check at every node of the recursion that Q(z)>=0, Q(z-e)>=0, Q(z/e)>=0 and
B(z(H-e),z(H/e))>=0 (the DC-cross premise). Base: all edges join two terminals.
"""
import sys, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp
from r2164_dccross import vec, contract, Q, Bpol, nonneg

t = sp.symbols('t')


def rec(n, E, tr, depth=0, stats=None, maxdepth=40):
    if stats is None:
        stats = {'nodes': 0, 'dcok': 0, 'dcbad': 0, 'Qok': 0, 'Qbad': 0, 'base': 0}
    stats['nodes'] += 1
    z = vec(n, E, tr)
    if nonneg(Q(z)):
        stats['Qok'] += 1
    else:
        stats['Qbad'] += 1
        print('   Q NEG at node', n, E, tr)
    # pick an edge with at most one terminal endpoint
    cand = [e for e in E if sum(1 for q in tr if q in e) <= 1]
    if not cand or depth >= maxdepth:
        stats['base'] += 1
        return stats
    e = cand[0]
    E1 = [f for f in E if f != e]
    n2, E2, lab = contract(n, E, e[0], e[1])
    tr2 = tuple(lab[(e[0] if q == e[1] else q)] for q in tr)
    z0 = vec(n, E1, tr)
    z1 = vec(n2, E2, tr2)
    b = Bpol(z0, z1)
    if nonneg(b):
        stats['dcok'] += 1
    else:
        stats['dcbad'] += 1
        print('   DC NEG at node', n, E, tr, e)
    rec(n, E1, tr, depth + 1, stats)
    rec(n2, E2, tr2, depth + 1, stats)
    return stats


if __name__ == '__main__':
    rng = random.Random(20261114)
    tot = {'nodes': 0, 'dcok': 0, 'dcbad': 0, 'Qok': 0, 'Qbad': 0, 'base': 0}
    for trial in range(25):
        n = rng.randint(5, 8)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        E = pairs[:rng.randint(n - 1, min(len(pairs), n + 3))]
        if rng.random() < 0.3 and E:
            E = E + [rng.choice(E)]
        tr = tuple(rng.sample(range(n), 3))
        st = rec(n, E, tr)
        for k in tot:
            tot[k] += st[k]
    print('induction tree totals:', tot)
    # base formula check: 3-vertex multigraph p,q,r
    from r2164_dccross import base_three_vertex
    p, q, r = 2, 3, 4
    Tc = base_three_vertex(p, q, r)
    print('base formula T_c(p=2,q=3,r=4) =', sp.expand(Tc), ' (expected 4t+16t^2)')
