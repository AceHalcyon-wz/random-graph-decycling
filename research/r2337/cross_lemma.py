# -*- coding: utf-8 -*-
"""R2340: the deletion-contraction cross lemma.

V_U(z) = sum over U-forests F of z^F v_F  (v_F = aggregate of the star family
merged along F).  Then V_U = V_{U-e} + z_e V_{U/e}.  Put Q(v)= (al+ga)(be+ga)
-g(ep+D-ga), B the polar form.  Claim to test:

    Cross(U,e) := B( V_{U-e}(z), V_{U/e}(z) )  >=_coeff 0

for every simple U and every edge e.  Together with Q(v_F)>=0 (base case
U=empty) and the recursion Bcal_U = Bcal_{U-e} + 2 z_e Cross + z_e^2 Bcal_{U/e}
this would give Bcal_U >=_coeff 0 for ALL U by induction.
"""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                     # noqa: E402
from base_edge_verify import star as star_poly            # noqa: E402
from A_sum_general import fam_data, is_forest             # noqa: E402

m0, m1, m2 = sp.symbols('m0 m1 m2')
z = sp.symbols('z0 z1 z2 z3 z4 z5')


def forests(E, n):
    out = []
    for mask in range(1 << len(E)):
        F = frozenset(i for i in range(len(E)) if (mask >> i) & 1)
        if is_forest(F, E, n):
            out.append(F)
    return out


def V(E, n, MULTS, zvars):
    """forest sum vector (alpha,beta,gamma,g,eps,D) on edge list E."""
    FS = forests(E, n)
    gens = [sp.Integer(0)]*6
    for F in FS:
        w = sp.Integer(1)
        for i in F:
            w *= zvars[i]
        d = fam_data(F, E, n, MULTS)
        for j in range(6):
            gens[j] += w*d[j]
    return [sp.expand(g) for g in gens]


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv([sp.expand(a+b) for a, b in zip(x, y)])
                      - Qv(x)-Qv(y))/2)


def contract(E, n, k):
    """contract edge k: return (Enew, nnew, MULTS remap implied by caller)."""
    a, b = E[k]
    newlab = {}
    nxt = 0
    for v in range(n):
        if v == b:
            continue
        newlab[v] = nxt
        nxt += 1
    # b is merged into a
    newlab[b] = newlab[a]
    En = [(newlab[u], newlab[v]) for i, (u, v) in enumerate(E) if i != k]
    return En, nxt


def check(name, E, n, shared=True):
    MULTS = ([(m0, m1, m2)]*n if shared else
             [sp.symbols('m%d_0 m%d_1 m%d_2' % (v, v, v)) for v in range(n)])
    msyms = ([m0, m1, m2] if shared else
             [s for tup in MULTS for s in tup])+[tv]
    rep = {}
    for k in range(len(E)):
        # U-e: same vertices, edges without k, z vars: keep order of remaining
        Em = [E[i] for i in range(len(E)) if i != k]
        zv1 = [z[i] for i in range(len(E)) if i != k]
        V1 = V(Em, n, MULTS, zv1)
        # U/e
        Ec, nc = contract(E, n, k)
        ml = []
        a, b = E[k]
        for v in range(n):
            if v == b:
                continue
            if v == a:
                ml.append(tuple(sp.expand(MULTS[a][i]+MULTS[b][i])
                                for i in range(3)))
            else:
                ml.append(MULTS[v])
        zv2 = [z[i] for i in range(len(E)) if i != k]
        V2 = V(Ec, nc, ml, zv2)
        Cr = Bv(V1, V2)
        py = sp.Poly(Cr, *(zv1 if zv1 else [sp.Integer(1)])) \
            if zv1 else None
        bad = 0
        total = 0
        mn = None
        if py is None:
            vals = [int(x) for x in sp.Poly(Cr, *msyms).coeffs()]
            mn = min(vals)
            bad = 1 if mn < 0 else 0
            total = 1
        else:
            for mon, coeff in py.terms():
                coeff = sp.expand(coeff)
                if coeff == 0:
                    continue
                total += 1
                vals = [int(x) for x in sp.Poly(coeff, *msyms).coeffs()]
                m = min(vals)
                mn = m if mn is None else min(mn, m)
                if m < 0:
                    bad += 1
        rep['e%d' % k] = {'terms': total, 'neg': bad, 'min': mn}
        print(name, 'edge', k, rep['e%d' % k], flush=True)
    return rep


def main():
    rep = {}
    rep['P2'] = check('P2', [(0, 1), (1, 2)], 3)
    rep['P3'] = check('P3', [(0, 1), (1, 2), (2, 3)], 4)
    rep['star3'] = check('star3', [(0, 1), (0, 2), (0, 3)], 4)
    rep['tri'] = check('tri', [(0, 1), (1, 2), (0, 2)], 3)
    with open(os.path.join(HERE, 'cross_lemma.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
