# -*- coding: utf-8 -*-
"""DECISIVE: try the explicit square-sum certificate
    B_gen(z)/2 = G(z)^2 + sum_{v in V} (g_v gamma_v - eps_v) * P_v(z)^2 + R(z),
where P_v(z) = sum_{F} z^F * prod_{B in pi_F, B != B(v)} g_B,
and lambda_v = g_v gamma_v - eps_v is the H4 quantity of the single star v.
If R(z) == 0 (or R(z) >= 0 with an explicit form), MTP_star is PROVED:
all three pieces are manifestly coefficientwise nonnegative.
"""
import json
import os
import sympy as sp
from base_edge_verify import star as star_poly, t as tv
from A_sum_general import is_forest
from genfunc_positivity import z

m0, m1, m2 = sp.symbols('m0 m1 m2')


def blocks_of(F, U, n):
    adj = [[] for _ in range(n)]
    for i in F:
        u, v = U[i]
        adj[u].append(v)
        adj[v].append(u)
    seen, blocks = set(), []
    for v in range(n):
        if v in seen:
            continue
        stack, comp = [v], []
        seen.add(v)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        blocks.append(frozenset(comp))
    return blocks


def fam_full(F, U, n, MULTS):
    blocks = blocks_of(F, U, n)
    facs = []
    dat = []
    for B in blocks:
        M = [sum(MULTS[v][i] for v in B) for i in range(3)]
        f = star_poly(tuple(M))
        facs.append(f)
        dat.append((B, f))
    # aggregate manually, return (g,al,be,ga,ep,D) and per-block P_B
    g, al, be, ga, ep = (sp.Integer(1),)+(sp.Integer(0),)*4
    A = B = C = D = sp.Integer(0)
    for gf, alf, bef, gaf, epf in facs:
        A, B, C, D = (sp.expand(gf*A+g*(bef+gaf)),
                      sp.expand(gf*B+g*(alf+gaf)),
                      sp.expand(gf*C+g*(alf+bef)),
                      sp.expand(gf*D+al*(bef+gaf)+be*(alf+gaf)
                                +ga*(alf+bef)))
        al, be, ga, ep = (sp.expand(gf*al+alf*g), sp.expand(gf*be+bef*g),
                          sp.expand(gf*ga+gaf*g), sp.expand(gf*ep+epf*g))
        g = sp.expand(gf*g)
    # P_B = product of g_{B'} over B' != B
    gs = [f[0] for B, f in dat]
    PB = []
    for i in range(len(blocks)):
        p = sp.Integer(1)
        for j, gj in enumerate(gs):
            if j != i:
                p *= gj
        PB.append(sp.expand(p))
    return (g, al, be, ga, ep, D), blocks, PB


def zmon(F):
    p = sp.Integer(1)
    for i in F:
        p *= z[i]
    return p


def main():
    rep = {'sympy': sp.__version__}
    cases = [('P1', [(0, 1)], 2), ('P2', [(0, 1), (1, 2)], 3),
             ('P3', [(0, 1), (1, 2), (2, 3)], 4)]
    for name, U, n in cases:
        MULTS = [(m0, m1, m2)]*n
        FS = []
        for mask in range(1 << len(U)):
            F = frozenset(i for i in range(len(U)) if (mask >> i) & 1)
            if is_forest(F, U, n):
                FS.append(F)
        gens = [sp.Integer(0)]*6
        Pv = [sp.Integer(0) for _ in range(n)]
        full = {}
        for F in FS:
            d, blocks, PB = fam_full(F, U, n, MULTS)
            full[F] = (d, blocks, PB)
            for j in range(6):
                gens[j] += zmon(F)*d[j]
            for Bi, B in enumerate(blocks):
                for v in B:
                    Pv[v] += zmon(F)*PB[Bi]
        A, B, G, C, E, Dd = [sp.expand(x) for x in gens]
        K = sp.expand(A*B+A*G+B*G+C*G-C*E-C*Dd)
        lam = []
        for v in range(n):
            gv = 1+(m0+m1+m2)*tv
            gav = m0*m2*tv**2
            epv = m0*m1*m2*tv**3
            lam.append(sp.expand(gv*gav-epv))
        S = sum(lam[v]*Pv[v]**2 for v in range(n))
        R = sp.expand(K-sp.expand(S))
        py = sp.Poly(R, *(z[:len(U)]))
        bad = 0
        tot = 0
        for mon, coeff in py.terms():
            co = sp.expand(coeff)
            if co == 0:
                continue
            tot += 1
            vals = [int(x) for x in sp.Poly(co, m0, m1, m2, tv).coeffs()]
            if min(vals) < 0:
                bad += 1
        rep[name] = {'K_terms': len(sp.Poly(K, *(z[:len(U)])).terms()),
                     'R_terms': tot, 'R_negative': bad,
                     'R_zero': R == 0,
                     'R_all_nonnegative': bad == 0}
        print('==', name, rep[name], flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'prove_K.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1), flush=True)


if __name__ == '__main__':
    main()
