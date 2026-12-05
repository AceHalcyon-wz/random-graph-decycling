# -*- coding: utf-8 -*-
"""R2166-A follow-up: for adjacent pairs, is  u_e(f)=0  <=>  T_c(H) == 0 ?

Tests the alignment of the literature's Remark 1.6 (H_0 = tau^2 u_e(f)^2)
with the project's zero theorem R2150-A.  Battery: small connected graphs,
all adjacent pairs of non-bridge edges, all choices of the two outer terminals
(u,w) with the common vertex v as middle.
"""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, tc_from_classes

t = sp.symbols('t')


def tau_g(n, E):
    L = sp.zeros(n, n)
    for (a, b) in E:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    return sp.Integer(L[:-1, :-1].det())


def uef(n, E, e, f):
    L = sp.zeros(n, n)
    for (a, b) in E:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    Lp = L.pinv()
    v1 = sp.zeros(n, 1); v1[e[0]] = 1; v1[e[1]] = -1
    v2 = sp.zeros(n, 1); v2[f[0]] = 1; v2[f[1]] = -1
    return sp.nsimplify(sp.expand((v2.T * Lp * v1)[0, 0]))


def conn(n, E):
    par = list(range(n))
    def fd(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for a, b in E:
        ra, rb = fd(a), fd(b)
        if ra != rb: par[ra] = rb
    return len({fd(i) for i in range(n)}) == 1


def main():
    rng = __import__('random').Random(20261118)
    eq = 0; neq = 0; ex = []
    cases = 0
    for trial in range(60):
        n = rng.randint(4, 6)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        E = pairs[:rng.randint(n - 1, min(len(pairs), n + 2))]
        if not conn(n, E) or tau_g(n, E) == 0:
            continue
        for e, f in itertools.combinations(E, 2):
            if len(set(e) & set(f)) != 1:
                continue
            if tau_g(n, [g for g in E if g != e]) == 0 or tau_g(n, [g for g in E if g != f]) == 0:
                continue
            v = [x for x in e if x in f][0]
            u = [x for x in e if x != v][0]
            w = [x for x in f if x != v][0]
            H = [g for g in E if g != e and g != f]
            Zc, C = classes(n, H, u, v, w)
            Tc = sp.expand(tc_from_classes(C, t))
            uu = sp.simplify(uef(n, E, e, f))
            cases += 1
            z = (sp.expand(Tc) == 0)
            uz = sp.simplify(uu) == 0
            if z == uz:
                eq += 1
            else:
                neq += 1
                if len(ex) < 6:
                    ex.append((n, E, e, f, (u, v, w), str(Tc), str(uu)))
    print('cases', cases, 'alignment ok', eq, 'mismatch', neq)
    for x in ex:
        print('MISMATCH', x)


if __name__ == '__main__':
    main()
