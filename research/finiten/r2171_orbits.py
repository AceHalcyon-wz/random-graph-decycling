# -*- coding: utf-8 -*-
"""R2171-A: Aut-invariance of T_c and orbit/type counts.

T_c(u,v,w) is invariant under any automorphism of G applied to the labels
(one-line: T_c only depends on the connectivity relations among the labelled
terminals). Hence the number of distinct T_c polynomials over ordered triples
is at most the number of Aut(G)-orbits on ordered triples.
Compute both counts by brute force for five graphs and compare.
"""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes

t = sp.symbols('t')


def autos(n, E):
    S = set(frozenset(e) for e in E)
    out = []
    for p in itertools.permutations(range(n)):
        img = set()
        ok = True
        for (a, b) in E:
            e2 = frozenset((p[a], p[b]))
            if e2 not in S:
                ok = False
                break
            img.add(e2)
        if ok:
            out.append(p)
    return out


def orbits(n, E):
    A = autos(n, E)
    seen = set()
    cnt = 0
    for tr in itertools.permutations(range(n), 3):
        if tr in seen:
            continue
        cnt += 1
        for p in A:
            img = tuple(p[x] for x in tr)
            seen.add(img)
            # T_c is also symmetric under u <-> w
            seen.add((img[2], img[1], img[0]))
    return cnt, len(A)


def types(n, E):
    seen = set()
    for tr in itertools.permutations(range(n), 3):
        Zc, C = classes(n, E, *tr)
        Tc = sp.expand(tc_from_classes(C, t))
        seen.add(str(Tc))
    return len(seen)


GRAPHS = {
 'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
 'diamond': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]),
 'K4+sub': (5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (4, 3)]),
 'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
 'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
}

if __name__ == '__main__':
    for nm, (n, E) in GRAPHS.items():
        orb, na = orbits(n, E)
        ty = types(n, E)
        print('%-8s |Aut|=%2d orbits=%2d T_c-types=%2d  %s' % (
            nm, na, orb, ty, 'MATCH' if orb == ty else 'DIFF'))
