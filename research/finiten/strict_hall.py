"""Strict-convention Hall test with transpose option; width 1."""
import sys, itertools
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, tmed, arm_edges
from strict import GOOD_STRICT as G
from collections import defaultdict


def valid(n, E, Fp, Gp, u, v, w):
    return (clsmask(n, E, Fp, u, v, w, True), clsmask(n, E, Gp, u, v, w, True)) in G


def moves(n, E, F, GG, u, v, w):
    out = set()
    gf = GG & ~F
    for i in range(len(E)):
        if (gf >> i) & 1:
            Fp, Gp = F | (1 << i), GG & ~(1 << i)
            if valid(n, E, Fp, Gp, u, v, w): out.add((Fp, Gp))
            if valid(n, E, Gp, Fp, u, v, w): out.add((Gp, Fp))
    m = tmed(n, E, GG, u, v, w)
    for base in ([m] if m is not None else []) + [v]:
        for t in (u, w):
            A = arm_edges(n, E, GG, base, t)
            if A:
                Fp, Gp = F | A, GG & ~A
                if valid(n, E, Fp, Gp, u, v, w): out.add((Fp, Gp))
                if valid(n, E, Gp, Fp, u, v, w): out.add((Gp, Fp))
    return list(out)


def run(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS: by.setdefault(cls[mk], []).append(mk)
    mono = lambda mk: tuple(i for i in range(len(E)) if (mk >> i) & 1)
    neg = defaultdict(list)
    for F in by.get('1', []):
        for GG in by.get('5', []):
            neg[tuple(sorted(mono(F) + mono(GG)))].append((F, GG))
    nomove = fail = 0
    for k, bs in neg.items():
        mg = {}
        def aug(bi, seen):
            for gp in moves(n, E, bi[0], bi[1], u, v, w):
                if gp in seen: continue
                seen.add(gp)
                if gp not in mg or aug(mg[gp], seen):
                    mg[gp] = bi; return True
            return False
        if not all(aug(bi, set()) for bi in bs): fail += 1
        for F, GG in bs:
            if not moves(n, E, F, GG, u, v, w): nomove += 1
    print(f'{name}: bad={sum(len(b) for b in neg.values())} buckets={len(neg)} nomove={nomove} bucketFails={fail}')


Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
K33 = [(a,3+b) for a in range(3) for b in range(3)]
W4 = [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
if __name__ == '__main__':
    run('Q3', 8, Q3, 0, 1, 6)
    run('K33', 6, K33, 0, 1, 3)
    run('W4', 5, W4, 0, 1, 2)
