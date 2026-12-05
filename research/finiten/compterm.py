"""R2094: component-level terminal transfer.

Lemma candidate: if e in G\F lies on the u-v path of G and its endpoints lie in
C_u and C_v (the F-components of u and v), then (F+e, G-e) is a valid positive pair.
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK
from pathmove import path_edges


def comp_of(n, E, F, x):
    par = list(range(n))
    def find(y):
        while par[y] != y:
            par[y] = par[par[y]]; y = par[y]
        return y
    for i, (a, b) in enumerate(E):
        if (F >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb: par[ra] = rb
    return find(x)


def analyse(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS: by.setdefault(cls[mk], []).append(mk)
    if not by.get('1') or not by.get('5'):
        print(name, 'degenerate'); return
    bad = cov = viol = 0
    for F in by['1']:
        cu, cv, cw = comp_of(n, E, F, u), comp_of(n, E, F, v), comp_of(n, E, F, w)
        for G in by['5']:
            bad += 1
            got = False
            for (a, b, ca, cb) in ((u, v, cu, cv), (v, w, cv, cw), (u, w, cu, cw)):
                P = path_edges(n, E, G, a, b)
                if not P: continue
                for i in range(len(E)):
                    if not ((P >> i) & 1) or not ((G >> i) & 1) or ((F >> i) & 1):
                        continue
                    x, y = E[i]
                    cx, cy = comp_of(n, E, F, x), comp_of(n, E, F, y)
                    if {cx, cy} == {ca, cb}:
                        Fp, Gp = F | (1 << i), G & ~(1 << i)
                        cc = (clsmask(n, E, Fp, u, v, w, True), clsmask(n, E, Gp, u, v, w, True))
                        if cc not in OK:
                            viol += 1
                        got = True
                        break
                if got: break
            if got: cov += 1
    print(f'{name}: bad={bad} covered={cov} ({100*cov//max(bad,1)}%) lemma_violations={viol}')


if __name__ == '__main__':
    K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    W4 = [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
    K33 = [(a,3+b) for a in range(3) for b in range(3)]
    C7 = [(i,(i+1)%7) for i in range(7)]
    Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    analyse('C7', 7, C7, 0, 1, 3)
    analyse('K4', 4, K4, 0, 2, 3)
    analyse('W4', 5, W4, 0, 1, 2)
    analyse('K33', 6, K33, 0, 1, 3)
    analyse('Q3', 8, Q3, 0, 1, 6)
