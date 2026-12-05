"""R2095: what covers the case-C residual (no C_a-C_b crossing edge on any terminal path)?"""
import sys, itertools
from collections import defaultdict, Counter
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK, tmed, arm_edges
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


def covered_by_compterm(n, E, F, G, u, v, w, cu, cv, cw):
    for (a, b, ca, cb) in ((u, v, cu, cv), (v, w, cv, cw), (u, w, cu, cw)):
        P = path_edges(n, E, G, a, b)
        if not P: continue
        for i in range(len(E)):
            if not ((P >> i) & 1) or not ((G >> i) & 1) or ((F >> i) & 1): continue
            x, y = E[i]
            if {comp_of(n, E, F, x), comp_of(n, E, F, y)} == {ca, cb}:
                return True
    return False


def analyse(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS: by.setdefault(cls[mk], []).append(mk)
    kinds = Counter()
    bad = 0; caseC = 0; nomove = 0
    for F in by['1']:
        cu, cv, cw = comp_of(n, E, F, u), comp_of(n, E, F, v), comp_of(n, E, F, w)
        for G in by['5']:
            bad += 1
            if covered_by_compterm(n, E, F, G, u, v, w, cu, cv, cw):
                continue
            caseC += 1
            done = False
            # single non-terminal transfers
            for i in range(len(E)):
                if (G >> i) & 1 and not ((F >> i) & 1):
                    if (clsmask(n, E, F | (1 << i), u, v, w, True),
                        clsmask(n, E, G & ~(1 << i), u, v, w, True)) in OK:
                        kinds['single_transfer'] += 1; done = True; break
            if done: continue
            m = tmed(n, E, G, u, v, w)
            for base in ([m] if m is not None else []) + [v]:
                for t in (u, w):
                    A = arm_edges(n, E, G, base, t)
                    if A and (clsmask(n, E, F | A, u, v, w, True),
                              clsmask(n, E, G & ~A, u, v, w, True)) in OK:
                        kinds['arm'] += 1; done = True; break
                if done: break
            if done: continue
            # two-edge sets
            idx = [i for i in range(len(E)) if (G >> i) & 1 and not ((F >> i) & 1)]
            for S in itertools.combinations(idx, 2):
                A = (1 << S[0]) | (1 << S[1])
                if (clsmask(n, E, F | A, u, v, w, True),
                    clsmask(n, E, G & ~A, u, v, w, True)) in OK:
                    kinds['two_edge'] += 1; done = True; break
            if not done:
                kinds['NONE'] += 1; nomove += 1
    print(f'{name}: bad={bad} caseC={caseC} mover={dict(kinds)}')


Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
K33 = [(a,3+b) for a in range(3) for b in range(3)]
W4 = [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
if __name__ == '__main__':
    analyse('W4', 5, W4, 0, 1, 2)
    analyse('K33', 6, K33, 0, 1, 3)
    analyse('Q3', 8, Q3, 0, 1, 6)
