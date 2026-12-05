"""R2091: uniform-edge structure of tight buckets (Q3 and small graphs).

For each bucket with N>0, test whether there is a single edge e* such that
F -> F + {e*} maps the bad pairs bijectively onto the positive pairs of the bucket.
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK


def analyse(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS:
        by.setdefault(cls[mk], []).append(mk)
    if not by.get('1') or not by.get('5'):
        print(name, 'degenerate'); return
    mono = lambda mk: tuple(i for i in range(len(E)) if (mk >> i) & 1)
    pos = defaultdict(set)
    for c1, c2 in (('uv', 'vw'), ('uv', 'uw'), ('vw', 'uw'), ('1', 'uw')):
        for F in by.get(c1, []):
            for G in by.get(c2, []):
                pos[tuple(sorted(mono(F) + mono(G)))].add((F, G))
    neg = defaultdict(list)
    for F in by.get('1', []):
        for G in by.get('5', []):
            neg[tuple(sorted(mono(F) + mono(G)))].append((F, G))

    def valid(Fp, Gp):
        return (clsmask(n, E, Fp, u, v, w, True), clsmask(n, E, Gp, u, v, w, True)) in OK

    tight = 0
    with_unif = 0
    unif_edges = defaultdict(int)
    for k, bs in neg.items():
        P = pos.get(k, set())
        if len(bs) != len(P) or len(bs) == 0:
            continue
        tight += 1
        found = None
        for i in k:
            imgs = set()
            ok = True
            for F, G in bs:
                if not ((G >> i) & 1) or ((F >> i) & 1):
                    ok = False; break
                Fp, Gp = F | (1 << i), G & ~(1 << i)
                if not valid(Fp, Gp):
                    ok = False; break
                imgs.add((Fp, Gp))
            if ok and len(imgs) == len(bs) and imgs <= P:
                found = i; break
        if found is not None:
            with_unif += 1
            unif_edges[E[found]] += 1
    print(f'{name}: tight={tight} uniform-edge buckets={with_unif} ({100*with_unif//max(tight,1)}%)')
    top = sorted(unif_edges.items(), key=lambda z: -z[1])[:6]
    print('   top uniform edges:', top)

if __name__ == '__main__':
    Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    W4 = [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
    K33 = [(a,3+b) for a in range(3) for b in range(3)]
    C7 = [(i,(i+1)%7) for i in range(7)]
    analyse('K4', 4, K4, 0, 2, 3)
    analyse('W4', 5, W4, 0, 1, 2)
    analyse('K33', 6, K33, 0, 1, 3)
    analyse('C7', 7, C7, 0, 1, 3)
    analyse('Q3', 8, Q3, 0, 1, 6)
