"""R2103: T >= 0 for all vertex triples on the cubic graphs on 6 and 8 vertices."""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask

CUBIC = {
    'K3,3': [(a, 3+b) for a in range(3) for b in range(3)],
    'prism3': [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],
    'Q3': [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],
    'K4,4': [(a, 4+b) for a in range(4) for b in range(4)],
    'Mobius8': [(i,(i+1)%8) for i in range(8)] + [(i,(i+4)%8) for i in range(4)],
}

def tsign(n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS: by.setdefault(cls[mk], []).append(mk)
    mono = lambda mk: tuple(i for i in range(len(E)) if (mk >> i) & 1)
    P = Counter()
    for c1, c2 in (('uv','vw'), ('uw','uv'), ('uw','vw'), ('uw','1')):
        for F in by.get(c1, []):
            mf = mono(F)
            for G in by.get(c2, []): P[tuple(sorted(mf + mono(G)))] += 1
    N = Counter()
    for F in by.get('5', []):
        mf = mono(F)
        for G in by.get('1', []): N[tuple(sorted(mf + mono(G)))] += 1
    keys = set(P) | set(N)
    neg = sum(1 for k in keys if P.get(k, 0) - N.get(k, 0) < 0)
    return neg, len(keys)

if __name__ == '__main__':
    tot_neg = tot_mono = tot_cases = 0
    for name, E in CUBIC.items():
        n = max(max(a, b) for a, b in E) + 1
        nn = nneg = ncase = 0
        for (u, v, w) in itertools.combinations(range(n), 3):
            neg, nk = tsign(n, E, u, v, w)
            nneg += neg; nn += nk; ncase += 1
        print(f'{name} (n={n}, m={len(E)}): triples={ncase} monomials={nn} negatives={nneg}')
        tot_neg += nneg; tot_mono += nn; tot_cases += ncase
    print(f'TOTAL triples={tot_cases} monomials={tot_mono} negatives={tot_neg}')
