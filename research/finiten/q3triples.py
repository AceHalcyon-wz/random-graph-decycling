"""R2105: T>=0 over all vertex triples of the cube Q3."""
import sys, itertools
from collections import Counter
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask

Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]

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
    return sum(1 for k in keys if P.get(k, 0) - N.get(k, 0) < 0), len(keys)

if __name__ == '__main__':
    tot = neg = 0; cases = 0
    for (u, v, w) in itertools.combinations(range(8), 3):
        a, b = tsign(8, Q3, u, v, w)
        neg += a; tot += b; cases += 1
        print('triple', (u, v, w), 'neg', a, 'mono', b, flush=True)
    print(f'Q3 TOTAL triples={cases} monomials={tot} negatives={neg}')
