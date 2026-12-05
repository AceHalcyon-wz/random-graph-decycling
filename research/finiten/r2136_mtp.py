"""R2136 multivariate audit of Delta_ef: multiset (multiplicity-aware) coefficient gate,
comparison of the class form T = ab+ac+bc+c^2+cn-ne against Delta = z10 z01 - z00 z11,
and a check of whether the "set union" coarsening used by mtpgate_2135 can mask negativity.

Monomial convention: multiset of edge indices -> tuple(sorted(F + G)) (repetitions allowed),
so x^F x^G = x^{F+G} exactly (MTP = multivariate coefficient positivity).
"""
import sys, random
from itertools import combinations

sys.path.insert(0, '.')


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def cls_of(n, E, F, u, v, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = f(u) == f(v)
    y = f(v) == f(w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if f(u) == f(w):
        return 'uw'
    return '1'


def forests(n, E):
    out = []
    for r in range(len(E) + 1):
        for S in combinations(range(len(E)), r):
            if acyclic(n, E, S):
                out.append(frozenset(S))
    return out


def pmul(P, Q, mode='multiset'):
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            if mode == 'multiset':
                k = tuple(sorted(a + b))
            else:
                k = tuple(sorted(set(a) | set(b)))
            R[k] = R.get(k, 0) + ca * cb
    return {k: c for k, c in R.items() if c}


def padd(*Ps):
    R = {}
    for P in Ps:
        for k, c in P.items():
            R[k] = R.get(k, 0) + c
    return {k: c for k, c in R.items() if c}


def pneg(P):
    return [(k, c) for k, c in P.items() if c < 0]


def build(n, E, u, v, w, ei, fi):
    H = [i for i in range(len(E)) if i not in (ei, fi)]
    Fs = forests(n, E)
    fsum = {'1': {}, 'uv': {}, 'vw': {}, 'uw': {}, '5': {}}
    z = {'00': {}, '10': {}, '01': {}, '11': {}}
    for F in Fs:
        if any(i in F for i in (ei, fi)):
            continue
        cl = cls_of(n, E, F, u, v, w)
        m = tuple(sorted(F))
        fsum[cl][m] = fsum[cl].get(m, 0) + 1
        z['00'][m] = z['00'].get(m, 0) + 1
        if cl in ('1', 'uw', 'vw'):
            z['10'][m] = z['10'].get(m, 0) + 1
        if cl in ('1', 'uv', 'uw'):
            z['01'][m] = z['01'].get(m, 0) + 1
        if cl == '1':
            z['11'][m] = z['11'].get(m, 0) + 1
    n_, a_, b_, c_, e_ = fsum['1'], fsum['uv'], fsum['vw'], fsum['uw'], fsum['5']
    Z = padd(n_, a_, b_, c_, e_)
    out = {}
    for mode in ('multiset', 'union'):
        Delta = padd(pmul(z['10'], z['01'], mode), {k: -c for k, c in pmul(z['00'], z['11'], mode).items()})
        ab = pmul(a_, b_, mode); ac = pmul(a_, c_, mode); bc = pmul(b_, c_, mode)
        c2 = pmul(c_, c_, mode); cn = pmul(c_, n_, mode); ce = pmul(c_, e_, mode); ne = pmul(n_, e_, mode)
        C2 = padd(padd(ab, ac, bc, c2, cn), {k: -c for k, c in ne.items()})
        C1 = padd(padd(ab, ac, bc, c2, ce), {k: -c for k, c in ne.items()})
        out[mode] = dict(Delta=Delta, C1=C1, C2=C2,
                         C1eq=(C1 == {k: v for k, v in Delta.items()}),
                         C2eq=(C2 == {k: v for k, v in Delta.items()}),
                         negDelta=pneg(Delta), negC2=pneg(C2))
    return out


NAMED = {
    'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2), ((0, 1), (1, 2))),
    'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2), ((0, 1), (1, 2))),
    'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3), ((0, 3), (1, 3))),
    'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3), ((0, 1), (1, 4))),
    'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2), ((0, 1), (1, 2))),
    'K5-e': (5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 1)], (0, 1, 2), ((0, 2), (1, 2))),
    'Q3': (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4), (0, 4), (1, 5), (2, 6), (3, 7)], (0, 1, 2), ((0, 1), (1, 3))),
}

if __name__ == '__main__':
    random.seed(2136)
    stats = {'pairs': 0, 'C1eq': 0, 'C2eq': 0, 'negD_mult': 0, 'negD_union': 0,
             'mask': 0, 'negC2': 0}
    suspect = []
    cases = list(NAMED.items())
    # random graphs n=5,6 with m<=8 to keep the run light
    allp5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for trial in range(30):
        m = random.randint(4, 8)
        E = random.sample(allp5, m)
        us = random.sample(range(5), 3)
        u, v, w = us
        if (u, v) not in E or (v, w) not in E:
            # pick edges for e,f from present ones
            present = E
            ee = [t for t in present if set(t) == {u, v}]
            ff = [t for t in present if set(t) == {v, w}]
            if not ee or not ff:
                continue
        cases.append((f'r{trial}', (5, E, (u, v, w), ((u, v), (v, w)))))
    for name, (n, E, (u, v, w), (ee, ff)) in cases:
        E = list(E)
        try:
            ei = E.index(tuple(sorted(ee)))
            fi = E.index(tuple(sorted(ff)))
        except ValueError:
            continue
        r = build(n, E, u, v, w, ei, fi)
        stats['pairs'] += 1
        mm, uu = r['multiset'], r['union']
        stats['C1eq'] += 1 if mm['C1eq'] else 0
        stats['C2eq'] += 1 if mm['C2eq'] else 0
        if mm['negDelta']:
            stats['negD_mult'] += 1
            if len(suspect) < 4:
                suspect.append(('mult', name, mm['negDelta'][:3]))
        if uu['negDelta']:
            stats['negD_union'] += 1
            if len(suspect) < 8:
                suspect.append(('union', name, uu['negDelta'][:3]))
        if mm['negC2']:
            stats['negC2'] += 1
        # coarsening mask test: union non-negative but multiset has a negative monomial
        if (not uu['negDelta']) and mm['negDelta']:
            stats['mask'] += 1
        print(f'{name}: multiset neg={len(mm["negDelta"])} union neg={len(uu["negDelta"])}'
              f' C1eq={mm["C1eq"]} C2eq={mm["C2eq"]} |T|={len(mm["Delta"])}')
    print('SUMMARY', stats)
    for s in suspect:
        print('  suspect', s)
