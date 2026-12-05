# -*- coding: utf-8 -*-
"""R2137 gate: per-bucket A/B identity  A(mu)-B(mu) = [x^mu] Delta_ef,
A = #{u~|/F v, v~|/G w}, B = #{F in class 1}, over ordered forest pairs with multiset bucket mu.
Graphs: exhaustive n<=4 plus the five-graph battery.
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from r2137_path import acyclic, cls_of, forests


def pmul(P, Q):
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            k = tuple(sorted(a + b))
            R[k] = R.get(k, 0) + ca * cb
    return R


def padd(*Ps):
    R = {}
    for P in Ps:
        for k, c in P.items():
            R[k] = R.get(k, 0) + c
    return {k: c for k, c in R.items() if c}


def check(n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    sums = {c: {} for c in ('1', 'uv', 'vw', 'uw', '5')}
    for F in Fs:
        m = tuple(sorted(F))
        sums[cls[F]][m] = sums[cls[F]].get(m, 0) + 1
    z10 = padd(sums['1'], sums['uw'], sums['vw'])
    z01 = padd(sums['1'], sums['uv'], sums['uw'])
    z00 = padd(*sums.values())
    Delta = padd(pmul(z10, z01), {k: -c for k, c in pmul(z00, sums['1']).items()})
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    bad = 0
    for mu, pairs in buckets.items():
        A = B = 0
        for (F, G) in pairs:
            if cls[F] in ('1', 'uw', 'vw') and cls[G] in ('1', 'uv', 'uw'):
                A += 1
            if cls[F] == '1':
                B += 1
        if A - B != Delta.get(mu, 0):
            bad += 1
    return bad, len(buckets), sum(1 for c in Delta.values() if c < 0)


def main():
    tot = [0, 0, 0]
    # exhaustive n<=4, all triples
    for nv in (3, 4):
        pairs = list(combinations(range(nv), 2))
        for mask in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            for u in range(nv):
                for v in range(nv):
                    if u == v:
                        continue
                    for w in range(nv):
                        if w in (u, v):
                            continue
                        b, nb, neg = check(nv, E, u, v, w)
                        tot[0] += b
                        tot[1] += nb
                        tot[2] += 1
    print('exhaustive n<=4: buckets=', tot[1], 'mismatch=', tot[0], 'cases=', tot[2])

    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
        'Q3': (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
                   (0, 4), (1, 5), (2, 6), (3, 7)], (0, 1, 2)),
    }
    for nm, (n, E, tr) in graphs.items():
        b, nb, _ = check(n, E, *tr)
        print(f'{nm}: buckets={nb} mismatch={b}')


if __name__ == '__main__':
    main()
