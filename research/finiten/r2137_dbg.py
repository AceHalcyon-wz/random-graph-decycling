# -*- coding: utf-8 -*-
"""Debug: find first bucket where A-B != [x^mu]Delta (ordered-pair bookkeeping)."""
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


def main():
    n, E, (u, v, w) = 5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)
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
        coef = Delta.get(mu, 0)
        if A - B != coef:
            bad += 1
            if bad <= 3:
                print('MISMATCH mu=', [E[i] for i in mu], 'A,B,coef=', A, B, coef)
                for (F, G) in pairs:
                    print('   F=', [E[i] for i in F], cls[F], '| G=', [E[i] for i in G], cls[G])
    print('bad buckets', bad, 'of', len(buckets))


if __name__ == '__main__':
    main()
