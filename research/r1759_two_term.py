# -*- coding: utf-8 -*-
"""R1759: two-term split of the adjacent-pair Delta and the (i)+(ii) transfer.

Exact identity (R1749-B):   Delta = E^2 + d1 + d2
with
    d1 = B B' - A D_I          ("(i)" block; coefficient-nonneg 818/818)
    d2 = E(A+E+B+B') - A D_II  ("(ii)" block; coefficient-nonneg 640/818)

Question of this round: is  d1 + d2  already coefficient-nonnegative?
If yes, coefficient-level Kahn (Delta >= 0) follows from two independent
coefficient inequalities and the proof obligation moves to d1+d2 only.

Also reports, on the (ii)-failure face, the per-degree transfer
    need_k = max(0, -d2_k),  give_k = d1_k,
and whether d1_k >= need_k degreewise (a *pointwise* transfer, stronger than
the sum test) or only cumulatively.

usage: python research/r1759_two_term.py [nsamp_pairs] [seed]
"""
from __future__ import annotations
import json, os, random, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402

OUT = A.OUT


def two_term(n, edges, e, f):
    at = A.atoms(n, edges, e, f)
    PA = [0]; PB = [0]; PBp = [0]; PE = [0]; DI = [0]; DII = [0]
    for kind, pp, qq, xx in at:
        if kind == 'I':
            PA = A.padd(PA, xx)
            PB = A.padd(PB, A.pshift(xx, 1, pp))
            PBp = A.padd(PBp, A.pshift(xx, 1, qq))
            DI = A.padd(DI, A.pshift(xx, 2, pp * qq))
        else:
            PE = A.padd(PE, xx)
            DII = A.padd(DII, A.pshift(xx, 1, pp))
    d1 = A.psub(A.polymul(PB, PBp), A.polymul(PA, DI))
    d2 = A.psub(A.polymul(PE, A.padd(PA, A.padd(PE, A.padd(PB, PBp)))),
                A.polymul(PA, DII))
    d12 = A.padd(d1, d2)
    E2 = A.polymul(PE, PE)
    return dict(A=PA, B=PB, Bp=PBp, E=PE, DI=DI, DII=DII, d1=d1, d2=d2, d12=d12, E2=E2)


def fams(rng):
    F = []
    F.append(('K4',) + A.complete(4))
    F.append(('K5',) + A.complete(5))
    F.append(('K6',) + A.complete(6))
    F.append(('K33',) + A.complete_bipartite(3, 3))
    F.append(('K44',) + A.complete_bipartite(4, 4))
    F.append(('K4chain3',) + A.k4_chain(3))
    F.append(('K4chain4',) + A.k4_chain(4))
    F.append(('diamond3',) + A.diamond_chain(3))
    F.append(('diamond5',) + A.diamond_chain(5))
    for (a, b, c) in ((2, 2, 2), (3, 3, 3), (2, 3, 5), (4, 4, 4), (5, 5, 5)):
        F.append(('theta%d%d%d' % (a, b, c),) + A.theta(a, b, c))
    F.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
              [(i, i ^ 4) for i in range(8)]))
    F.append(('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5),
                               (1, 6), (2, 7), (3, 8), (4, 9), (5, 7), (7, 9),
                               (9, 6), (6, 8), (8, 5)]))
    for (n, m) in ((9, 12), (10, 14), (12, 16), (12, 18), (13, 18), (14, 20)):
        for s in range(2):
            F.append(('rand%d_%d_s%d' % (n, m, s), n, A.random_graph(n, m, rng)))
    for n, d in ((10, 3), (12, 3)):
        es = A.random_regular(n, d, rng)
        if es:
            F.append(('reg%d_%d' % (n, d), n, es))
    return F


def main():
    nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261028
    rng = random.Random(seed)
    rep = dict(pairs=0, d12_bad=0, d2_bad=0, d1_bad=0, point_transfer_bad=0,
               families=[], bad12=[])
    t0 = time.time()
    for (tag, n, es) in fams(rng):
        m = len(es)
        adj = []
        for e in range(m):
            for f in range(e + 1, m):
                if A.orient(es, e, f) is not None:
                    adj.append((e, f))
        pairs = adj if len(adj) <= nsamp else rng.sample(adj, nsamp)
        nb1 = nb2 = nb12 = npt = 0
        for (e, f) in pairs:
            r = two_term(n, es, e, f)
            rep['pairs'] += 1
            if any(c < 0 for c in r['d1']):
                nb1 += 1
                rep['d1_bad'] += 1
            if any(c < 0 for c in r['d2']):
                nb2 += 1
                rep['d2_bad'] += 1
            if any(c < 0 for c in r['d12']):
                nb12 += 1
                rep['d12_bad'] += 1
                if len(rep['bad12']) < 8:
                    rep['bad12'].append(dict(tag=tag, n=n, e=e, f=f, d12=r['d12'],
                                             d1=r['d1'], d2=r['d2'], E2=r['E2']))
            # pointwise transfer: d1_k >= max(0,-d2_k) for all k?
            L = max(len(r['d1']), len(r['d2']))
            ok = True
            for k in range(L):
                a1 = r['d1'][k] if k < len(r['d1']) else 0
                a2 = r['d2'][k] if k < len(r['d2']) else 0
                if a1 + min(0, a2) < 0:
                    ok = False
                    break
            if not ok:
                npt += 1
                rep['point_transfer_bad'] += 1
        rep['families'].append(dict(tag=tag, n=n, m=m, pairs=len(pairs),
                                    d1_bad=nb1, d2_bad=nb2, d12_bad=nb12, pt_bad=npt))
        print('  %-14s n=%2d m=%2d pairs=%3d  d1-bad=%3d d2-bad=%3d d12-bad=%3d  pt-bad=%3d (%.0fs)'
              % (tag, n, m, len(pairs), nb1, nb2, nb12, npt, time.time() - t0), flush=True)
    print('[TWO-TERM] pairs=%d d1-bad=%d d2-bad=%d d12-bad=%d point-transfer-bad=%d'
          % (rep['pairs'], rep['d1_bad'], rep['d2_bad'], rep['d12_bad'], rep['point_transfer_bad']))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1759_two_term.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
