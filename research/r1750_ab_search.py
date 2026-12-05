# -*- coding: utf-8 -*-
"""R1750: exhaustive + adversarial search for counterexamples to (AB)
       BB' >= A D_I  (the I-block inequality of R1749-E).

(AB) would give  Delta >= E^2 + E(A+E+B+B') - A D_II ; its failure or truth is
decided here on
  (1) ALL labelled graphs with n <= 5 (exhaustive, simple graphs),
  (2) all trees / unicyclic graphs up to n = 8 (sampled when large),
  (3) random sparse (multi)graphs n = 6..10,
  (4) adversarial families built to make the attachment counts (p,q) of the
      I-atoms POSITIVELY correlated (the only way (AB) can fail, since
      BB' - A D_I = (1/2) sum_{a,b} x_a x_b (p_a-p_b)(q_b-q_a) / X ).

Report: per family, number of adjacent pairs, number of (AB) failures, and an
explicit witness (graph, pair, polynomial) for the first failure found.

usage: python research/r1750_ab_search.py [mode] [budget]
   mode = quick | full
"""
from __future__ import annotations
import io, json, os, random, sys, time
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as R
from r1748_coeff_kahn import polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def ab_poly(n, es, e, f):
    """return (ok, poly BB'-A*D_I, info dict) or None if pair not adjacent."""
    at = R.atoms(n, es, e, f)
    if at is None:
        return None
    A = [0]; B = [0]; Bp = [0]; E = [0]; DI = [0]; DII = [0]
    pmax = 0
    nzpq = 0
    for kind, pp, qq, xx in at:
        if kind == 'I':
            A = R.padd(A, xx)
            B = R.padd(B, R.pshift(xx, 1, pp))
            Bp = R.padd(Bp, R.pshift(xx, 1, qq))
            DI = R.padd(DI, R.pshift(xx, 2, pp * qq))
            pmax = max(pmax, pp, qq)
            if pp * qq:
                nzpq += 1
        else:
            E = R.padd(E, xx)
            DII = R.padd(DII, R.pshift(xx, 1, pp))
            pmax = max(pmax, pp)
    d = R.psub(polymul(B, Bp), polymul(A, DI))
    d = R.ptrim(list(d))
    return (all(c >= 0 for c in d), d, dict(pmax=pmax, nzpq=nzpq))


def scan_family(tag, graphs, rep, store_witness=True):
    npair = 0
    nfail = 0
    ntriv = 0          # pairs where pq == 0 for all atoms (then (AB) is BB'>=0)
    for (n, es) in graphs:
        m = len(es)
        for e in range(m):
            for f in range(e + 1, m):
                r = ab_poly(n, es, e, f)
                if r is None:
                    continue
                npair += 1
                ok, d, info = r
                if info['nzpq'] == 0:
                    ntriv += 1
                if not ok:
                    nfail += 1
                    if store_witness and len(rep['bad']) < 20:
                        rep['bad'].append(dict(tag=tag, n=n, edges=[list(x) for x in es],
                                               e=e, f=f, poly=d, minc=min(d), **info))
    rep['fams'].append(dict(tag=tag, graphs=len(graphs), pairs=npair, fails=nfail,
                            trivial=ntriv))
    print('  %-18s graphs=%4d pairs=%5d  fails=%3d  (pq=0 in %d)'
          % (tag, len(graphs), npair, nfail, ntriv), flush=True)


def all_graphs(n, connected_only=False):
    pool = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = []
    for mask in range(1 << len(pool)):
        es = [pool[i] for i in range(len(pool)) if (mask >> i) & 1]
        out.append((n, es))
    return out


def tree_random(n, rng):
    es = []
    for v in range(1, n):
        es.append((rng.randrange(v), v))
    return es


def unicyclic_random(n, rng):
    es = tree_random(n, rng)
    pool = [(i, j) for i in range(n) for j in range(i + 1, n)]
    have = set(tuple(sorted(x)) for x in es)
    cand = [x for x in pool if x not in have]
    es.append(rng.choice(cand))
    return es


def adversarial(n, rng):
    """graphs with two extra edges v-x, v-y plus parallel structures:
    u--x, w--y (so x in U and y in W simultaneously) and a third component
    so that atoms with both x,y outside U,W also occur."""
    # vertices: 0=u, 1=v, 2=w, 3=x, 4=y, 5..=extras
    es = [(0, 1), (1, 2), (1, 3), (1, 4)]
    mode = rng.randrange(6)
    if mode == 0:
        es += [(0, 3), (2, 4)]
    elif mode == 1:
        es += [(0, 3), (2, 4), (3, 4)]
    elif mode == 2:
        es += [(0, 3), (2, 4), (0, 5), (2, 5)]
    elif mode == 3:
        es += [(0, 3), (2, 4), (3, 5), (4, 5)]
    elif mode == 4:
        es += [(0, 3), (2, 4), (3, 5), (4, 5), (5, 2)]
    else:
        es += [(0, 3), (2, 4), (0, 4), (2, 3)]
    if n > 6:
        for z in range(6, n):
            es.append((rng.randrange(z), z))
    es = [x for x in es if max(x) < n]
    return es


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'quick'
    rng = random.Random(20261028)
    rep = dict(fams=[], bad=[])
    t0 = time.time()

    # (1) exhaustive n <= 5 (simple graphs, all)
    for n in (2, 3, 4, 5):
        scan_family('exh_n%d' % n, all_graphs(n), rep)
    print('  [%.1fs]' % (time.time() - t0), flush=True)

    # (2) trees and unicyclic
    for n in (6, 7, 8):
        gs = [(n, tree_random(n, rng)) for _ in range(60)]
        scan_family('tree_n%d' % n, gs, rep)
        gs = [(n, unicyclic_random(n, rng)) for _ in range(60)]
        scan_family('unicyc_n%d' % n, gs, rep)
    print('  [%.1fs]' % (time.time() - t0), flush=True)

    # (3) random sparse (multi)graphs
    for (n, m) in ((6, 8), (7, 10), (8, 12), (9, 13), (10, 15), (10, 18)):
        gs = []
        for _ in range(25 if mode == 'quick' else 60):
            gs.append((n, R.random_graph(n, m, rng)))
        scan_family('rand_%d_%d' % (n, m), gs, rep)
    for n, d in ((8, 3), (10, 3), (10, 4)):
        gs = []
        for _ in range(25 if mode == 'quick' else 60):
            es = R.random_regular(n, d, rng)
            if es:
                gs.append((n, es))
        scan_family('reg_%d_%d' % (n, d), gs, rep)
    print('  [%.1fs]' % (time.time() - t0), flush=True)

    # (4) adversarial
    for n in (6, 7, 8, 9, 10):
        gs = [(n, adversarial(n, rng)) for _ in range(40)]
        scan_family('adv_n%d' % n, gs, rep)
    # multi-edge adversarial: double edge v-x and v-y
    for n in (6, 8):
        gs = []
        for _ in range(40):
            es = [(0, 1), (1, 2), (1, 3), (1, 3), (1, 4), (1, 4), (0, 3), (2, 4)]
            if n > 5:
                es += [(5 % n, (5 + 1) % n), (1, (5 + 2) % n)]
            gs.append((n, es))
        scan_family('adv_mult_%d' % n, gs, rep)
    print('  [%.1fs]' % (time.time() - t0), flush=True)

    tot = sum(f['pairs'] for f in rep['fams'])
    fail = sum(f['fails'] for f in rep['fams'])
    print('\n[AB] pairs=%d  (AB)-failures=%d' % (tot, fail))
    io.open(os.path.join(OUT, 'r1750_ab_search.json'), 'w').write(
        json.dumps(rep, indent=1))
    print('saved ->', os.path.join(OUT, 'r1750_ab_search.json'))


if __name__ == '__main__':
    main()
