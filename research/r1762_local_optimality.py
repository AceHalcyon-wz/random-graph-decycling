# -*- coding: utf-8 -*-
"""R1762: local-optimality lemma for maximum induced pseudoforests and the
extended excess-degree scan (GAP-94).

LEMMA (R1762-B, proved in the doc).  Let A' be a maximum induced pseudoforest
of a graph M and x not in A'.  Put de(x) = |N(x) & A'| and let t(x) be the
number of TREE components of M[A'] that contain a neighbour of x.  Then
        de(x) >= 2 + t(x).
Equivalently  Exc(A' + x) = max(0, de(x) - 1 - t(x)) >= 1, i.e. adding any
outside vertex destroys pseudoforrest-ness.  For a hyper-tie A = A' + x with
Exc = 1 the inequality is an equality, de(x) = 2 + t(x).

The script (a) verifies the lemma on families of graphs and (b) extends the
q_max scan of R1760-B to larger ER kernels (n_core <= 32, n_K <= 21).

usage: python research/r1762_local_optimality.py [mode] [cases] [seed]
       mode = lemma | qmax | all
"""
from __future__ import annotations
import io, json, os, random, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1757_chain_cut import is_pf, er_graph, core_two, decompose  # noqa: E402
from r1760_excess_degree import face_profile  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def max_pf_sets(n, E):
    best, S = -1, []
    for mask in range(1 << n):
        vs = [i for i in range(n) if (mask >> i) & 1]
        idx = {v: i for i, v in enumerate(vs)}
        Ke = [(idx[u], idx[v]) for (u, v) in E if (mask >> u) & 1 and (mask >> v) & 1]
        if is_pf(len(vs), Ke):
            if len(vs) > best:
                best, S = len(vs), [mask]
            elif len(vs) == best:
                S.append(mask)
    return best, S


def lemma_check(n, E):
    best, S = max_pf_sets(n, E)
    tot = bad = 0
    for Am in S:
        vs = [i for i in range(n) if (Am >> i) & 1]
        idx = {v: i for i, v in enumerate(vs)}
        Ke = [(idx[u], idx[v]) for (u, v) in E if (Am >> u) & 1 and (Am >> v) & 1]
        par = list(range(len(vs)))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        for (u, v) in Ke:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
        ec, vc = {}, {}
        for (u, v) in Ke:
            ec[find(u)] = ec.get(find(u), 0) + 1
        for i in range(len(vs)):
            vc[find(i)] = vc.get(find(i), 0) + 1
        tree = {r for r in vc if ec.get(r, 0) == vc[r] - 1}
        for x in range(n):
            if (Am >> x) & 1:
                continue
            nb = set()
            for (u, v) in E:
                if u == x and (Am >> v) & 1:
                    nb.add(v)
                if v == x and (Am >> u) & 1:
                    nb.add(u)
            de = len(nb)
            t = len({find(idx[y]) for y in nb if find(idx[y]) in tree})
            tot += 1
            if de < 2 + t:
                bad += 1
    return best, len(S), tot, bad


def families():
    F = [('K4',) + A.complete(4), ('K5',) + A.complete(5),
         ('K33',) + A.complete_bipartite(3, 3), ('K4chain3',) + A.k4_chain(3),
         ('diamond3',) + A.diamond_chain(3), ('theta235',) + A.theta(2, 3, 5),
         ('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6),
                           (2, 7), (3, 8), (4, 9), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)])]
    rng = random.Random(3)
    for (n, m) in ((9, 12), (10, 14), (11, 15)):
        F.append(('rand%d' % n, n, A.random_graph(n, m, rng)))
    return F


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 424242
    rep = {}
    if mode in ('lemma', 'all'):
        tot = bad = 0
        rows = []
        for (tag, n, E) in families():
            km, N, c, b = lemma_check(n, E)
            tot += c
            bad += b
            rows.append(dict(tag=tag, n=n, kmax=km, N=N, checks=c, bad=b))
            print('  %-11s n=%2d kmax=%2d N=%3d checks=%5d bad=%d' % (tag, n, km, N, c, b))
        rep['lemma'] = dict(checks=tot, bad=bad, rows=rows)
        print('[LEMMA] checks=%d bad=%d' % (tot, bad))
    if mode in ('qmax', 'all'):
        rng = random.Random(seed)
        rows = []
        t0 = time.time()
        while len(rows) < ncases and time.time() - t0 < 1500:
            G = er_graph(32, 3.0, rng)
            al, E = core_two(32, G)
            nv = len(al)
            if nv < 18 or nv > 30:
                continue
            mp = {v: i for i, v in enumerate(al)}
            Em = [(mp[u], mp[v]) for (u, v) in E]
            dec = decompose(nv, Em)
            if dec is None:
                continue
            branch, kedge, chains, sum_m = dec
            nK = len(branch)
            if nK > 21:
                continue
            km = {v: i for i, v in enumerate(branch)}
            Ke = [(km[u], km[v]) for (u, v) in kedge]
            Ch = [(km[u], km[v], m) for (u, v, m) in chains]
            pr = face_profile(nK, Ke, Ch)
            rows.append(dict(n_core=nv, nK=nK, mK=len(Ke), nch=len(Ch), **pr))
            print('  core n=%2d K n=%2d m=%2d ch=%2d kM=%2d NkM=%4d narg=%4d qmax=%d excs=%s (%.0fs)'
                  % (nv, nK, len(Ke), len(Ch), pr['kM'], pr['NkM'], pr['narg'],
                     pr['qmax'], pr['excs'], time.time() - t0), flush=True)
        rep['qmax'] = dict(cases=rows, qmax_values=[r['qmax'] for r in rows])
        print('[QMAX] %s' % [r['qmax'] for r in rows])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1762_local_optimality.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
