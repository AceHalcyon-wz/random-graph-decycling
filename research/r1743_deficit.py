# -*- coding: utf-8 -*-
"""R1743: degree-deficit necessary condition for a pseudoforest deletion set.

For any A subset V with G[A] a pseudoforest and B = V \\ A:
    sum_{b in B} deg_G(b) - e(G[B]) = e(G) - e(G[A]) >= e(G) - |A|
because e(G[A]) = e(G) - sum_B deg + e(G[B]) and e(G[A]) <= |A|.
Hence   N_{k_max} <= #{ B : |B| = n - k_max,  sum_B deg - e(G[B]) >= e(G) - k_max } .
"""
import itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
K33 = [(i, 3 + j) for i in range(3) for j in range(3)]


def glue(r, block, share):
    n0 = max(max(u, v) for u, v in block) + 1
    n = n0
    E = [tuple(sorted(e)) for e in block]
    prev = share
    for _ in range(r - 1):
        remap = {share[0]: prev[0], share[1]: prev[1]}
        for v in range(n0):
            if v not in remap:
                remap[v] = n
                n += 1
        for (u, v) in block:
            a, b = remap[u], remap[v]
            e = (min(a, b), max(a, b))
            if e not in E:
                E.append(e)
        prev = (remap[share[0]], remap[share[1]])
    return n, E


def run(name, r, block, share, b, kmax):
    n, E = glue(r, block, share)
    m = len(E)
    d = [0] * n
    for (u, v) in E:
        d[u] += 1
        d[v] += 1
    D = m - kmax
    hits = []
    for B in itertools.combinations(range(n), b):
        S = sum(d[x] for x in B)
        eB = sum(1 for (u, v) in E if u in B and v in B)
        if S - eB >= D:
            hits.append(B)
    print('%-12s n=%2d m=%2d k_max=%2d b=%d D=%d  #candidates=%d  %s'
          % (name, n, m, kmax, b, D, len(hits), hits[:5]), flush=True)
    return len(hits)


def main():
    rep = {}
    for r in (2, 3, 4, 5):
        rep['K4_r%d' % r] = run('K4 r=%d' % r, r, K4, (0, 1), 2, 2 * r)
    for r in (2, 3):
        rep['K33_r%d' % r] = run('K33 r=%d' % r, r, K33, (0, 1), 4 * r - 4, None) \
            if False else None
    json.dump(rep, open(os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        'decycling_results', 'finiten', 'r1743_deficit.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
