"""R1968: multigraph gates.
(a) Delta >=coeff 0 for adjacent non-parallel terminal pairs;
(b) shell gate S_0..S_3 >= 0 for t*Phi (BL shells) on multigraphs.
"""
import sys, itertools, random
import numpy as np
sys.path.insert(0, '.')
from type_engine import five_types, delta_poly
from cone_edges_phi_verify import contract_full
from phi_convention import five_term
from second_shell_electrical import connected


def fivevec(n, edges, u, v, w):
    return [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]


def sample_multigraph(n, rng, m):
    allp = list(itertools.combinations(range(n), 2))
    edges = []
    while len(edges) < m:
        e = rng.choice(allp)
        mult = rng.choice([1, 1, 1, 2, 2, 3])
        edges.extend([e] * mult)
    return edges[:m] if len(edges) >= m else edges


def main():
    rng = random.Random(1968)
    totD = badD = badId = 0
    totS = negS = 0
    for _ in range(1500):
        n = rng.randint(4, 7)
        m = rng.randint(n, min(12, n * (n - 1)))
        edges = sample_multigraph(n, rng, m)
        # keep only connected
        if not connected(n, edges):
            continue
        # (a) delta gate: choose vertex v with two distinct neighbours u,w s.t. uv, vw in E
        cands = []
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                cands.append((u, v, w))
        if cands:
            u, v, w = rng.choice(cands)
            d, ok, _ = delta_poly(n, edges, u, v, w)
            totD += 1
            if not ok:
                badId += 1
            if not np.all(d >= 0):
                badD += 1
        # (b) shell gate: choose g with at most one terminal endpoint
        gi = rng.randrange(len(edges))
        a, b = edges[gi]
        if rng.random() < 0.5:
            u = rng.choice([a, b])
            rest = [x for x in range(n) if x != u]
            rng.shuffle(rest)
            if len(rest) < 2:
                continue
            v, w = rest[0], rest[1]
        else:
            vs = list(range(n))
            rng.shuffle(vs)
            u, v, w = vs[0], vs[1], vs[2]
        if (u in (a, b)) + (v in (a, b)) + (w in (a, b)) > 1:
            continue
        if len({u, v, w}) < 3:
            continue
        n2, e2, img = contract_full(n, edges, gi)
        cH = fivevec(n, edges, u, v, w)
        cC = fivevec(n2, e2, img[u], img[v], img[w])
        P = [int(x) for x in five_term(cH, cC)]
        tP = [0] + P
        totS += 1
        if any((tP[2 * n - 4 - k] if 2 * n - 4 - k < len(tP) else 0) < 0 for k in range(4)):
            negS += 1
    print('delta gate cases', totD, 'delta<0', badD, 'identity-fail', badId)
    print('shell gate cases', totS, 'some shell<0', negS)


if __name__ == '__main__':
    main()
