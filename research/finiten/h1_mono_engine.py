"""R1971: independent check of H1 edge-addition monotonicity using the authoritative engine.
H1(X) = [t^{2n-5}] Delta(X) computed by type_engine.delta_poly (subset enumeration)."""
import sys, itertools, random
import numpy as np
sys.path.insert(0, '.')
from type_engine import delta_poly
from second_shell_electrical import connected


def h1_engine(n, edges, term):
    d, ok, _ = delta_poly(n, edges, *term)
    if not ok:
        return None
    idx = 2 * n - 5
    return int(d[idx]) if 0 <= idx < len(d) else 0


def main():
    rng = random.Random(1970)
    tot = dec = 0
    worst = None
    for _ in range(400):
        n = rng.randint(5, 8)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(allp) - 1, n + 7))
        edges = rng.sample(allp, m)
        if not connected(n, edges):
            continue
        cands = []
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                cands.append((u, v, w))
        if not cands:
            continue
        u, v, w = rng.choice(cands)
        h0 = h1_engine(n, edges, (u, v, w))
        if h0 is None:
            continue
        non = [e for e in allp if e not in edges]
        if not non:
            continue
        g = rng.choice(non)
        edges2 = edges + [g]
        h1 = h1_engine(n, edges2, (u, v, w))
        if h1 is None:
            continue
        tot += 1
        if h1 < h0:
            dec += 1
            if worst is None or h1 - h0 < worst[0]:
                worst = (h1 - h0, n, sorted(edges), g, (u, v, w), h0, h1)
    print('engine-monotonicity: pairs', tot, 'decreases', dec)
    if worst:
        print('worst', worst)


if __name__ == '__main__':
    main()
