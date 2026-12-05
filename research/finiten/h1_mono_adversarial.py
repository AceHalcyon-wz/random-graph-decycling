"""R1971: adversarial search minimizing  H1(H+g) - H1(H)  (authoritative engine)."""
import sys, itertools, random
import numpy as np
sys.path.insert(0, '.')
from type_engine import delta_poly
from second_shell_electrical import connected


def h1(n, edges, term):
    d, ok, _ = delta_poly(n, edges, *term)
    if not ok:
        return None
    i = 2 * n - 5
    return int(d[i]) if 0 <= i < len(d) else 0


def best_pair(n, edges, rng):
    """Return (min over random terminal pairs of H1(H+g)-H1(H), term, g) for a random g."""
    non = [e for e in itertools.combinations(range(n), 2) if e not in edges]
    if not non:
        return None
    g = rng.choice(non)
    e2 = edges + [g]
    cands = []
    for v in range(n):
        nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
        for u, w in itertools.combinations(nb, 2):
            cands.append((u, v, w))
    if not cands:
        return None
    best = None
    for term in rng.sample(cands, min(6, len(cands))):
        a = h1(n, edges, term)
        b = h1(n, e2, term)
        if a is None or b is None:
            continue
        d = b - a
        if best is None or d < best[0]:
            best = (d, term, g)
    return best


def main():
    rng = random.Random(1971)
    gmin = None
    for n in [6, 7]:
        allp = list(itertools.combinations(range(n), 2))
        for restart in range(4):
            m = rng.randint(n, min(len(allp) - 1, n + 5))
            edges = rng.sample(allp, m)
            if not connected(n, edges):
                continue
            cur = best_pair(n, edges, rng)
            if cur is None:
                continue
            for it in range(80):
                cand = edges[:]
                if rng.random() < 0.5:
                    e = rng.choice(cand); f = rng.choice(allp)
                    if f not in cand:
                        cand.remove(e); cand.append(f)
                else:
                    e = rng.choice(allp)
                    if e in cand:
                        cand.remove(e)
                    else:
                        cand.append(e)
                if len(cand) < n or not connected(n, cand):
                    continue
                b = best_pair(n, cand, rng)
                if b is None:
                    continue
                if b[0] < cur[0]:
                    edges, cur = cand, b
            if gmin is None or cur[0] < gmin[0]:
                gmin = (cur[0], n, sorted(edges), cur[1], cur[2])
                print('best dH1 %d n=%d edges=%s term=%s g=%s' % (gmin[0], gmin[1], gmin[2], gmin[3], gmin[4]), flush=True)
    print('FINAL min dH1:', gmin[0])


if __name__ == '__main__':
    main()
