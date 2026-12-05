"""R1969: adversarial search for a negative coefficient of Delta (Kahn k=2) on 3-connected graphs."""
import sys, itertools, random
import numpy as np
sys.path.insert(0, '.')
from type_engine import delta_poly, two_connected


def min_coeff(n, edges, tries=6, rng=None):
    """min over sampled adjacent terminal pairs of min coefficient of Delta."""
    rng = rng or random.Random(0)
    best = None
    cands = []
    for v in range(n):
        nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
        for u, w in itertools.combinations(nb, 2):
            cands.append((u, v, w))
    if not cands:
        return None
    for _ in range(min(tries, len(cands))):
        u, v, w = rng.choice(cands)
        d, ok, _ = delta_poly(n, edges, u, v, w)
        if not ok:
            return (10 ** 9, None)
        m = int(np.min(d))
        if best is None or m < best[0]:
            best = (m, (u, v, w))
    return best


def main():
    rng = random.Random(1969)
    gmin = None
    for n in [7, 8, 9]:
        allp = list(itertools.combinations(range(n), 2))
        for restart in range(3):
            m = rng.randint(n + 2, min(len(allp), n + 7))
            edges = rng.sample(allp, m)
            if not two_connected(n, edges):
                continue
            cur = min_coeff(n, edges, rng=rng)
            if cur is None:
                continue
            for it in range(60):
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
                if len(cand) < n or not two_connected(n, cand):
                    continue
                b = min_coeff(n, cand, tries=4, rng=rng)
                if b is None:
                    continue
                if b[0] < cur[0]:
                    edges, cur = cand, b
            if gmin is None or cur[0] < gmin[0]:
                gmin = (cur[0], n, sorted(edges), cur[1])
                print('best mincoeff %d n=%d m=%d term=%s' % (gmin[0], gmin[1], len(gmin[2]), gmin[3]), flush=True)
                print('  edges', gmin[2], flush=True)
    print('FINAL min coefficient over search:', gmin[0])


if __name__ == '__main__':
    main()
