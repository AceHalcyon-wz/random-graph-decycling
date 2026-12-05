"""R2003: end-to-end validation of (BL+) propagation through unmarked 2-sums.

Base G1 in {K4, K5, K33} with a BL-domain triple (e,f adjacent, g != uw);
G2 random unmarked graph glued at {s,t}. Check (BL+) three coefficients on the composite.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from mechanism_1992 import AB
from b_c_structure import padd, psub
from twosum_split_1992 import glue, rand_side

def K(n):
    return [(a, b) for a in range(n) for b in range(a + 1, n)]

def K33():
    return [(i, 3 + j) for i in range(3) for j in range(3)]

def triples(edges):
    m = len(edges)
    out = []
    for i in range(m):
        a, b = edges[i]
        for j in range(m):
            c, d = edges[j]
            if j == i or len({a, b} & {c, d}) != 1:
                continue
            v = list({a, b} & {c, d})[0]
            u = a if b == v else b
            w = c if d == v else d
            for k in range(m):
                if k in (i, j):
                    continue
                x, y = edges[k]
                if {x, y} == {u, w}:
                    continue
                out.append((i, j, k))
    return out

def nonneg(p):
    return all(x >= 0 for x in p)

def run_base(name, n1, e1, rng, tries=30):
    tr = triples(e1)
    rng.shuffle(tr)
    tr = tr[:20]
    ok = bad = 0
    for t in tr:
        i, j, k = t
        n2, e2 = rand_side(rng)
        nG, eG = glue(n1, e1, n2, e2)
        A, B, C = AB(nG, eG, i, j, k)
        D = psub([2 * x for x in A], B)
        W = psub(padd(A, C), B)
        if nonneg(A) and nonneg(D) and nonneg(W):
            ok += 1
        else:
            bad += 1
            print('  FAIL', name, t, list(A)[:5], list(D)[:5], list(W)[:5])
    print('%s base: triples %d ok %d bad %d' % (name, ok + bad, ok, bad))

def main():
    rng = random.Random(4321)
    run_base('K4', 4, K(4), rng)
    run_base('K5', 5, K(5), rng)
    run_base('K33', 6, K33(), rng)

if __name__ == '__main__':
    main()
