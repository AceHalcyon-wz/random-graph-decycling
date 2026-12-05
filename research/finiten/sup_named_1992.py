"""R2004: (SUP) on named dense graphs (K5, K6, K33, Petersen, W5)."""
import sys, random
sys.path.insert(0, '.')
from hessian_1992 import Delta, nonneg
from b_c_structure import padd, psub

def K(n):
    return [(a, b) for a in range(n) for b in range(a + 1, n)]

def K33():
    return [(i, 3 + j) for i in range(3) for j in range(3)]

def petersen():
    e = [(i, (i + 1) % 5) for i in range(5)]
    e += [(i, 5 + i) for i in range(5)]
    e += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return e

def wheel(n):
    e = [(0, i) for i in range(1, n + 1)]
    e += [(i, i % n + 1) for i in range(1, n + 1)]
    return e

def adjacent_pairs(edges):
    out = []
    m = len(edges)
    for i in range(m):
        a, b = edges[i]
        for j in range(m):
            if j == i:
                continue
            c, d = edges[j]
            if len({a, b} & {c, d}) == 1:
                out.append((i, j))
    return out

def run(name, n, edges, rng, cases=8):
    pairs = adjacent_pairs(edges)
    rng.shuffle(pairs)
    ok = bad = 0
    for (i, j) in pairs[:cases]:
        others = [x for x in range(len(edges)) if x not in (i, j)]
        if len(others) < 2:
            continue
        h1, h2 = rng.sample(others, 2)
        dpp = Delta(n, edges, i, j, (h1, h2), 1, 1)
        dpm = Delta(n, edges, i, j, (h1, h2), 1, -1)
        dmp = Delta(n, edges, i, j, (h1, h2), -1, 1)
        dmm = Delta(n, edges, i, j, (h1, h2), -1, -1)
        H4 = psub(padd(dpp, dmm), padd(dpm, dmp))
        H = [x // 4 for x in H4]
        if nonneg(H):
            ok += 1
        else:
            bad += 1
            print('  FAIL', name, (i, j), (h1, h2), H[:8])
    print('%s: (SUP) cases %d ok %d bad %d' % (name, ok + bad, ok, bad))

def main():
    rng = random.Random(246810)
    run('K5', 5, K(5), rng)
    run('K6', 6, K(6), rng, cases=6)
    run('K33', 6, K33(), rng)
    run('Petersen', 10, petersen(), rng, cases=4)
    run('W5', 6, wheel(5), rng)

if __name__ == '__main__':
    main()
