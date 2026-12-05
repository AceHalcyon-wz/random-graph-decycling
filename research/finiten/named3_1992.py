"""R2007: (BL+) on more named 3-connected graphs: K44, W6, Heawood, 5-prism."""
import sys, random, time
sys.path.insert(0, '.')
from mechanism_1992 import AB
from b_c_structure import padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def K44():
    return [(i, 4 + j) for i in range(4) for j in range(4)]

def wheel(n):
    e = [(0, i) for i in range(1, n + 1)]
    e += [(i, i % n + 1) for i in range(1, n + 1)]
    return e

def heawood():
    # Heawood graph: vertices 0..13; standard construction:
    # cycle 0-1-2-...-13-0 plus chords i -- i+5 (mod 14) for even i
    e = [(i, (i + 1) % 14) for i in range(14)]
    e += [(i, (i + 5) % 14) for i in range(0, 14, 2)]
    return e

def prism(n):
    # n-prism: two n-cycles + matching
    e = [(i, (i + 1) % n) for i in range(n)]
    e += [(n + i, n + (i + 1) % n) for i in range(n)]
    e += [(i, n + i) for i in range(n)]
    return e

def adjacent_pairs(edges):
    out = []
    for i in range(len(edges)):
        a, b = edges[i]
        for j in range(len(edges)):
            if j == i:
                continue
            c, d = edges[j]
            if len({a, b} & {c, d}) == 1:
                out.append((i, j))
    return out

def run(name, n, edges, rng, cases=6):
    pairs = adjacent_pairs(edges)
    rng.shuffle(pairs)
    ok = bad = 0
    t0 = time.time()
    for (i, j) in pairs[:cases]:
        others = [x for x in range(len(edges)) if x not in (i, j)]
        if not others:
            continue
        k = rng.choice(others)
        A, B, C = AB(n, edges, i, j, k)
        D = psub([2 * x for x in A], B)
        W = psub(padd(A, C), B)
        if nonneg(A) and nonneg(D) and nonneg(W):
            ok += 1
        else:
            bad += 1
            print('  FAIL', name, (i, j, k), list(A)[:5], list(D)[:5], list(W)[:5])
    print('%s n=%d m=%d: %d/%d (%.1fs)' % (name, n, len(edges), ok, ok + bad, time.time() - t0))

def main():
    rng = random.Random(31415)
    run('K44', 8, K44(), rng, cases=8)
    run('W6', 7, wheel(6), rng, cases=8)
    run('prism5', 10, prism(5), rng, cases=6)
    run('Heawood', 14, heawood(), rng, cases=3)

if __name__ == '__main__':
    main()
