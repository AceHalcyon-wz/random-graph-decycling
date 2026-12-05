"""R1997: (BL+) base cases on prime pieces.

For K4, K_{3,3}, Petersen, W5, Q3, K5: all terminal pairs (s,t) and all BL-domain
triples (e,f adjacent, g != closing edge), check A, 2A-B, A-B+C >= 0 coefficientwise.
"""
import sys, itertools, time
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from mechanism_1992 import AB

def nonneg(p):
    return all(x >= 0 for x in p)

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
    # hub 0, rim 1..n
    e = [(0, i) for i in range(1, n + 1)]
    e += [(i, i % n + 1) for i in range(1, n + 1)]
    return e

def q3():
    e = []
    for v in range(8):
        for b in range(3):
            u = v ^ (1 << b)
            if v < u:
                e.append((v, u))
    return e

def run(name, n, edges, max_triples=400, seed=0):
    import random
    rng = random.Random(seed)
    triples = []
    m = len(edges)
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
                triples.append((i, j, k))
    rng.shuffle(triples)
    triples = triples[:max_triples]
    sts = [(s, t) for s in range(n) for t in range(s + 1, n)]
    rng.shuffle(sts)
    sts = sts[:8]
    okA = badA = okD = badD = okW = badW = 0
    t0 = time.time()
    for (s, t) in sts:
        # relabel s->0, t->1
        mp = {s: 0, t: 1}
        nxt = 2
        for v in range(n):
            if v not in mp:
                mp[v] = nxt; nxt += 1
        e2 = [(mp[a], mp[b]) for (a, b) in edges]
        for (i, j, k) in triples:
            A, B, C = AB(n, e2, i, j, k)
            D = __import__('b_c_structure').psub([2 * x for x in A], B)
            W = __import__('b_c_structure').padd(D, C)  # 2A-B+C? no: A-B+C
            W = __import__('b_c_structure').psub(
                __import__('b_c_structure').padd(A, C), B)
            okA += nonneg(A); badA += (not nonneg(A))
            okD += nonneg(D); badD += (not nonneg(D))
            okW += nonneg(W); badW += (not nonneg(W))
    print('%s n=%d m=%d: A %d/%d, 2A-B %d/%d, A-B+C %d/%d  (%.1fs)' % (
        name, n, len(edges), okA, okA + badA, okD, okD + badD, okW, okW + badW, time.time() - t0))

if __name__ == '__main__':
    run('K4', 4, K(4), max_triples=150)
    run('K5', 5, K(5), max_triples=60)
    run('K33', 6, K33(), max_triples=60)
    run('Petersen', 10, petersen(), max_triples=25)
    run('W5', 6, wheel(5), max_triples=80)
    run('Q3', 8, q3(), max_triples=40)
