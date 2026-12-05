"""R1997b: (BL+) on random 3-connected graphs n=7..9.

Sample random 3-connected graphs (via random edge sets filtered by 3-connectivity),
random terminal pairs and BL-domain triples; check A, 2A-B, A-B+C >= 0.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from mechanism_1992 import AB
from b_c_structure import padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def is_k_connected(n, edges, k):
    # brute force vertex connectivity via checking all cuts of size < k
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    def connected(removed):
        start = next((v for v in range(n) if v not in removed), None)
        if start is None:
            return False
        seen = {start}
        stack = [start]
        while stack:
            v = stack.pop()
            for u in adj[v]:
                if u not in removed and u not in seen:
                    seen.add(u); stack.append(u)
        return len(seen) == n - len(removed)
    if not connected(set()):
        return False
    for r in range(1, k):
        for removed in itertools.combinations(range(n), r):
            if not connected(set(removed)):
                return False
    return True

def rand3conn(rng, nlo=7, nhi=9):
    n = rng.randint(nlo, nhi)
    allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = rng.randint(n + 2, min(len(allp), n + 6))
    for _ in range(200):
        e = rng.sample(allp, m)
        if is_k_connected(n, e, 3):
            return n, e
    return None

def main():
    rng = random.Random(97531)
    tot = 0
    okA = okD = okW = 0
    ex = []
    graphs = 0
    while graphs < 25:
        res = rand3conn(rng)
        if not res:
            continue
        n, edges = res
        graphs += 1
        m = len(edges)
        triples = []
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
        if not triples:
            continue
        rng.shuffle(triples)
        triples = triples[:15]
        for _ in range(3):
            s, t = rng.sample(range(n), 2)
            mp = {s: 0, t: 1}
            nxt = 2
            for v in range(n):
                if v not in mp:
                    mp[v] = nxt; nxt += 1
            e2 = [(mp[a], mp[b]) for (a, b) in edges]
            for (i, j, k) in triples:
                A, B, C = AB(n, e2, i, j, k)
                D = psub([2 * x for x in A], B)
                W = psub(padd(A, C), B)
                tot += 1
                okA += nonneg(A); okD += nonneg(D); okW += nonneg(W)
                if not (nonneg(A) and nonneg(D) and nonneg(W)) and len(ex) < 3:
                    ex.append((n, edges, (s, t), (i, j, k), list(A)[:5], list(D)[:5], list(W)[:5]))
    print('3-connected random: graphs', graphs, 'triples', tot)
    print('A ok', okA, '2A-B ok', okD, 'A-B+C ok', okW)
    for e in ex:
        print(' fail:', e)

if __name__ == '__main__':
    main()
