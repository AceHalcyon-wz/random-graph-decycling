"""R1997c: exhaustive (BL+) check for all 2-connected graphs on n=4,5 vertices.

All graphs, all terminal pairs (s<t), all BL-domain triples (e,f adjacent; g != closing edge).
Check A, 2A-B, A-B+C >= 0 coefficientwise.
"""
import sys, itertools
sys.path.insert(0, '.')
from mechanism_1992 import AB
from b_c_structure import padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def connected(n, edges, removed=set()):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        if a in removed or b in removed:
            continue
        adj[a].add(b); adj[b].add(a)
    start = next((v for v in range(n) if v not in removed), None)
    if start is None:
        return False
    seen = {start}; st = [start]
    while st:
        v = st.pop()
        for u in adj[v]:
            if u not in seen:
                seen.add(u); st.append(u)
    return len(seen) == n - len(removed)

def two_conn(n, edges):
    if not connected(n, edges):
        return False
    for v in range(n):
        if not connected(n, edges, {v}):
            return False
    return True

def run(n):
    allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
    tot = 0
    okA = okD = okW = 0
    fails = []
    graphs = 0
    for mask in range(1 << len(allp)):
        edges = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(edges) < n:
            continue
        if not two_conn(n, edges):
            continue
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
        for s in range(n):
            for t in range(s + 1, n):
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
                    if not (nonneg(A) and nonneg(D) and nonneg(W)) and len(fails) < 5:
                        fails.append((edges, (s, t), (i, j, k)))
    print('n=%d: 2-connected graphs %d, triples %d' % (n, graphs, tot))
    print('   A %d/%d, 2A-B %d/%d, A-B+C %d/%d' % (okA, tot, okD, tot, okW, tot))
    for f in fails:
        print('   fail', f)

if __name__ == '__main__':
    run(4)
    run(5)
