"""R2006: (TP) robustness on 3-connected graphs n=7..9 (k=2 and k=3)."""
import sys, random, itertools
sys.path.insert(0, '.')
from hessian_1992 import Delta, nonneg, _pm
from sup3_1992 import Z3
from b_c_structure import padd, psub

def is3conn(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    def conn(rem):
        start = next((v for v in range(n) if v not in rem), None)
        if start is None:
            return False
        seen = {start}; st = [start]
        while st:
            v = st.pop()
            for u in adj[v]:
                if u not in rem and u not in seen:
                    seen.add(u); st.append(u)
        return len(seen) == n - len(rem)
    if not conn(set()):
        return False
    for r in (1, 2):
        for rem in itertools.combinations(range(n), r):
            if not conn(set(rem)):
                return False
    return True

def rand3(rng, nlo=7, nhi=9):
    n = rng.randint(nlo, nhi)
    allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = rng.randint(n + 2, min(len(allp), n + 5))
    for _ in range(300):
        e = rng.sample(allp, m)
        if is3conn(n, e):
            return n, e
    return None

def Dgen(n, edges, ie, jf, specials, ws):
    Ze = Z3(n, edges, specials, ws, (ie,)); Zf = Z3(n, edges, specials, ws, (jf,))
    Z0 = Z3(n, edges, specials, ws, ()); Zef = Z3(n, edges, specials, ws, (ie, jf))
    return psub(_pm(Ze, Zf), _pm(Z0, Zef))[2:]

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

def mixed(n, edges, i, j, h, rng):
    """mixed derivative at weight 0 over the edges in h (|h| = 2 or 3)."""
    k = len(h)
    acc = None
    for sg in itertools.product([1, -1], repeat=k):
        prod = 1
        for x in sg:
            prod *= x
        d = Dgen(n, edges, i, j, tuple(h), sg)
        term = [prod * x for x in d]
        acc = term if acc is None else padd(acc, term)
    div = 2 ** k
    assert all(x % div == 0 for x in acc)
    return [x // div for x in acc]

def main():
    rng = random.Random(5551234)
    graphs = 0
    tot2 = ok2 = tot3 = ok3 = 0
    while graphs < 12:
        res = rand3(rng)
        if not res:
            continue
        n, edges = res
        graphs += 1
        pairs = adjacent_pairs(edges)
        if not pairs:
            continue
        rng.shuffle(pairs)
        for (i, j) in pairs[:4]:
            others = [x for x in range(len(edges)) if x not in (i, j)]
            if len(others) >= 2:
                h = rng.sample(others, 2)
                H = mixed(n, edges, i, j, h, rng)
                tot2 += 1
                if nonneg(H):
                    ok2 += 1
                else:
                    print('  k2 FAIL', n, edges, (i, j), tuple(h), H[:6])
            if len(others) >= 3:
                h = rng.sample(others, 3)
                H = mixed(n, edges, i, j, h, rng)
                tot3 += 1
                if nonneg(H):
                    ok3 += 1
                else:
                    print('  k3 FAIL', n, edges, (i, j), tuple(h), H[:6])
    print('3-connected random: graphs %d, k=2 %d/%d, k=3 %d/%d' % (graphs, ok2, tot2, ok3, tot3))

if __name__ == '__main__':
    main()
