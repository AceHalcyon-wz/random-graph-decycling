"""R1958: on cones, B(c(G-e),c(G/e)) >= 0 holds for apex edges but can fail for y-terminal
edges; the (BL) quantity at those edges is  t*B + 2 t^2 Delta(G/e)  (doubled-B convention)."""
import sys, random
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): out[i + j] += x * y
    return out

def nonneg(a): return all(c >= 0 for c in a)

def Q(c):
    A, B, Bp, E, D = c
    return psub(padd(pmul(padd(B, E), padd(Bp, E)), [0]), pmul(A, psub(D, E)))

def ft(n, edges): return [[int(x) for x in p] for p in five_types(n, edges, 0, 1, 2)]

def contract(n, edges, gi):
    a, b = edges[gi]
    mp = {x: x for x in range(n)}; mp[b] = a
    order = [x for x in range(n) if x != b]; idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == gi: continue
        x2, y2 = mp[x], mp[y]
        if x2 == y2: continue
        e2.append((idx[x2], idx[y2]))
    return len(order), e2

def Bfun(u, v):
    L = max(max(len(x) for x in u), max(len(x) for x in v))
    pad = lambda p: [int(x) for x in p] + [0] * (L - len(p))
    u2 = [pad(x) for x in u]; v2 = [pad(x) for x in v]; s = [padd(u2[j], v2[j]) for j in range(5)]
    return psub(psub(Q(s), Q(u2)), Q(v2))

def main(trials=200, seed=211):
    rng = random.Random(seed)
    subs = [(0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)]
    nbA = nA = nbT = nT = negB = negPhi = 0
    for _ in range(trials):
        T_list = [rng.choice(subs) for _ in range(rng.randint(1, 3))]
        n = 4 + len(T_list)
        edges = []
        for s in (0, 1, 2): edges.append((3, s))
        for j, T in enumerate(T_list):
            v = 4 + j
            edges.append((3, v))
            for s in T: edges.append((s, v))
        if len(edges) > 13: continue
        candA = [i for i, (a, b) in enumerate(edges) if a == 3 and b >= 4]
        candT = [i for i, (a, b) in enumerate(edges) if (a < 3 <= b) or (b < 3 <= a)]
        if candA:
            gi = rng.choice(candA)
            n2, e2 = contract(n, edges, gi)
            e3 = [e for i, e in enumerate(edges) if i != gi]
            nA += 1
            if not nonneg(Bfun(ft(n, e3), ft(n2, e2))): nbA += 1
        if candT:
            gi = rng.choice(candT)
            n2, e2 = contract(n, edges, gi)
            e3 = [e for i, e in enumerate(edges) if i != gi]
            u = ft(n, e3); v = ft(n2, e2)
            Bv = Bfun(u, v)
            nT += 1
            if not nonneg(Bv): negB += 1
            # Phi*t = t*B + 2 t^2 Delta(G/e)
            Phit = padd([0] + Bv, pmul([0, 0, 2], Q(v)))
            if not nonneg(Phit): negPhi += 1
    print('apex edges: B>=0', nA - nbA, '/', nA)
    print('y-terminal edges: B>=0', nT - negB, '/', nT, '; Phi*t>=0', nT - negPhi, '/', nT)

if __name__ == '__main__':
    main()
