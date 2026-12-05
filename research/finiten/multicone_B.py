"""R1957 gate: B(c(G-e), c(G/e)) >= 0 on multicone pairs (apex multiplicities 0..2)."""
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

def Bp(u, v):
    L = max(max(len(x) for x in u), max(len(x) for x in v))
    pad = lambda p: [int(x) for x in p] + [0] * (L - len(p))
    u2 = [pad(x) for x in u]; v2 = [pad(x) for x in v]; s = [padd(u2[j], v2[j]) for j in range(5)]
    return psub(psub(Q(s), Q(u2)), Q(v2))

def main(trials=150, seed=191):
    rng = random.Random(seed)
    subs = [(0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)]
    bad = tot = 0
    for _ in range(trials):
        T_list = [rng.choice(subs) for _ in range(rng.randint(1, 3))]
        edges = []
        for t_ in (0, 1, 2):
            for _ in range(rng.randint(0, 2)): edges.append((3, t_))
        for j, T in enumerate(T_list):
            v = 4 + j
            for _ in range(rng.randint(0, 2)): edges.append((3, v))
            for s in T:
                for _ in range(rng.randint(1, 2)): edges.append((s, v))
        n = 4 + len(T_list)
        if len(edges) > 12 or not edges: continue
        cand = [i for i, (a, b) in enumerate(edges) if a == 3 and b >= 4]
        if not cand: continue
        gi = rng.choice(cand)
        n2, e2 = contract(n, edges, gi)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        tot += 1
        if not nonneg(Bp(ft(n, e3), ft(n2, e2))): bad += 1
    print('multicone B>=0:', tot - bad, '/', tot)

if __name__ == '__main__':
    main()
