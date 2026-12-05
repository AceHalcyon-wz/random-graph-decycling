"""R1947 gate: VC-3 core + many full-neighbourhood twins are still VC-3;
Delta>=0 and (BL) hold by R1939-A/R1940-A (checked directly with the engine)."""
import sys, random
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

def dp(n, edges):
    return [int(x) for x in delta_poly(n, edges, 0, 1, 2)[0]]

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def shift(a, k): return [0] * k + a

def nonneg(a): return all(c >= 0 for c in a)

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

def run(trials=200, seed=53):
    rng = random.Random(seed)
    subs = [(0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)]
    bad = tot = bad2 = tot2 = 0
    for _ in range(trials):
        edges = []; z = 3
        for _ in range(2):
            for s in rng.choice(subs): edges.append((s, z))
            z += 1
        if not edges: continue
        S = rng.choice(subs)
        for _ in range(rng.randint(3, 6)):
            for s in S: edges.append((s, z))
            z += 1
        n = z
        if len(edges) > 13: continue
        d = dp(n, edges); tot += 1
        if not nonneg(d): bad += 1
        cand = [i for i, (a, b) in enumerate(edges) if (a < 3) != (b < 3)]
        if not cand: continue
        gi = rng.choice(cand); a, b = edges[gi]
        n2, e2 = contract(n, edges, gi)
        dH = dp(n, edges); dHg = dp(n, [e for i, e in enumerate(edges) if i != gi]); dHq = dp(n2, e2)
        Ssum = psub(padd(dH, shift(dHq, 2)), dHg)
        if Ssum[0] != 0: continue
        tot2 += 1
        if not nonneg(Ssum[1:]): bad2 += 1
    print('VC-3 core + twins: Delta>=0', tot - bad, '/', tot, ' (BL)', tot2 - bad2, '/', tot2)

if __name__ == '__main__':
    run()
