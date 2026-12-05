"""R1945 gate: (BL) on edges inside a VC-3 core, with trees attached at non-terminal cut vertices
(cut-vertex multiplicativity R1879-A reduces Phi to the g-block)."""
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

def run(trials=300, seed=37):
    rng = random.Random(seed)
    bad = tot = 0
    for _ in range(trials):
        k = rng.randint(2, 3); n = 3 + k; ncore = n
        subs = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
        edges = []
        for z in range(3, n):
            S = rng.choice(subs)
            for s in S: edges.append((s, z))
        if not edges: continue
        for _ in range(rng.choice([0, 1])):
            nts = [v for v in range(3, n)]
            if not nts: break
            cv = rng.choice(nts)
            for _ in range(rng.randint(1, 2)):
                x = n; n += 1
                edges.append((cv, x)); cv = x
        if len(edges) > 11 or n > 9: continue
        cand = [i for i, (a, b) in enumerate(edges) if (a < 3) != (b < 3) and b < ncore]
        if not cand: continue
        gi = rng.choice(cand); a, b = edges[gi]
        n2, e2 = contract(n, edges, gi)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        dH = dp(n, edges); dHg = dp(n, e3); dHq = dp(n2, e2)
        S = psub(padd(dH, shift(dHq, 2)), dHg)
        if S[0] != 0: continue
        tot += 1
        if not nonneg(S[1:]): bad += 1
    print('VC-3 core + trees at non-terminal cut vertices, (BL) at core edges:', tot - bad, '/', tot)

if __name__ == '__main__':
    run()
