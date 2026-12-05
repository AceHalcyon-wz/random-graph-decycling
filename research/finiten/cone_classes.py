"""R1950 gates: z-hub = cone over a VC-3 graph. Mixed twin classes T_y subset {u,v,w};
Delta>=0 and (BL) on cone edges."""
import sys, random
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

def dp(n, edges):
    return [int(x) for x in delta_poly(n, edges, 0, 1, 2)[0]]

def nonneg(a): return all(c >= 0 for c in a)

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def build(T_list):
    edges = []; z = 3; n = 4
    for T in T_list:
        v = n; n += 1
        edges.append((3, v))
        for s in T: edges.append((s, v))
    return n, edges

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

def main(trials=120, seed=97):
    rng = random.Random(seed)
    classes = [(0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)]
    bad = tot = bad2 = tot2 = 0
    for _ in range(trials):
        T_list = [rng.choice(classes) for _ in range(rng.randint(1, 4))]
        n, edges = build(T_list)
        if len(edges) > 12: continue
        d = dp(n, edges); tot += 1
        if not nonneg(d): bad += 1
        cand = [i for i, (a, b) in enumerate(edges) if (a < 3) != (b < 3)]
        if not cand: continue
        gi = rng.choice(cand)
        n2, e2 = contract(n, edges, gi)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        S = psub(padd(d, [0, 0] + dp(n2, e2)), dp(n, e3))
        if S[0] != 0: continue
        tot2 += 1
        if not nonneg(S[1:]): bad2 += 1
    print('cone (z-hub) mixed classes: Delta>=0', tot - bad, '/', tot, ' (BL)', tot2 - bad2, '/', tot2)

if __name__ == '__main__':
    main()
