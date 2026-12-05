"""R1956 gate: multigraph cones (apex edge multiplicities 0..2 to terminals and to each y)
satisfy Delta >= 0 coefficient-wise (148/148)."""
import sys, random
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

def dp(n, edges):
    return [int(x) for x in delta_poly(n, edges, 0, 1, 2)[0]]

def nonneg(a): return all(c >= 0 for c in a)

def main(trials=200, seed=171):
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
        d = dp(n, edges); tot += 1
        if not nonneg(d): bad += 1
    print('multigraph cones Delta>=0:', tot - bad, '/', tot)

if __name__ == '__main__':
    main()
