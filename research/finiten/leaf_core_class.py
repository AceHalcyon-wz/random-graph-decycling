"""R1943 gates: pendant law Delta(H)=(1+t)^2 Delta(H-x) for any non-terminal leaf x,
and coefficient-wise Delta>=0 for graphs whose non-terminal-leaf core is VC-3
(VC-3 core + random attached trees)."""
import sys, itertools, random
import sympy as sp
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

t = sp.symbols('t')

def dpol(n, edges):
    return delta_poly(n, edges, 0, 1, 2)[0]

def poly_of(a):
    return sum(sp.Integer(int(c)) * t ** k for k, c in enumerate(a))

def pendant_law(trials=200, seed=3):
    rng = random.Random(seed)
    bad = 0; tot = 0
    for _ in range(trials):
        n = rng.choice([4, 5, 6])
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(n - 1, min(len(pairs), 9))
        edges = rng.sample(pairs, m)
        y = rng.choice(range(3, n))
        d1 = poly_of(dpol(n + 1, edges + [(y, n)]))
        d2 = poly_of(dpol(n, edges))
        tot += 1
        if sp.expand(d1 - (1 + t) ** 2 * d2) != 0:
            bad += 1
    print('pendant law:', tot - bad, '/', tot)

def rand_vc3_tree(rng):
    edges = []; nt = 3
    for _ in range(rng.randint(1, 3)):
        z = nt; nt += 1
        subs = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
        for s in rng.choice(subs):
            edges.append((s, z))
    for _ in range(rng.randint(1, 3)):
        x = nt; nt += 1
        edges.append((rng.choice(range(nt - 1)), x))
    for a, b in [(0, 1), (1, 2), (0, 2)]:
        if rng.random() < 0.3: edges.append((a, b))
    return nt, edges

def core_class(trials=200, seed=19):
    rng = random.Random(seed)
    bad = 0; tot = 0
    for _ in range(trials):
        n, edges = rand_vc3_tree(rng)
        if len(edges) > 11: continue
        d = dpol(n, edges); tot += 1
        if any(c < 0 for c in d):
            bad += 1
            print('NEG', n, edges, list(map(int, d)))
    print('VC-3 core + trees Delta>=0:', tot - bad, '/', tot)

if __name__ == '__main__':
    pendant_law()
    core_class()
