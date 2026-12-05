"""R1942 gate: direct engine verification of VC-3 (BL) on random VC-3 graphs
(no transfer product: build graph, compute Phi via deletion-contraction identity
with five_types on H, H-g, H/g)."""
import sys, itertools, random
import numpy as np
import sympy as sp
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, delta_poly

t = sp.symbols('t')

def poly_of(arr):
    return sum(sp.Integer(int(c)) * t ** k for k, c in enumerate(arr))

def dpol(n, edges):
    return delta_poly(n, edges, 0, 1, 2)[0]

def contract(n, edges, g_idx):
    a, b = edges[g_idx]
    mapping = {x: x for x in range(n)}
    mapping[b] = a
    order = [x for x in range(n) if x != b]
    idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == g_idx: continue
        x2, y2 = mapping[x], mapping[y]
        if x2 == y2: continue
        e2.append((idx[x2], idx[y2]))
    return len(order), e2, {0: idx[0], 1: idx[1], 2: idx[2]}

def run(trials=120, seed=42):
    rng = random.Random(seed)
    bad = 0; tot = 0
    for _ in range(trials):
        k = rng.randint(1, 4)
        n = 3 + k
        edges = set()
        for z in range(3, n):
            for t_ in range(3):
                if rng.random() < 0.55: edges.add((t_, z))
        for a, b in itertools.combinations(range(3), 2):
            if rng.random() < 0.3: edges.add((a, b))
        edges = [e for e in edges if len(e) == 2]
        if not edges or len(edges) > 11: continue
        g_idx = rng.randrange(len(edges))
        a, b = edges[g_idx]
        if not (a < 3 <= b or b < 3 <= a): continue   # need exactly one terminal endpoint
        n2, e2, T = contract(n, edges, g_idx)
        e3 = [e for i, e in enumerate(edges) if i != g_idx]
        dH = poly_of(dpol(n, edges))
        dHg = poly_of(dpol(n, e3))
        dHq = poly_of(dpol(n2, e2))
        Phi = sp.cancel((dH - dHg + t ** 2 * dHq) / t)
        tot += 1
        ok = all(c >= 0 for c in sp.Poly(sp.expand(Phi), t).all_coeffs()) if Phi != 0 else True
        if not ok:
            bad += 1
            if bad <= 4: print('PHI NEG', n, edges, 'g', (a, b), sp.factor(Phi))
    print('direct engine VC-3 (BL) checks', tot, 'violations', bad)

if __name__ == '__main__':
    run()
