"""Monotonicity checks with the authoritative Delta from type_engine.delta_poly.

Never re-derive Delta locally (D-196): import delta_poly / five_types.
Part A: terminal-star formula  Delta(G+x)-Delta(G) = t a_S(t) Q(c(G)) + (explicit nonneg)
Part B: random graphs, arbitrary x (all non-terminal), all terminal triples sampled
Part C: structured families (paths, cycles) with x attached to terminal subsets
"""
import sys, itertools, random, json
import numpy as np, sympy as sp

sys.path.insert(0, 'research/finiten')
from type_engine import five_types, delta_poly

t = sp.symbols('t')

def dpol(n, edges, terms):
    return delta_poly(n, edges, *terms)[0]

def poly_of(arr):
    return sum(sp.Integer(int(c)) * t ** k for k, c in enumerate(arr))

def diff_poly(n, edges, terms, x):
    d0 = dpol(n, edges, terms)
    keep = [y for y in range(n) if y != x]
    idx = {y: i for i, y in enumerate(keep)}
    e1 = [(idx[a], idx[b]) for (a, b) in edges if a != x and b != x]
    d1 = dpol(n - 1, e1, tuple(idx[s] for s in terms))
    L = max(len(d0), len(d1))
    return np.pad(d0, (0, L - len(d0))) - np.pad(d1, (0, L - len(d1)))

def violations(n, edges, terms):
    out = []
    for x in range(n):
        if x in terms:
            continue
        d = diff_poly(n, edges, terms, x)
        neg = [int(v) for v in d if v < 0]
        if neg:
            out.append((int(x), d.tolist()))
    return out

def partA():
    A, B, Bp, E, D = sp.symbols('A B Bp E D')
    Qc = (B + E) * (Bp + E) - A * (D - E)
    FORM = {
        (): sp.Integer(0),
        (0,): t * (t + 2) * Qc, (1,): t * (t + 2) * Qc, (2,): t * (t + 2) * Qc,
        (0, 1): 4 * t * (t + 1) * Qc, (1, 2): 4 * t * (t + 1) * Qc,
        (0, 2): 4 * t * (1 + t) * Qc + A ** 2 * t ** 2 * (1 + t) ** 2 + 2 * A * E * t ** 2 * (2 * t + 1),
        (0, 1, 2): 3 * t * (3 * t + 2) * Qc + A ** 2 * t ** 2 * (1 + t) ** 2 + 2 * A * E * t ** 2 * (3 * t + 1),
    }
    rng = random.Random(21)
    bad = 0; tot = 0
    for _ in range(150):
        n = rng.choice([4, 5, 6, 7])
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(2, min(len(pairs), 10))
        edges = rng.sample(pairs, m)
        S = tuple(sorted(rng.sample([0, 1, 2], rng.randint(0, 3))))
        e2 = edges + [(n, s) for s in S]
        d0 = dpol(n, edges, (0, 1, 2))
        d1 = dpol(n + 1, e2, (0, 1, 2))
        L = max(len(d0), len(d1))
        diff = np.pad(d1, (0, L - len(d1))) - np.pad(d0, (0, L - len(d0)))
        c0 = five_types(n, edges, 0, 1, 2)
        subs = {v_: poly_of(c0[i]) for i, v_ in enumerate([A, B, Bp, E, D])}
        want = sp.expand(FORM[S].subs(subs))
        tot += 1
        if sp.expand(want - poly_of(diff)) != 0:
            bad += 1
            if bad <= 3:
                print('A-FAIL', n, edges, S)
    print('A: terminal-star formula', tot - bad, '/', tot)

def partB(trials=600, seed=33):
    rng = random.Random(seed)
    bad = []; tot = 0
    for _ in range(trials):
        n = rng.choice([4, 5, 6, 7, 8])
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(n - 1, min(len(pairs), 13))
        edges = rng.sample(pairs, m)
        terms = tuple(rng.sample(range(n), 3))
        tot += 1
        v = violations(n, edges, terms)
        if v:
            bad.append({'n': n, 'edges': edges, 'terms': terms, 'x': v[0][0], 'diff': v[0][1]})
            if len(bad) <= 3:
                print('B-VIOL', n, edges, terms, 'x=', v[0][0])
    print('B: random monotonicity  violations', len(bad), '/', tot)
    return bad

def partC():
    bad = []; tot = 0
    def path(k): return [(i, i + 1) for i in range(k - 1)]
    def cyc(k): return [(i, (i + 1) % k) for i in range(k)]
    for k in range(3, 9):
        for E0, nm in [(path(k), 'path'), (cyc(k), 'cyc')]:
            for terms in itertools.combinations(range(k), 3):
                for r in range(0, 4):
                    for S in itertools.combinations(terms, r):
                        tot += 1
                        v = violations(k + 1, E0 + [(k, s) for s in S], terms)
                        if v:
                            bad.append({'family': nm, 'k': k, 'S': S, 'terms': terms, 'x': v[0][0]})
    print('C: structured  violations', len(bad), '/', tot)
    return bad

if __name__ == '__main__':
    partA()
    b = partB()
    c = partC()
    json.dump({'B': b, 'C': c}, open('research/finiten/mono_check.json', 'w'))
