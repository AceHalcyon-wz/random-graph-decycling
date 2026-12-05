"""R2012/MTP probe: is Delta_ef a polynomial with NONNEG coefficients in all
edge weights outside {e,f} (with e,f unweighted = set to 1)?

Delta_ef(x) = Z_{G/e}(x) Z_{G/f}(x) - Z_G(x) Z_{G/ef}(x)

If true this is the multivariate master form of (TP^d) / (SUP); if false we
record the first counterexample.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')

def forests_masks(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out

def poly_of_forests(masks, orig_labels, slot, nvar):
    """orig_labels: original edge index of each position; slot: orig->var number."""
    d = defaultdict(int)
    for mask in masks:
        key = [0] * nvar
        for i, lab in enumerate(orig_labels):
            if lab in slot and (mask >> i) & 1:
                key[slot[lab]] += 1
        d[tuple(key)] += 1
    return dict(d)

def pmul_dict(A, B):
    out = defaultdict(int)
    for ka, va in A.items():
        for kb, vb in B.items():
            out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return dict(out)

def psub_dict(A, B):
    out = defaultdict(int, A)
    for k, v in B.items():
        out[k] -= v
    return {k: v for k, v in out.items() if v != 0}

def contract(n, edges, labels):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in labels:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    out = []
    keep = []
    for i, (a, b) in enumerate(edges):
        if i in labels:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x == y:
            continue
        out.append((x, y))
        keep.append(i)
    return len(verts), out, keep

def delta_multivar(n, edges, ie, jf):
    """returns dict exponent-tuple -> coeff, variables = all edges except ie,jf in order."""
    allidx = [i for i in range(len(edges)) if i not in (ie, jf)]
    slot = {e: k for k, e in enumerate(allidx)}
    res = {}
    for (lab, sgn) in (((), +1),):
        pass
    n0, e0, k0 = contract(n, edges, set())
    n1, e1, k1 = contract(n, edges, {ie})
    n2, e2, k2 = contract(n, edges, {jf})
    n3, e3, k3 = contract(n, edges, {ie, jf})
    def P(nn, ee, kk):
        masks = forests_masks(nn, ee)
        assert len(kk) == len(ee)
        return poly_of_forests(masks, kk, slot, len(allidx))
    A = pmul_dict(P(n1, e1, k1), P(n2, e2, k2))
    B = pmul_dict(P(n0, e0, k0), P(n3, e3, k3))
    return psub_dict(A, B)

def check(name, n, edges, ie, jf):
    D = delta_multivar(n, edges, ie, jf)
    neg = {k: v for k, v in D.items() if v < 0}
    print(name, 'edges', len(edges), 'monomials', len(D), 'neg', len(neg))
    if neg:
        for k in list(neg)[:5]:
            print('   NEG', k, neg[k])
    return len(neg) == 0, D

C3 = [(0, 1), (1, 2), (2, 0)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
C5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
P5 = [(0, 1), (1, 2), (2, 3), (3, 4)]  # path

if __name__ == '__main__':
    tests = [
        ('C3', 3, C3, 0, 1),
        ('C4', 4, C4, 0, 1),
        ('C5', 5, C5, 0, 1),
        ('C5nonadj', 5, C5, 0, 2),
        ('K4', 4, K4, 0, 3),
        ('K33', 6, K33, 0, 3),
        ('W4', 5, W4, 4, 5),
        ('path3', 4, P5, 0, 1),
    ]
    ok = 0
    for nm, n, E, ie, jf in tests:
        good, D = check(nm, n, E, ie, jf)
        ok += good
    print('MTP pass', ok, '/', len(tests))
