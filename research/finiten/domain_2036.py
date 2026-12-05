"""R2036b: domain of the three-vertex connection inequality.
(1) explicit counterexample outside the domain: H = C3, triple = its vertices (uv,vw in E(H)).
(2) valid-domain block factorization: H = C5 glued at a vertex to a triangle, triple inside C5
    with uv, vw not in E(H):  check Delta3(H) = Z_triangle^2 * Delta3(C5).
(3) broad gate restricted to uv,vw not in E(H).
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict
from conn_2035 import conn_sums


def delta3(n, E, labels, slot, nv, u, v, w):
    triples = [(u, v), (v, w), (u, w), (u, v, w)]
    Z, RS = conn_sums(n, E, labels, slot, nv, triples)
    A = pmul_dict(RS[(u, v)], RS[(v, w)])
    B = pmul_dict(Z, RS[(u, w)])
    C = pmul_dict(Z, RS[(u, v, w)])
    out = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            out[k] = val
    return out, Z


def prep(n, E, offset=0):
    labels = list(range(len(E)))
    slot = {i: offset + i for i in range(len(E))}
    return labels, slot


print('--- (1) counterexample outside domain ---', flush=True)
E3 = [(0, 1), (1, 2), (0, 2)]
l, s = prep(3, E3)
D, Z = delta3(3, E3, l, s, 3, 0, 1, 2)
print('C3 coeffs:', sorted(D.items())[:6], 'eval@1:', sum(D.values()), 'neg:', sum(1 for x in D.values() if x<0), flush=True)

print('--- (2) block factorization in-domain ---', flush=True)
# C5 on 0..4, triangle on 0,5,6
E = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (5, 6), (6, 0)]
n = 7
l, s = prep(n, E)
D, _ = delta3(n, E, l, s, len(E), 2, 0, 3)
E5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
l5, s5 = prep(5, E5)
D5, _ = delta3(5, E5, l5, s5, 5, 2, 0, 3)
Et = [(0, 5), (5, 6), (6, 0)]
lt = list(range(3))
st = {i: 5 + i for i in range(3)}
Zt, _ = conn_sums(7, Et, lt, st, 8, [])
rhs = pmul_dict(D5, pmul_dict(Zt, Zt))
print('block gate (valid triple): equal =', D == rhs, '(monomials', len(D), 'vs', len(rhs), ')', flush=True)
print('  all-weights-1: Delta3(H) =', D.get((0,) * 8, 0), ' Zt^2*Delta3(C5) =', rhs.get((0,) * 8, 0), flush=True)

print('--- (3) broad in-domain gate ---', flush=True)
rng = random.Random(4242)
tot = bad = 0
for t in range(24):
    nn = rng.randint(3, 7)
    allE = [(a, b) for a in range(nn) for b in range(a + 1, nn)]
    rng.shuffle(allE)
    m = min(len(allE), rng.randint(3, 9))
    EE = allE[:m]
    ES = set(tuple(sorted(e)) for e in EE)
    l, s = prep(nn, EE)
    for tp in itertools.combinations(range(nn), 3):
        u, v, w = tp
        if tuple(sorted((u, v))) in ES or tuple(sorted((v, w))) in ES:
            continue
        D, _ = delta3(nn, EE, l, s, len(EE), u, v, w)
        tot += 1
        if any(x < 0 for x in D.values()):
            bad += 1
            print('NEG', nn, EE, tp, min(D.values()), flush=True)
print('in-domain triples', tot, 'negative', bad, flush=True)
