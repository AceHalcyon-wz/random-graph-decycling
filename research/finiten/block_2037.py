"""R2037: block (1-sum) factorization of the three-vertex connection form, with consistent slots.
H = C5 on 0..4  +  triangle (0,5,6).  Triple (u,v,w)=(2,0,3) inside C5, uv,vw not in E(H).
Claim: Delta3(H) = Z_triangle^2 * Delta3(C5)   (both computed with nv = 8 slots).
"""
import sys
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


n = 7
E = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (5, 6), (6, 0)]
NV = 8
l = list(range(len(E)))
s = {i: i for i in range(len(E))}
D, _ = delta3(n, E, l, s, NV, 2, 0, 3)

E5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
l5 = list(range(5))
s5 = {i: i for i in range(5)}
D5, _ = delta3(5, E5, l5, s5, NV, 2, 0, 3)

Et = [(0, 5), (5, 6), (6, 0)]
lt = list(range(3))
st = {i: 5 + i for i in range(3)}
Zt, _ = conn_sums(7, Et, lt, st, NV, [])
rhs = pmul_dict(D5, pmul_dict(Zt, Zt))

print('equal =', D == rhs, '| #mono', len(D), len(rhs), '| eval@1:', sum(D.values()), sum(rhs.values()), flush=True)
neg = sum(1 for x in D.values() if x < 0)
print('neg coeffs in Delta3(H):', neg, flush=True)
