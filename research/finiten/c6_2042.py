"""R2042: closed form of T on the 6-cycle C6 with alternating triple (u,v,w).
Gadget i (pair uv / uw / vw) has edges (p_i,q_i): A_i = 1 + p_i + q_i, B_i = p_i q_i.
Predicted (sympy algebra): T = A1^2 * A3^2 * B2 * (A2 + B2).
Verify against the exact polynomial engine on C6 with symbolic weights.
"""
import sys
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks

K = 6
# vertices: u=0, v=1, w=2 ; gadgets: uv via x=3, vw via y=4, wu via z=5
E = [(0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0)]
u, v, w = 0, 1, 2
nv = len(E)


def five(n, E, u, v, w):
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    m = len(E)
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(m):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {c: find(c) for c in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def Tform(f):
    T1 = pmul_dict(f['uv'], f['vw'])
    T2 = pmul_dict(f['uw'], f['d'])
    T3 = pmul_dict(f['5'], f['1'])
    T = {}
    for k in set(T1) | set(T2) | set(T3):
        x = T1.get(k, 0) + T2.get(k, 0) - T3.get(k, 0)
        if x:
            T[k] = x
    return T


def const(c):
    return {(0,) * nv: c}


def var(i):
    k = [0] * nv
    k[i] = 1
    return {tuple(k): 1}


def addp(*As):
    o = {}
    for A in As:
        for k, x in A.items():
            o[k] = o.get(k, 0) + x
    return {k: x for k, x in o.items() if x}


# gadget edge indices: uv = (0,1), vw = (2,3), wu = (4,5)
p = [var(0), var(2), var(4)]
q = [var(1), var(3), var(5)]
A = [addp(const(1), p[i], q[i]) for i in range(3)]
B = [pmul_dict(p[i], q[i]) for i in range(3)]

T = Tform(five(K, E, u, v, w))
# predicted: A1^2 A3^2 B2 (A2 + B2)
a1sq = pmul_dict(A[0], A[0])
a3sq = pmul_dict(A[2], A[2])
pred = pmul_dict(pmul_dict(pmul_dict(a1sq, a3sq), B[1]), addp(A[1], B[1]))
print('T == A1^2 A3^2 B2 (A2+B2) :', T == pred)
print('#mono T =', len(T), ' #mono pred =', len(pred))
neg = sum(1 for x in T.values() if x < 0)
print('negative coefficients in T:', neg)
