import sympy as sp
import numpy as np, sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

t, n = sp.symbols('t n', positive=True)
lam = 1 + 4*t

def partitions(k):
    out = []
    def rec(i, blocks):
        if i == k:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out
PARTS = partitions(4)
IDX = {p: i for i, p in enumerate(PARTS)}
def canon(p):
    m = {}; out = []
    for x in p:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)

def build_M():
    M = sp.zeros(15, 15)
    for pi, part in enumerate(PARTS):
        for Tmask in range(16):
            T = [k for k in range(4) if (Tmask >> k) & 1]
            blocks = [part[k] for k in T]
            if len(blocks) != len(set(blocks)):
                continue
            rep = part[T[0]] if T else None
            newp = list(part)
            for k in T:
                newp = [rep if x == part[k] else x for x in newp]
            q = canon(tuple(newp))
            M[pi, IDX[q]] += t**len(T)
    return M

M = build_M()

def transfer_types(nn):
    v = [sp.Integer(0)] * 15
    v[IDX[(0, 1, 2, 3)]] = sp.Integer(1)
    for _ in range(nn):
        v = [sp.expand(sum(v[i] * M[i, j] for i in range(15))) for j in range(15)]
    pr = {}
    for pi, part in enumerate(PARTS):
        r = canon((part[0], part[1], part[2]))
        pr[r] = sp.expand(pr.get(r, sp.Integer(0)) + v[pi])
    return [sp.expand(pr.get(k, sp.Integer(0))) for k in [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]]

for nn in [1, 2]:
    tt = transfer_types(nn)
    H = [(a, b) for a in (0,1,2,3) for b in range(4, 4+nn)]
    dd = five_types(4+nn, H, 0, 1, 2)
    print('n', nn)
    for lab, x, y in zip('AB Bp E D'.split(), tt, dd):
        xs = list(map(int, [sp.Poly(x, t).coeff_monomial(t**k) for k in range(sp.Poly(x, t).degree()+1)]))
        ys = list(map(int, y))
        print('  ', lab, 'match' if xs == ys else 'DIFF', xs, ys)
