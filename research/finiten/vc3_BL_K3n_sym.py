import sympy as sp
import itertools
from fractions import Fraction as Fr

t, n = sp.symbols('t n', positive=True)
lq = 1 + 3*t

PARTS = [(0,1,2), (0,0,1), (0,1,1), (0,1,0), (0,0,0)]
IDX = {p: i for i, p in enumerate(PARTS)}
def canon(p):
    m = {}; out = []
    for x in p:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)

def edge_step(v, a, b):
    out = [sp.expand(x) for x in v]
    for st, part in enumerate(PARTS):
        if part[a] == part[b]:
            continue
        q = canon(tuple(part[i] if part[i] != part[b] else part[a] for i in range(3)))
        tgt = IDX[q]
        out[tgt] = sp.expand(out[tgt] + t * v[st])
    return out

def mat(E):
    M = sp.zeros(5, 5)
    for (i, j), x in E.items():
        M[i, j] = x
    return M

Mq = mat({(0,0):lq,(0,1):t**2,(0,2):t**2,(0,3):t**2,(0,4):t**3,
          (1,1):lq,(1,4):2*t**2,(2,2):lq,(2,4):2*t**2,(3,3):lq,(3,4):2*t**2,(4,4):lq})
Nq = Mq - lq * sp.eye(5)

def mulN(v, N):
    return [sp.expand(sum(v[i] * N[i, j] for i in range(5))) for j in range(5)]

def Mq_power(v, k):
    v0 = [sp.expand(x) for x in v]
    v1 = mulN(v0, Nq)
    v2 = mulN(v1, Nq)
    return [sp.expand(lq**k * (v0[j] + k * v1[j] / lq + sp.binomial(k, 2) * v2[j] / lq**2)) for j in range(5)]

def Q(v):
    A, B, Bp, E, D = v
    return sp.expand(B*Bp + B*E + Bp*E + E**2 + A*E - A*D)

def polar(u, v):
    return sp.expand((Q([sp.expand(u[i] + v[i]) for i in range(5)]) - Q(u) - Q(v)) / 2)

s = lq
A_H = s**n
b_H = n * t**2 * s**(n-1)
D_H = sp.expand(n * t**3 * s**(n-1) + 3*n*(n-1)*t**4*s**(n-2))
cH = [A_H, b_H, b_H, b_H, D_H]

def c_contracted(xslot, k):
    fixed = [(0, 1), (0, 2)] if xslot == 0 else ([(0, 1), (1, 2)] if xslot == 1 else [(0, 2), (1, 2)])
    v = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for (a, b) in fixed:
        v = edge_step(v, a, b)
    return Mq_power(v, k)

def brute_types(edges, nv, u, vv, w, tt):
    m = len(edges); par = list(range(nv))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    res = [Fr(0)]*5
    for mask in range(1 << m):
        par[:] = list(range(nv)); ok = True; wgt = Fr(1)
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]; ra, rb = find(a), find(b)
                if ra == rb: ok = False; break
                par[ra] = rb; wgt *= tt
        if not ok: continue
        ru, rv, rw = find(u), find(vv), find(w)
        A_ = (ru != rv and rv != rw and ru != rw)
        if A_: res[0] += wgt
        elif ru == rv and rv != rw: res[1] += wgt
        elif rv == rw and ru != rv: res[2] += wgt
        elif ru == rw and rv != ru: res[3] += wgt
        else: res[4] += wgt
    return res

if __name__ == '__main__':
    # check contraction vectors against brute force for n=2,3 (K_{3,n}, g=(v,b))
    for nn in [2, 3]:
        k = nn - 1
        cvec = c_contracted(1, k)
        # build H/g explicitly: cover u=0,v=1,w=2 (v is merged with b -> vertex 1), B = 3..3+k-1
        # after contraction: vertices 0,1,2 plus k B-vertices; fixed edges (0,1),(1,2); each B adjacent to 0,1,2
        edges = [(0,1),(1,2)]
        nv = 3 + k
        for b in range(3, 3+k):
            edges += [(0,b),(1,b),(2,b)]
        bf = brute_types(edges, nv, 0, 1, 2, Fr(1))
        cv = [sp.simplify(cvec[i].subs(t, 1).subs(n, nn)) for i in range(5)]
        bfi = [int(x) for x in bf]
        cvi = [int(x) for x in cv]
        print('n=', nn, 'contraction vector match at t=1:', cvi == bfi, cvi, bfi)
    for xslot, nm in [(0, 'g=(u,b)'), (1, 'g=(v,b)'), (2, 'g=(w,b)')]:
        Phi = sp.factor(sp.simplify(polar(cH, c_contracted(xslot, n-1))))
        print(nm, 'Phi =', Phi)
