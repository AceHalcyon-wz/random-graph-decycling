"""R1955 no-go: cone matrices M^(4)_S with z in S, applied to e(K_4), span dim 8 at length 1
but 15 (full) at length 2 -- no low-dimensional invariant subspace."""
import sys, itertools
import numpy as np
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def parts_of(k):
    out = []
    def rec(i, b):
        if i == k: out.append(tuple(b)); return
        for x in range(max(b) + 2 if b else 1): rec(i + 1, b + [x])
    rec(0, []); return out

P4 = parts_of(4); IDX4 = {p: i for i, p in enumerate(P4)}

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def indep(part, T): return len({part[s] for s in T}) == len(T)

def join4(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(4)))

def J(T):
    M = np.zeros((15, 15))
    for pj, p in enumerate(P4):
        if indep(p, T): M[IDX4[join4(p, T)], pj] += 1
    return M

def M4(S, tv):
    M = np.zeros((15, 15))
    for k in range(len(S) + 1):
        for T in itertools.combinations(sorted(S), k):
            M = M + tv ** k * J(T)
    return M

def e4(tv):
    edges = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    fs = five_types(4, edges, 0, 1, 2)
    P3 = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
    v = np.zeros(15)
    for i, p in enumerate(P3):
        q = tuple(list(p) + [max(p) + 1])
        coef = [int(x) for x in fs[i]]
        while len(coef) > 1 and coef[-1] == 0: coef.pop()
        v[IDX4[canon(q)]] += np.polyval(coef[::-1], tv)
    return v

if __name__ == '__main__':
    tv = 1.7
    e = e4(tv)
    Ss = [(3,), (0,3), (1,3), (2,3), (0,1,3), (0,2,3), (1,2,3), (0,1,2,3)]
    Ms = [M4(S, tv) for S in Ss]
    vecs = [e]
    for L in (1, 2, 3):
        new = [M @ v for v in vecs for M in Ms]
        vecs = vecs + new
        r = np.linalg.matrix_rank(np.array(vecs).T, tol=1e-9)
        print('products up to length', L, ': span dim =', r)
