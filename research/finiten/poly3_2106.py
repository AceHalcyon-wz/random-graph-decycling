"""R2106: fast exact 3-terminal class polynomials via subset DP.

Uses the v-root fibre decomposition:
  Z = sum_W tree_H(W) t^(|W|-1) f(H[V-W])
and the terminal conditions, so that
  N = Z_1, A = M_uv, B = M_vw, C = M_uw, all as polynomials in t.
Then checks the two normal forms
  (I)  T = ab+ac+bc+Nc-Ne = AB+AC+BC - N(A+B+Z)
  (II) T = (AB-NZ) + c(A+B)
and prints class polynomials / factorisation of T.
"""
import sys
from fractions import Fraction
from itertools import combinations

def spanning_trees(n, E, W):
    """number of spanning trees of H[W] (integer, Kirchhoff)."""
    vs = sorted(W)
    k = len(vs)
    if k <= 1:
        return 1
    idx = {v: i for i, v in enumerate(vs)}
    L = [[0] * k for _ in range(k)]
    for (a, b) in E:
        if a in idx and b in idx:
            i, j = idx[a], idx[b]
            L[i][i] += 1; L[j][j] += 1
            L[i][j] -= 1; L[j][i] -= 1
    M = [row[:k-1] for row in L[:k-1]]
    # bareiss determinant
    sign = 1; prev = 1
    for i in range(k-1):
        if M[i][i] == 0:
            for r in range(i+1, k-1):
                if M[r][i] != 0:
                    M[i], M[r] = M[r], M[i]; sign = -sign; break
            else:
                return 0
        p = M[i][i]
        for r in range(i+1, k-1):
            for c in range(i+1, k-1):
                M[r][c] = (M[r][c]*p - M[r][i]*M[i][c]) // prev
        prev = p
        for r in range(i+1, k-1):
            M[r][i] = 0
    return sign * M[k-2][k-2] if k > 1 else 1

def polys(n, E):
    """f[W] = forest polynomial (dict deg->coeff) of H[W]; tree[W] = spanning tree count."""
    V = (1 << n) - 1
    tree = {}
    for W in range(1, 1 << n):
        if W & (W-1) == 0:
            tree[W] = 1
        else:
            s = {v for v in range(n) if (W >> v) & 1}
            tree[W] = spanning_trees(n, E, s)
    f = {0: {0: 1}}
    order = sorted(range(1, 1 << n), key=lambda w: bin(w).count('1'))
    for W in order:
        r = (W & -W).bit_length() - 1
        acc = {}
        sub = W
        # sum over W' subset of W containing r
        s = W
        while True:
            if (s >> r) & 1:
                rest = W & ~s
                tf = tree[s]
                if tf:
                    k = bin(s).count('1') - 1
                    for d, c in f[rest].items():
                        acc[d+k] = acc.get(d+k, 0) + tf*c
            if s == 0: break
            s = (s-1) & W
        f[W] = acc
    return f, tree

def classes(n, E, u, v, w, f, tree):
    V = (1 << n) - 1
    cu, cv, cw = 1 << u, 1 << v, 1 << w
    def sumover(req):
        acc = {}
        W = V
        s = V
        while True:
            if (s & req) == req:
                rest = V & ~s
                tf = tree[s]
                if tf:
                    k = bin(s).count('1') - 1
                    for d, c in f[rest].items():
                        acc[d+k] = acc.get(d+k, 0) + tf*c
            if s == 0: break
            s = (s-1) & V
        return acc
    Z = f[V]
    N = sumover(cu | cv | cw)
    A = sumover(cu | cv)
    B = sumover(cv | cw)
    C = sumover(cu | cw)
    def sub(P, Q):
        R = dict(P)
        for d, c in Q.items():
            R[d] = R.get(d, 0) - c
            if R[d] == 0: del R[d]
        return R
    def add(*Ps):
        R = {}
        for P in Ps:
            for d, c in P.items(): R[d] = R.get(d, 0) + c
        return {d: c for d, c in R.items() if c}
    def mul(P, Q):
        R = {}
        for d1, c1 in P.items():
            for d2, c2 in Q.items():
                R[d1+d2] = R.get(d1+d2, 0) + c1*c2
        return {d: c for d, c in R.items() if c}
    a = sub(A, N); b = sub(B, N); c = sub(C, N)
    e = sub(Z, add(N, a, b, c))
    return dict(Z=Z, N=N, A=A, B=B, C=C, a=a, b=b, c=c, e=e)

def norm(P):
    return {d: c for d, c in P.items() if c}

def check(n, E, u, v, w, verbose=False):
    f, tree = polys(n, E)
    cl = classes(n, E, u, v, w, f, tree)
    Z, N, A, B, C, a, b, c, e = cl['Z'], cl['N'], cl['A'], cl['B'], cl['C'], cl['a'], cl['b'], cl['c'], cl['e']
    def add(*Ps):
        R = {}
        for P in Ps:
            for d, x in P.items(): R[d] = R.get(d, 0) + x
        return norm(R)
    def sub(P, Q): return add(P, {d: -x for d, x in Q.items()})
    def mul(P, Q):
        R = {}
        for d1, x1 in P.items():
            for d2, x2 in Q.items():
                R[d1+d2] = R.get(d1+d2, 0) + x1*x2
        return norm(R)
    T1 = sub(add(mul(a,b), mul(a,c), mul(b,c), mul(N,c)), mul(N,e))
    T2 = sub(add(mul(A,B), mul(A,C), mul(B,C)), mul(N, add(A,B,Z)))
    T3 = add(sub(mul(A,B), mul(N,Z)), mul(c, add(A,B)))
    ok12 = (T1 == T2); ok13 = (T1 == T3)
    neg = [d for d, x in T1.items() if x < 0]
    if verbose:
        print('  Z=', Z); print('  a=', a, 'b=', b, 'c=', c, 'N=', N, 'e=', e)
        print('  T=', T1)
    return T1, ok12, ok13, neg, (Z,N,A,B,C,a,b,c,e)

if __name__ == '__main__':
    graphs = {
      'C3': (3, [(0,1),(1,2),(0,2)], (0,1,2)),
      'P3': (3, [(0,1),(1,2)], (0,1,2)),
      'C4': (4, [(0,1),(1,2),(2,3),(3,0)], (0,1,2)),
      'K4': (4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], (0,1,2)),
      'W4': (5, [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)], (0,1,2)),
      'K33': (6, [(a,3+b) for a in range(3) for b in range(3)], (0,1,3)),
      'Q3': (8, [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)], (0,1,6)),
      'tri+pend': (5, [(0,1),(1,2),(0,2),(0,3),(3,4)], (0,1,2)),
      'K5': (5, [(i,j) for i in range(5) for j in range(i+1,5)], (0,1,2)),
    }
    for name,(n,E,(u,v,w)) in graphs.items():
        T, ok12, ok13, neg, cl = check(n, E, u, v, w)
        print(f'{name}: T={T}  NF2={ok12} NF3={ok13} negdeg={neg}')
