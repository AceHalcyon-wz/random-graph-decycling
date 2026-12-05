# -*- coding: utf-8 -*-
"""R2369 probe: Gram/PSD hypothesis for the U-expansion of T_c.

T_c(H;x) = sum_{S,T in F(U)} x^S x^T B(v_S, v_T),
v(H) = sum_{S in F(U)} x^S v_S,  x^S = prod_{e in S} x_e.

H_S = contract S, delete U\\S ; v_S = five class counts (n,a,b,c,e) of H_S
with weight t on every non-U edge.

B(u,v) = u_a v_b + u_a v_c + u_b v_c + u_c v_c + u_c v_n - u_n v_e
so that B(v,v) = Q(v) = a b + a c + b c + c^2 + c n - n e = T_c.

Question: is the symmetric matrix M~_{ST} = (B(v_S,v_T)+B(v_T,v_S))/2
positive semidefinite at every t>0 (as a matrix of exact rationals)?

Class labels: n = u,v,w pairwise separated ; a = u~v only ; b = v~w only ;
c = u~w only ; e = u,v,w all connected.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

TERM = (0, 1, 2)
LAB = ('n', 'a', 'b', 'c', 'e')


def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


def union(p, a, b):
    ra, rb = find(p, a), find(p, b)
    if ra != rb:
        p[rb] = ra
        return True
    return False


def forest_class(nv, edges, terms=TERM):
    """return class label if edges form a forest, else None."""
    p = list(range(nv))
    for (a, b) in edges:
        if find(p, a) == find(p, b):
            return None
        union(p, a, b)
    u, v, w = (find(p, t) for t in terms)
    if u != v and v != w and u != w:
        return 'n'
    if u == v and v == w:
        return 'e'
    if u == v:
        return 'a'
    if v == w:
        return 'b'
    return 'c'


def class_polys(nv, edges, terms=TERM):
    """dict label -> dict degree -> integer count (forests of that edge count)."""
    cnt = {L: {} for L in LAB}
    m = len(edges)
    for mask in range(1 << m):
        sub = [edges[i] for i in range(m) if (mask >> i) & 1]
        cl = forest_class(nv, sub, terms)
        if cl is None:
            continue
        d = len(sub)
        cnt[cl][d] = cnt[cl].get(d, 0) + 1
    return cnt


def contract(nv, edges, mus):
    """contract the multigraph edges `mus` ; return (new vertex count, edge list)."""
    p = list(range(nv))
    for (a, b) in mus:
        union(p, a, b)
    reps = sorted(set(find(p, i) for i in range(nv)))
    idx = {r: i for i, r in enumerate(reps)}
    out = []
    for (a, b) in edges:
        x, y = idx[find(p, a)], idx[find(p, b)]
        if x != y:
            out.append((x, y))
    return len(reps), out


def build_Hs(nv, E, U):
    """for every subset S of U (a forest because U must be a forest) return H_S."""
    res = []
    for mask in range(1 << len(U)):
        S = [U[i] for i in range(len(U)) if (mask >> i) & 1]
        rest = [e for e in E if e not in set(U)]
        ns, es = contract(nv, rest, S)
        # terminal images must stay distinct
        res.append((mask, S, ns, es))
    return res


def five(v):
    return [v[L] for L in LAB]


def Q(v):
    n, a, b, c, e = five(v)
    return a * b + a * c + b * c + c * c + c * n - n * e


def B(u, v):
    nu, au, bu, cu, eu = five(u)
    nv, av, bv, cv, ev = five(v)
    return au * bv + au * cv + bu * cv + cu * cv + cu * nv - nu * ev


def poly_eval(cnt, t):
    return sum(Fraction(coef) * (Fraction(t) ** d) for d, coef in cnt.items())


def label_eval(cls_cnt, t):
    return {L: poly_eval(cls_cnt[L], t) for L in LAB}


def matrix_stats(nv, E, U, tvals, verbose=False):
    Hs = build_Hs(nv, E, U)
    out = {}
    vs = []
    for (mask, S, ns, es) in Hs:
        c = class_polys(ns, es, TERM)
        vs.append(c)
    k = len(vs)
    for t in tvals:
        vals = [Q(label_eval(c, t)) for c in vs]
        M = [[Fraction(0)] * k for _ in range(k)]
        for i in range(k):
            for j in range(k):
                M[i][j] = (B(label_eval(vs[i], t), label_eval(vs[j], t))
                           + B(label_eval(vs[j], t), label_eval(vs[i], t))) / 2
        # exact PSD check by principal minors over Fraction
        psd, dets = exact_psd(M)
        out[str(t)] = dict(k=k, Qdiag=[int(x) if x.denominator == 1 else float(x) for x in vals],
                           psd=psd, diag_neg=sum(1 for x in vals if x < 0),
                           dets=[str(d) for d in dets])
        if verbose:
            print('t=', t, 'k=', k, 'PSD=', psd, ' diag<0:', out[str(t)]['diag_neg'])
    return out, vs


def exact_psd(M):
    """Sylvester criterion via exact interior determinants of leading blocks."""
    n = len(M)
    dets = []
    A = [[Fraction(0)] * n for _ in range(n)]
    ok = True
    for j in range(n):
        for i in range(n):
            A[i][j] = M[i][j]
        d = det_frac([[A[i][k] for k in range(j + 1)] for i in range(j + 1)])
        dets.append(d)
        if d < 0:
            ok = False
    return ok, dets


def det_frac(M):
    n = len(M)
    A = [row[:] for row in M]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        inv = Fraction(1) / A[i][i]
        for r in range(i + 1, n):
            if A[r][i] != 0:
                f = A[r][i] * inv
                for c in range(i, n):
                    A[r][c] -= f * A[i][c]
    return det


def main():
    rng_t = [Fraction(1), Fraction(2), Fraction(1, 2), Fraction(3), Fraction(10)]
    cases = {}

    # case A : U = single non-terminal edge (proved base case, sanity check)
    nvA = 6
    EA = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (3, 4)]
    UA = [(3, 4)]
    cases['A_single_edge'] = (nvA, EA, UA)

    # case B : U = path 3-4-5 (two edges)
    nvB = 6
    EB = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (3, 4), (4, 5)]
    UB = [(3, 4), (4, 5)]
    cases['B_path2'] = (nvB, EB, UB)

    # case C : U = path of three edges, no terminal-terminal edge
    nvC = 7
    EC = [(0, 1), (1, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (0, 6), (2, 6),
          (3, 4), (4, 5), (5, 6)]
    UC = [(3, 4), (4, 5), (5, 6)]
    cases['C_path3'] = (nvC, EC, UC)

    # case D : U = star K_{1,3} on non terminal vertices 3,4,5 with centre 6
    nvD = 7
    ED = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (0, 6),
          (6, 3), (6, 4), (6, 5)]
    UD = [(6, 3), (6, 4), (6, 5)]
    cases['D_star3'] = (nvD, ED, UD)

    res = {}
    for name, (nv, E, U) in cases.items():
        try:
            out, vs = matrix_stats(nv, E, U, rng_t, verbose=True)
            res[name] = dict(nv=nv, m=len(E), nU=len(U), t=out)
        except Exception as exc:   # noqa
            res[name] = dict(error=repr(exc))
            print(name, 'ERR', exc)
    print(json.dumps(res, indent=1)[:6000])


if __name__ == '__main__':
    main()
