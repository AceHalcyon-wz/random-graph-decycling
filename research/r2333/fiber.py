# -*- coding: utf-8 -*-
"""R2334-D: fiber structure of the U-edge expansion.

T_c(H) = sum_{S,T subset U} x^S x^T polar(v_S, v_T),
v_S = class vector of the BASE-CLASS graph  contract S, delete U\\S.
For |U|=2 the whole residual of the x_{h1}-slice is  P_{0,12} + P_{1,2} >= 0.
"""
import sys, random, json
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')
from mtp_multi import forest_data  # noqa


def vec_of(edges, nv, u, v, w, m, digits_global):
    """5-tuple of dicts over global base-3 codes (digits_global: list of powers)."""
    out = [dict() for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = a, b
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        code = 0
        for i in range(m):
            if mask >> i & 1:
                code += digits_global[i]
        r = []
        for x in range(nv):
            y = x
            while par[y] != y:
                y = par[y]
            r.append(y)
        ru, rv, rw = r[u], r[v], r[w]
        k = 4 if ru == rv == rw else (1 if ru == rv else (2 if rv == rw else (3 if ru == rw else 0)))
        out[k][code] = out[k].get(code, 0) + 1
    return out


def muladd(dst, A, B, coef):
    for ka, va in A.items():
        for kb, vb in B.items():
            k = ka + kb
            dst[k] = dst.get(k, 0) + coef * va * vb


def polar2(A, B):
    n1, a1, b1, c1, e1 = A
    n2, a2, b2, c2, e2 = B
    out = {}
    for X, Y in [(a1, b2), (a2, b1), (a1, c2), (a2, c1), (b1, c2), (b2, c1)]:
        muladd(out, X, Y, 1)
    muladd(out, c1, c2, 2)
    muladd(out, c1, n2, 1)
    muladd(out, c2, n1, 1)
    muladd(out, n1, e2, -1)
    muladd(out, n2, e1, -1)
    return {k: v for k, v in out.items() if v != 0}


def contract(edges, nv, S):
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    new = []
    for i, (a, b) in enumerate(edges):
        if i in S:
            continue
        ra, rb = find(a), find(b)
        if ra != rb:
            new.append((ra, rb))
    return new


def pieces(edges, nv, U, termvars):
    """for each S subset U (as frozenset of local positions in U) return vector of base graph."""
    mU = len(U)
    out = {}
    for bits in range(1 << mU):
        S = [U[i] for i in range(mU) if bits >> i & 1]
        # delete all U edges not in S, contract those in S
        E1 = [e for i, e in enumerate(edges) if i not in U or i in S]
        loc = [k for k, i in enumerate([j for j in range(len(edges)) if j not in U or j in S])]
        # build local edge list with local index -> global var index
        ed = []
        gi = []
        for k, i in enumerate([j for j in range(len(edges)) if j not in U or j in S]):
            ed.append(edges[i])
            gi.append(termvars[i])
        # contract S within ed (S given as global edge indices; map to local)
        ed2 = contract(ed, nv, [k for k, i in enumerate([j for j in range(len(edges)) if j not in U or j in S]) if i in S])
        keep = [gi[k] for k, i in enumerate([j for j in range(len(edges)) if j not in U or j in S]) if i not in S]
        # rebuild: edges ed2 correspond to the non-contracted non-deleted ones in order
        out[bits] = (ed2, keep)
    return out


def main():
    rng = random.Random(777)
    rep = {'cases': 0, 'A1neg': 0, 'A2neg': 0, 'sumneg': 0, 'ex': []}
    nv = 6
    # graph: terminals 0,1,2 ; non-terminals 3,4,5 ; U = {(3,4),(4,5)}
    for trial in range(40):
        base = []
        for x in (3, 4, 5):
            for t in (0, 1, 2):
                if rng.random() < 0.6:
                    base.append((x, t))
        U = [(3, 4), (4, 5)]
        edges = base + U
        # per-edge variable index (all edges get own variable for now)
        tv = list(range(len(edges)))
        pcs = pieces(edges, nv, [len(base), len(base) + 1], tv)
        vecs = {}
        for bits, (ed2, keep) in pcs.items():
            # global digit powers: variable j -> 3^{j}
            vecs[bits] = vec_with(ed2, nv, 0, 1, 2, keep)
        P00 = polar2(vecs[0], vecs[3])
        P12 = polar2(vecs[1], vecs[2])
        s = {}
        for k, v in list(P00.items()) + list(P12.items()):
            s[k] = s.get(k, 0) + v
        rep['cases'] += 1
        if any(c < 0 for c in P00.values()):
            rep['A1neg'] += 1
        if any(c < 0 for c in P12.values()):
            rep['A2neg'] += 1
        if any(c < 0 for c in s.values()):
            rep['sumneg'] += 1
            if len(rep['ex']) < 4:
                rep['ex'].append({'edges': edges, 'min': min(s.values())})
    print('cases', rep['cases'], 'P(0,12)<0:', rep['A1neg'], 'P(1,2)<0:', rep['A2neg'],
          'sum<0:', rep['sumneg'])
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\fiber.json', 'w') as f:
        json.dump(rep, f, indent=1)


def vec_with(edges, nv, u, v, w, varidx):
    out = [dict() for _ in range(5)]
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = a, b
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        code = 0
        for i in range(m):
            if mask >> i & 1:
                code += 3 ** varidx[i]
        r = []
        for x in range(nv):
            y = x
            while par[y] != y:
                y = par[y]
            r.append(y)
        ru, rv, rw = r[u], r[v], r[w]
        k = 4 if ru == rv == rw else (1 if ru == rv else (2 if rv == rw else (3 if ru == rw else 0)))
        out[k][code] = out[k].get(code, 0) + 1
    return out


if __name__ == '__main__':
    main()
