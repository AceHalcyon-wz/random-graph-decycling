# -*- coding: utf-8 -*-
"""R2333 gate: verify  T_c(H) = sum_{S,T subset U} x^S x^T polar(v_S,v_T)
against the direct engine, on random graphs with |U| = 1,2 (exact dict equality).
"""
import sys, random, json
from collections import defaultdict
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')
from mtp_multi import Tc_multi

POW3 = [3 ** i for i in range(20)]


def vec_keep(edges, keep, nv, u, v, w):
    """class vector of the graph edges[keep] with variable index = keep position."""
    m = len(keep)
    out = [dict() for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[keep[i]]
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
                code += POW3[keep[i]]
        r = []
        for z in range(nv):
            q = z
            while par[q] != q:
                q = par[q]
            r.append(q)
        ru, rv, rw = r[u], r[v], r[w]
        k = 4 if ru == rv == rw else (1 if ru == rv else (2 if rv == rw else (3 if ru == rw else 0)))
        out[k][code] = out[k].get(code, 0) + 1
    return out


def vec_of(E, varidx, nv, u, v, w):
    m = len(E)
    out = [dict() for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = E[i]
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
                code += POW3[varidx[i]]
        r = []
        for z in range(nv):
            q = z
            while par[q] != q:
                q = par[q]
            r.append(q)
        ru, rv, rw = r[u], r[v], r[w]
        k = 4 if ru == rv == rw else (1 if ru == rv else (2 if rv == rw else (3 if ru == rw else 0)))
        out[k][code] = out[k].get(code, 0) + 1
    return out


def assemble(edges, nv, u, v, w, U):
    """contract S, delete U\\S -> base graph; build sum_{S,T} x^S x^T polar."""
    allidx = set(range(len(edges)))
    nonU = sorted(allidx - set(U))
    res = {}
    pieces = []
    for bits in range(1 << len(U)):
        S = [U[i] for i in range(len(U)) if bits >> i & 1]
        # contract S inside the kept graph (nonU edges) - but S edges are contracted, so
        # their endpoints are identified; non-U edges keep their variables.
        par = list(range(nv))
        for i in S:
            a, b = edges[i]
            ra, rb = a, b
            while par[ra] != ra:
                par[ra] = par[par[ra]]
                ra = par[ra]
            while par[rb] != rb:
                par[rb] = par[par[rb]]
                rb = par[rb]
            if ra != rb:
                par[ra] = rb

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        E2, keep2 = [], []
        for i in nonU:
            a, b = find(edges[i][0]), find(edges[i][1])
            if a != b:
                E2.append((a, b))
                keep2.append(i)
        vec = vec_of(E2, keep2, nv, find(u), find(v), find(w))
        pieces.append((bits, vec))
    for b1, v1 in pieces:
        for b2, v2 in pieces:
            # monomial x^{S1}+x^{S2} over U edges
            mon = 0
            for i in range(len(U)):
                e = ((b1 >> i) & 1) + ((b2 >> i) & 1)
                mon += e * POW3[U[i]]
            p2 = {}
            for X, Y, c in [(v1[1], v2[2], 1), (v1[1], v2[3], 1), (v1[2], v2[3], 1)]:
                for ka, va in X.items():
                    for kb, vb in Y.items():
                        p2[ka + kb] = p2.get(ka + kb, 0) + c * va * vb
            for ka, va in v1[3].items():
                for kb, vb in v2[3].items():
                    p2[ka + kb] = p2.get(ka + kb, 0) + va * vb
            for X, Y, c in [(v1[3], v2[0], 1)]:
                for ka, va in X.items():
                    for kb, vb in Y.items():
                        p2[ka + kb] = p2.get(ka + kb, 0) + c * va * vb
            for X, Y, c in [(v1[0], v2[4], -1)]:
                for ka, va in X.items():
                    for kb, vb in Y.items():
                        p2[ka + kb] = p2.get(ka + kb, 0) + c * va * vb
            for k, val in p2.items():
                res[k + mon] = res.get(k + mon, 0) + val
    # the polar convention gives 2B(v,v') summed as above = T_c  (2*polar doubles)
    return {k: v for k, v in res.items() if v != 0}


def main():
    rng = random.Random(9091)
    rep = {'checked': 0, 'ok': 0, 'fail': []}
    for nv, trials in [(5, 40), (6, 40)]:
        for _ in range(trials):
            for ushape in [(1,), (2,)]:
                U = [0]
                if len(ushape) == 2:
                    pass
                # build: terminals 0,1,2 ; non-terminals 3,4,(5)
                nonterm = list(range(3, nv))
                base = []
                for xx in nonterm:
                    for tt in (0, 1, 2):
                        if rng.random() < 0.6:
                            base.append((xx, tt))
                if len(nonterm) >= 2 and ushape == (2,):
                    Ue = [(nonterm[0], nonterm[1])]
                    if len(nonterm) >= 3 and rng.random() < 0.5:
                        Ue.append((nonterm[1], nonterm[2]))
                else:
                    Ue = [(nonterm[0], nonterm[1])]
                edges = base + Ue
                Uidx = list(range(len(base), len(edges)))
                for (u, v, w) in [(0, 1, 2)]:
                    lhs, _ = Tc_multi(edges, nv, u, v, w)
                    rhs = assemble(edges, nv, u, v, w, Uidx)
                    rep['checked'] += 1
                    if lhs == rhs:
                        rep['ok'] += 1
                    else:
                        if len(rep['fail']) < 4:
                            rep['fail'].append({'edges': edges, 'U': Uidx})
    print('fiber identity: checked', rep['checked'], 'exact match', rep['ok'],
          'fail', rep['checked'] - rep['ok'])
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\fiber_identity.json', 'w') as f:
        json.dump(rep, f, indent=1)


if __name__ == '__main__':
    main()
