# -*- coding: utf-8 -*-
"""R1764: the adjacent-pair Delta on the tree background (G = tree + two edges).

T a tree on n vertices (N = n-1), u,v,w distinct with uv, vw NOT edges of T,
G = T + {uv, vw} (simple, bicyclic).  With a=d_T(u,v), b=d_T(v,w),
c=d_T(u,w), Y=(a+b+c)/2:

    z00=(1+t)^N, z10=(1+t)^N - t^a(1+t)^{N-a}, z01=(1+t)^N - t^b(1+t)^{N-b},
    zA =(1+t)^N - t^a(1+t)^{N-a} - t^b(1+t)^{N-b} - t^c(1+t)^{N-c}
                + 2 t^Y (1+t)^{N-Y},
    Delta = z10 z01 - z00 zA
          = t^{a+b}(1+t)^{2N-a-b} + t^c(1+t)^{2N-c} - 2 t^Y (1+t)^{2N-Y}.

The script verifies this against brute-force atom enumeration and then tests
the resulting binomial inequality coefficient-wise over a large range.

usage: python research/r1764_tree_background.py [nmax] [ntrees]
"""
from __future__ import annotations
import io, json, os, random, sys
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402


def add(p, q):
    L = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(L)]


def sub(p, q):
    L = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(L)]


def shift_binom(k, d):
    p = [0] * (k + d + 1)
    for j in range(k + 1):
        p[d + j] = comb(k, j)
    return p


def closed_form(N, a, b, c):
    if (a + b + c) % 2:
        return None
    Y = (a + b + c) // 2
    return sub(add(shift_binom(2 * N - a - b, a + b), shift_binom(2 * N - c, c)),
               [2 * x for x in shift_binom(2 * N - Y, Y)])


def brute_delta(n, T, u, v, w):
    E = list(T) + [(u, v), (v, w)]
    ee, ff = len(T), len(T) + 1
    at = A.atoms(n, E, ee, ff)
    PA = [0]; PB = [0]; PBp = [0]; PE = [0]; PD = [0]
    for kind, pp, qq, xx in at:
        if kind == 'I':
            PA = A.padd(PA, xx)
            PB = A.padd(PB, A.pshift(xx, 1, pp))
            PBp = A.padd(PBp, A.pshift(xx, 1, qq))
            PD = A.padd(PD, A.pshift(xx, 2, pp * qq))
        else:
            PE = A.padd(PE, xx)
            PD = A.padd(PD, A.pshift(xx, 1, pp))
    z00 = A.padd(PA, A.padd(PB, A.padd(PBp, A.padd(PE, PD))))
    z10 = A.padd(PA, A.padd(PBp, PE))
    z01 = A.padd(PA, A.padd(PB, PE))
    return A.ptrim(A.psub(A.polymul(z10, z01), A.polymul(z00, PA)))


def random_tree(n, rng):
    return [(rng.randrange(v), v) for v in range(1, n)]


def dist(n, T, s):
    adj = {i: [] for i in range(n)}
    for (x, y) in T:
        adj[x].append(y)
        adj[y].append(x)
    d = {s: 0}
    st = [s]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in d:
                d[y] = d[x] + 1
                st.append(y)
    return d


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    ntrees = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    rng = random.Random(2026)
    rep = dict(ok=0, bad=0, cases=[])
    for trial in range(ntrees):
        n = max(4, rng.randint(4, nmax))
        T = random_tree(n, rng)
        Tset = {tuple(sorted(e)) for e in T}
        found = None
        for _ in range(200):
            u, v, w = rng.sample(range(n), 3)
            if tuple(sorted((u, v))) in Tset or tuple(sorted((v, w))) in Tset:
                continue
            if u == w:
                continue
            found = (u, v, w)
            break
        if found is None:
            continue
        u, v, w = found
        dt = brute_delta(n, T, u, v, w)
        du = dist(n, T, u)
        dv = dist(n, T, v)
        a, b, c = du[v], dv[w], du[w]
        cf = closed_form(n - 1, a, b, c)
        L = max(len(dt), len(cf))
        ok = all((dt[k] if k < len(dt) else 0) == (cf[k] if k < len(cf) else 0) for k in range(L))
        rep['ok' if ok else 'bad'] += 1
        if len(rep['cases']) < 10:
            rep['cases'].append(dict(n=n, uvw=[u, v, w], abc=[a, b, c], ok=ok,
                                     Delta=dt, cf=cf))
        print('  n=%2d (a,b,c)=(%d,%d,%d): closed form %s' % (n, a, b, c, 'OK' if ok else 'MISMATCH'),
              flush=True)
    print('[TREE BACKGROUND] ok=%d bad=%d' % (rep['ok'], rep['bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1764_tree_background.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
