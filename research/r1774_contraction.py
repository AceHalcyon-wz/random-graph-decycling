# -*- coding: utf-8 -*-
"""R1774: the first half of the monotonicity increment is Kahn on a contraction.

R1773-A split  Delta(G+g)-Delta(G) = t H2 + t^2 H1  with
    H1 = u10 u01 - u00 uA ,
where u_X counts the forests of E0+g that CONTAIN g and have type X.
Forests of E0+g containing g are in bijection with forests of the contraction
H' = (E0+g)/g (delete g by contracting it).  Hence

        (H1)  is exactly Kahn's inequality  z10 z01 >= z00 zA  for H' ,
        with the terminals u,v,w carried to H' .

The script verifies u_X == z_X(H') as polynomials (multiplicities kept: after
contraction parallel edges are MULTIPLE edges of H', loops are dropped since a
forest never contains a loop), for g avoiding the terminals and for g incident
to exactly one terminal.

usage: python research/r1774_contraction.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def z_polys(n, E, u, v, w):
    z = [sp.Integer(0)] * 4
    m = len(E)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k, ok = 0, True
        for i, (x, y) in enumerate(E):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        suv = find(u) == find(v)
        svw = find(v) == find(w)
        suw = find(u) == find(w)
        z[0] += t ** k
        if not suv:
            z[1] += t ** k
        if not svw:
            z[2] += t ** k
        if not suv and not svw and not suw:
            z[3] += t ** k
    return z


def contract_and_types(n, E0, g, u, v, w):
    a, b = g
    mp = list(range(n))
    mp[b] = a
    verts = sorted({mp[i] for i in range(n)})
    idx = {vv: i for i, vv in enumerate(verts)}
    E2 = []
    for (x, y) in E0:
        x2, y2 = idx[mp[x]], idx[mp[y]]
        if x2 == y2:
            continue
        E2.append((x2, y2))
    return len(verts), E2, idx[mp[u]], idx[mp[v]], idx[mp[w]]


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    rng = random.Random(seed)
    rep = dict(avoid_ok=0, avoid_bad=0, touch_ok=0, touch_bad=0, fails=[])
    for _ in range(ntrials):
        n = rng.randint(5, 7)
        E = A.random_graph(n, rng.randint(n, 2 * n), rng)
        Es = {tuple(sorted(x)) for x in E}
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            continue
        e, f = rng.choice(pairs)
        o = A.orient(E, e, f)
        if o is None:
            continue
        u, v, w, _ = o
        E0 = [E[i] for i in range(len(E)) if i not in (e, f)]
        non = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in Es]
        cand_avoid = [x for x in non if x[0] not in (u, v, w) and x[1] not in (u, v, w)]
        cand_touch = [x for x in non
                      if (x[0] in (u, v, w)) != (x[1] in (u, v, w))]
        for tag, cand in (('avoid', cand_avoid), ('touch', cand_touch)):
            if not cand:
                continue
            g = rng.choice(cand)
            z, uu = type_polys(n, E0, u, v, w, extra=g)
            n2, E2, u2, v2, w2 = contract_and_types(n, E0, g, u, v, w)
            zH = z_polys(n2, E2, u2, v2, w2)
            same = all(sp.expand(uu[i] - zH[i]) == 0 for i in range(4))
            if tag == 'avoid':
                rep['avoid_ok' if same else 'avoid_bad'] += 1
            else:
                rep['touch_ok' if same else 'touch_bad'] += 1
            if not same and len(rep['fails']) < 4:
                rep['fails'].append(dict(tag=tag, n=n, uvw=[u, v, w], g=g,
                                         u=[str(x) for x in uu], zH=[str(x) for x in zH]))
    print('[CONTRACTION] g avoids terminals: ok=%d bad=%d ; g touches one terminal: ok=%d bad=%d'
          % (rep['avoid_ok'], rep['avoid_bad'], rep['touch_ok'], rep['touch_bad']))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1774_contraction.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
