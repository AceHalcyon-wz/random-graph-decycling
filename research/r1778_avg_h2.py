# -*- coding: utf-8 -*-
"""R1778: (H2) as a type-kernel sum, and the averaged-in-g form.

Facts to verify:
 (K1) With the five partition types (A:u|v|w, B:uv|w, B':vw|u, E:uw|v, D:uvw)
      and W_F = 1[g-endpoints disconnected in F], one has
        (H2) = sum_{F,G} W_F K(type F, type G),
        K(A,E)=K(E,A)=K(B,E)=K(E,B)=K(B',E)=K(E,B')=K(B,B')=1,
        K(E,E)=2, K(A,D)=K(D,A)=-1, else 0.
 (K2) The averaged form  S(G) := sum_{admissible g} (H2)(G,g) >= 0.

Here the z,u are computed on E0-g as background (R1775 convention).
usage: python research/r1778_avg_h2.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')


def nonneg(p, D=48):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def h2_of(n, E0del, u, v, w, g):
    z, uu = type_polys(n, E0del, u, v, w, extra=g)
    z00, z10, z01, zA = z
    u00, u10, u01, uA = uu
    return sp.expand(u10 * z01 + u01 * z10 - u00 * zA - uA * z00)


def type_counts(n, E0, u, v, w, W=None):
    """Return dict of five type counts (t-weighted) on forests of E0.
    If W=(p,q) given, restrict to forests where p,q are disconnected."""
    TYPES = ['A', 'B', 'Bp', 'E', 'D']
    cnt = {k: sp.Integer(0) for k in TYPES}
    m = len(E0)
    for mask in range(1 << m):
        par = list(range(n))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        k = 0
        ok = True
        for i, (x, y) in enumerate(E0):
            if (mask >> i) & 1:
                k += 1
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
        if not ok:
            continue
        if W is not None and find(W[0]) == find(W[1]):
            continue
        suv = find(u) == find(v)
        svw = find(v) == find(w)
        suw = find(u) == find(w)
        if suv and svw:
            typ = 'D'
        elif suv:
            typ = 'B'
        elif svw:
            typ = 'Bp'
        elif suw:
            typ = 'E'
        else:
            typ = 'A'
        cnt[typ] += t ** k
    return cnt


K = {('A', 'E'): 1, ('E', 'A'): 1, ('B', 'E'): 1, ('E', 'B'): 1,
     ('Bp', 'E'): 1, ('E', 'Bp'): 1, ('B', 'Bp'): 1, ('Bp', 'B'): 1,
     ('E', 'E'): 2, ('A', 'D'): -1, ('D', 'A'): -1}


def check_K1(n, E0, u, v, w, g):
    """verify (H2) = sum_{F,G} W_F K(F,G) over forests of E0 with g addable."""
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    z00, z10, z01, zA = z
    u00, u10, u01, uA = uu
    H2 = sp.expand(u10 * z01 + u01 * z10 - u00 * zA - uA * z00)
    cnt = type_counts(n, E0, u, v, w)
    cw = type_counts(n, E0, u, v, w, W=g)
    rhs = sp.Integer(0)
    for a in ['A', 'B', 'Bp', 'E', 'D']:
        for b in ['A', 'B', 'Bp', 'E', 'D']:
            if (a, b) in K:
                rhs += K[(a, b)] * cw[a] * cnt[b]
    return sp.expand(H2 - rhs)


def families(rng):
    """yield (name, n, E) structured graphs."""
    out = []
    # K_{2,n}
    for nn in range(3, 7):
        n = nn + 2
        E = [(0, 2 + i) for i in range(nn)] + [(1, 2 + i) for i in range(nn)]
        out.append(('K2,%d' % nn, n, E))
    # K_{3,n}
    for nn in (3, 4):
        n = nn + 3
        E = [(i, 3 + j) for i in range(3) for j in range(nn)]
        out.append(('K3,%d' % nn, n, E))
    # theta(a,b,c)
    for (a, b, c) in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3), (2, 2, 4), (3, 3, 4)]:
        E = []
        nid = 2
        paths = []
        for L in (a, b, c):
            cur = [0]
            for _ in range(L - 1):
                cur.append(nid)
                nid += 1
            cur.append(1)
            paths.append(cur)
        for cur in paths:
            for i in range(len(cur) - 1):
                E.append(tuple(sorted((cur[i], cur[i + 1]))))
        out.append(('theta%d%d%d' % (a, b, c), nid, E))
    # theta + chord on one path
    for (a, b, c) in [(3, 3, 3)]:
        E = []
        nid = 2
        paths = []
        for L in (a, b, c):
            cur = [0]
            for _ in range(L - 1):
                cur.append(nid)
                nid += 1
            cur.append(1)
            paths.append(cur)
        for cur in paths:
            for i in range(len(cur) - 1):
                E.append(tuple(sorted((cur[i], cur[i + 1]))))
        # add chord between middle of path1 and middle of path2
        p1, p2 = paths[0], paths[1]
        E.append(tuple(sorted((p1[len(p1) // 2], p2[len(p2) // 2]))))
        out.append(('theta333+chord', nid, sorted(set(E))))
    # K4 + pendant
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4)]
    out.append(('K4+pend', 5, E))
    # dumbbell: two triangles sharing a vertex
    E = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
    out.append(('dumbbell', 5, E))
    # figure-eight + edge
    E = [(0, 1), (1, 2), (2, 3), (3, 0), (1, 2), (2, 4), (4, 1)]
    out.append(('K4-ish', 5, sorted(set(E))))
    return out


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 71
    rng = random.Random(seed)
    rep = dict(k1_ok=0, k1_bad=0, avg_ok=0, avg_bad=0, single_ok=0, single_bad=0,
               rows=[], fails=[])

    def run(name, n, E):
        E = [tuple(sorted(x)) for x in E]
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            return
        # try all pairs, all admissible g
        for (e, f) in pairs:
            o = A.orient(E, e, f)
            if o is None:
                continue
            u, v, w, _ = o
            admiss = [i for i in range(len(E)) if i not in (e, f)
                      and E[i][0] not in (u, v, w) and E[i][1] not in (u, v, w)]
            if len(admiss) < 1:
                continue
            S = sp.Integer(0)
            per = []
            for gi in admiss:
                g = E[gi]
                E0 = [E[i] for i in range(len(E)) if i not in (e, f, gi)]
                d = check_K1(n, E0, u, v, w, g)
                if sp.expand(d) == 0:
                    rep['k1_ok'] += 1
                else:
                    rep['k1_bad'] += 1
                    if len(rep['fails']) < 4:
                        rep['fails'].append(dict(kind='K1', name=name, diff=str(d)))
                h = h2_of(n, E0, u, v, w, g)
                ok = nonneg(h)
                rep['single_ok' if ok else 'single_bad'] += 1
                per.append(dict(g=g, h2=str(sp.factor(h)), ok=ok))
                S = sp.expand(S + h)
            okS = nonneg(S)
            rep['avg_ok' if okS else 'avg_bad'] += 1
            rep['rows'].append(dict(name=name, n=n, e=E[e], f=E[f], uvw=[u, v, w],
                                    ng=len(admiss), S=str(sp.factor(S)), S_ok=okS,
                                    singles=per))

    for (name, n, E) in families(rng):
        run(name, n, E)

    for _ in range(ntrials):
        n = rng.randint(5, 7)
        E = A.random_graph(n, rng.randint(n, 2 * n), rng)
        run('rand', n, E)

    print('[K1] ok=%d bad=%d' % (rep['k1_ok'], rep['k1_bad']))
    print('[single] ok=%d bad=%d' % (rep['single_ok'], rep['single_bad']))
    print('[avg]    ok=%d bad=%d' % (rep['avg_ok'], rep['avg_bad']))
    badrows = [r for r in rep['rows'] if not r['S_ok']]
    print('avg-bad rows:', len(badrows))
    for r in badrows[:6]:
        print('  ', r['name'], r['n'], r['e'], r['f'], 'ng=%d' % r['ng'], r['S'])
    simple = [r for r in rep['rows'] if r['name'].startswith(('K2', 'K3', 'theta'))]
    for r in simple[:14]:
        print('  %-12s n=%d e=%s f=%s ng=%d S=%s' %
              (r['name'], r['n'], r['e'], r['f'], r['ng'], r['S'] if len(r['S']) < 90 else r['S'][:88] + '...'))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1778_avg_h2.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
