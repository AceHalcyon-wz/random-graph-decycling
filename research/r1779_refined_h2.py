# -*- coding: utf-8 -*-
"""R1779: why u_X != z_X(restricted to g-addable forests), and the refined kernel.

Contraction of g merges the component of g's neighbour into the component of
the terminal only when that terminal's component contains an endpoint of g.
So the type of F is NOT preserved: with
    S(F) = { t in {u,v,w} : comp_F(t) contains an endpoint of g },
the type in H' is tau+ = join(tau(F), S-blocks).  Hence (exact):
    (H2) = sum_{(tau,tau+), sigma} [ l(tau+) m(sigma) + m(tau+) l(sigma)
                                     - alpha(sigma) - alpha(tau+) ] * cw2 * cnt,
where l = 1[u≁v], m = 1[v≁w], alpha = 1[all separate], cnt = type counts on
forests of E0-g, cw2 = joint (tau,tau+) counts on g-addable forests.

The "naive" replacement tau+ = tau is FALSE; its difference is the merge term
(recorded as a no-go witness).  Gate + averaged form S(G) >= 0.

usage: python research/r1779_refined_h2.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1773_increment import type_polys  # noqa: E402

t = sp.symbols('t')
TYPES = ['A', 'B', 'Bp', 'E', 'D']
IDX = {k: i for i, k in enumerate(TYPES)}


def nonneg(p, D=48):
    P = sp.Poly(sp.expand(p), t) if sp.expand(p) != 0 else None
    return all((P.coeff_monomial(t ** k) if P is not None else 0) >= 0 for k in range(D))


def lflag(ty):
    return 1 if ty in ('A', 'Bp', 'E') else 0   # u≁v


def mflag(ty):
    return 1 if ty in ('A', 'B', 'E') else 0    # v≁w


def aflag(ty):
    return 1 if ty == 'A' else 0                # all separate


def merge_type(tau, S):
    """type after joining the terminals whose components carry g's endpoints."""
    # blocks of tau
    blocks = []
    if tau == 'A':
        blocks = [['u'], ['v'], ['w']]
    elif tau == 'B':
        blocks = [['u', 'v'], ['w']]
    elif tau == 'Bp':
        blocks = [['v', 'w'], ['u']]
    elif tau == 'E':
        blocks = [['u', 'w'], ['v']]
    else:
        blocks = [['u', 'v', 'w']]
    # merge all blocks that contain a terminal of S (S terminals become one block)
    if len(S) >= 2:
        keep = []
        merged = []
        for b in blocks:
            if any(x in S for x in b):
                merged += b
            else:
                keep.append(b)
        if merged:
            keep.append(merged)
        blocks = keep
    # classify
    for b in blocks:
        if len(b) == 3:
            return 'D'
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            pass
    joined = set()
    for b in blocks:
        if len(b) == 2:
            joined.add(tuple(sorted(b)))
    if ('u', 'v') in joined:
        return 'B'
    if ('v', 'w') in joined:
        return 'Bp'
    if ('u', 'w') in joined:
        return 'E'
    return 'A'


def forest_scan(n, E0, u, v, w, x, y):
    """counts: cnt[tau] over all forests; cw2[(tau,taup)] over g-addable forests."""
    cnt = {k: sp.Integer(0) for k in TYPES}
    cw2 = {(a, b): sp.Integer(0) for a in TYPES for b in TYPES}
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
        for i, (p, q) in enumerate(E0):
            if (mask >> i) & 1:
                k += 1
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
        if not ok:
            continue
        suv = find(u) == find(v)
        svw = find(v) == find(w)
        suw = find(u) == find(w)
        if suv and svw:
            tau = 'D'
        elif suv:
            tau = 'B'
        elif svw:
            tau = 'Bp'
        elif suw:
            tau = 'E'
        else:
            tau = 'A'
        cnt[tau] += t ** k
        rx, ry = find(x), find(y)
        if rx == ry:
            continue
        S = set()
        fu, fv, fw = find(u), find(v), find(w)
        names = {'u': fu, 'v': fv, 'w': fw}
        for nm, comp in names.items():
            if comp == rx or comp == ry:
                S.add(nm)
        taup = merge_type(tau, S)
        cw2[(tau, taup)] += t ** k
    return cnt, cw2


def h2_and_identity(n, E0, u, v, w, g):
    x, y = g
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    z00, z10, z01, zA = z
    u00, u10, u01, uA = uu
    H2 = sp.expand(u10 * z01 + u01 * z10 - u00 * zA - uA * z00)
    cnt, cw2 = forest_scan(n, E0, u, v, w, x, y)
    rhs = sp.Integer(0)
    naive = sp.Integer(0)
    for (tau, taup), cf in cw2.items():
        for sigma, cg in cnt.items():
            rhs += cf * cg * (lflag(taup) * mflag(sigma) + mflag(taup) * lflag(sigma)
                              - aflag(sigma) - aflag(taup))
            naive += cf * cg * (lflag(tau) * mflag(sigma) + mflag(tau) * lflag(sigma)
                                - aflag(sigma) - aflag(tau))
    return H2, sp.expand(rhs), sp.expand(naive - rhs), cnt, cw2


def families():
    out = []
    for nn in range(3, 8):
        n = nn + 2
        E = [(0, 2 + i) for i in range(nn)] + [(1, 2 + i) for i in range(nn)]
        out.append(('K2,%d' % nn, n, E))
    for nn in (3, 4):
        n = nn + 3
        E = [(i, 3 + j) for i in range(3) for j in range(nn)]
        out.append(('K3,%d' % nn, n, E))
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
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4)]
    out.append(('K4+pend', 5, E))
    E = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
    out.append(('dumbbell', 5, E))
    return out


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 83
    rng = random.Random(seed)
    rep = dict(id_ok=0, id_bad=0, naive_zero=0, naive_nonzero=0, avg_ok=0, avg_bad=0,
               medge=0, rows=[], fails=[])
    def run(name, n, E):
        E = [tuple(sorted(e)) for e in E]
        if len(E) > 15:
            return
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        if not pairs:
            return
        for (e, f) in pairs:
            o = A.orient(E, e, f)
            if o is None:
                continue
            u, v, w, _ = o
            admiss = [i for i in range(len(E)) if i not in (e, f)
                      and E[i][0] not in (u, v, w) and E[i][1] not in (u, v, w)]
            if not admiss:
                continue
            S = sp.Integer(0)
            for gi in admiss:
                g = E[gi]
                E0 = [E[i] for i in range(len(E)) if i not in (e, f, gi)]
                H2, rhs, ndiff, cnt, cw2 = h2_and_identity(n, E0, u, v, w, g)
                if sp.expand(H2 - rhs) == 0:
                    rep['id_ok'] += 1
                else:
                    rep['id_bad'] += 1
                    if len(rep['fails']) < 4:
                        rep['fails'].append(dict(kind='id', name=name, e=E[e], f=E[f], g=g))
                if sp.expand(ndiff) == 0:
                    rep['naive_zero'] += 1
                else:
                    rep['naive_nonzero'] += 1
                S = sp.expand(S + H2)
            rep['avg_ok' if nonneg(S) else 'avg_bad'] += 1
            rep['rows'].append(dict(name=name, n=n, e=E[e], f=E[f], ng=len(admiss),
                                    S=str(sp.factor(S)) if S != 0 else '0'))
    for (name, n, E) in families():
        run(name, n, E)
    for _ in range(ntrials):
        n = rng.randint(5, 7)
        E = A.random_graph(n, rng.randint(n, 2 * n), rng)
        run('rand', n, E)
    print('[refined identity] ok=%d bad=%d' % (rep['id_ok'], rep['id_bad']))
    print('[naive tau+=tau]  zero=%d nonzero=%d' % (rep['naive_zero'], rep['naive_nonzero']))
    print('[avg]             ok=%d bad=%d' % (rep['avg_ok'], rep['avg_bad']))
    bad = [r for r in rep['rows'] if not nonneg(sp.sympify(r['S']))]
    print('avg-bad rows:', len(bad))
    for r in rep['rows'][:10]:
        print('  %-12s e=%s f=%s ng=%d S=%s' % (r['name'], r['e'], r['f'], r['ng'],
                                                r['S'] if len(r['S']) < 80 else r['S'][:78] + '...'))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1779_refined_h2.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1, default=str))
    print('saved ->', p)


if __name__ == '__main__':
    main()
