# -*- coding: utf-8 -*-
"""R2142-A: quotient form on the tree family (consistency with R1846-A).

R1846-A: for a tree T, Delta is an exact square, vanishing iff v lies on the u-w path
(v is the median). Check that the quotient form reproduces this, incl. trees where the
Steiner tree does not cover all edges.
"""
import sys
sys.path.insert(0, '.')
from r2141_quotient import poly, ident_map, pmul, padd


def delta_quot(n, E, u, v, w):
    P0 = poly(n, E)
    P1 = poly(n, E, ident_map(n, [(u, v)]))
    P2 = poly(n, E, ident_map(n, [(v, w)]))
    P3 = poly(n, E, ident_map(n, [(u, v), (v, w)]))
    return padd(pmul(P1, P2), pmul(P3, P0), -1)


def median_check(n, E, u, v, w):
    # unique paths in a tree via BFS
    def path(s, t):
        adj = {}
        for (a, b) in E:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        par = {s: None}
        st = [s]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in par:
                    par[y] = x
                    st.append(y)
        out = []
        cur = t
        while cur != s:
            out.append(cur)
            cur = par[cur]
        out.append(s)
        return set(out)
    return v in (path(u, w) & path(u, v) & path(v, w))


cases = [
    ('uv+vw',            [(0, 1), (1, 2)], (0, 1, 2)),
    ('star+pendant',     [(0, 1), (1, 2), (1, 3)], (0, 1, 2)),
    ('path u-v-w + tail',[(0, 1), (1, 2), (2, 3)], (0, 1, 2)),
    ('v off median',     [(0, 1), (1, 2), (2, 3)], (0, 3, 2)),
    ('T shape',          [(0, 1), (1, 2), (1, 3), (3, 4)], (0, 1, 4)),
]
for nm, E, (u, v, w) in cases:
    n = max(max(e) for e in E) + 1
    D = delta_quot(n, E, u, v, w)
    med = median_check(n, E, u, v, w)
    zero = (len(D) == 0)
    print(f'{nm}: n={n} median(v)={med}  Delta==0? {zero}  terms={len(D)}')
