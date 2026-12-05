# -*- coding: utf-8 -*-
"""R1784: the parallel-column (fan) family -- exact square formula for (H2).

Graph: hubs s,t; pendants a,b at t; one column edge s-c0 plus g=t-c0;
core = internally disjoint s-t paths P_1..P_m of lengths L_i.
Terminals u=a, v=s, w=b; e=sa, f=sb.

Column algebra (r=0 for column 0, paths for i>=1):
    Y = prod_i Y_i,  Y_i = (1+t)^{L_i} - t^{L_i}
    X = sum_i t^{L_i} prod_{j!=i} Y_j          (at most one complete path)
and the five-type counts are
    Z=(1+t)^3(X+Y), D=t^2(1+t)X, E=t^2(1+t)Y, B=B'=t(1+t)X,
    Zh=(1+t)^2(X+(1+t)Y), Dh=t^2(X+tY), Eh=t^2 Y, Bh=B'h=t(X+tY).
Claim (universal in X,Y):   (H2) = 2 t^2 (1+t)^3 Y^2.

usage: python research/r1784_fan_family.py
"""
from __future__ import annotations
import io, json, os, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

t, X, Y = sp.symbols('t X Y')


def universal_identity():
    Zh = (1 + t) ** 2 * (X + (1 + t) * Y)
    Dh = t ** 2 * (X + t * Y)
    Eh = t ** 2 * Y
    Bh = t * (X + t * Y)
    Ah = sp.expand(Zh - Dh - Eh - 2 * Bh)
    Zp = (1 + t) ** 3 * (X + Y)
    Dp = t ** 2 * X * (1 + t)
    Ep = t ** 2 * Y * (1 + t)
    Bp = t * X * (1 + t)
    Ap = sp.expand(Zp - Dp - Ep - 2 * Bp)
    H2 = sp.expand(Ap * (Eh - Dh) + Ah * (Ep - Dp) + Bp * (Bh + Eh)
                   + Bh * (Bp + Ep) + Bp * Eh + Bh * Ep + 2 * Ep * Eh)
    target = 2 * t ** 2 * (1 + t) ** 3 * Y ** 2
    return sp.factor(sp.simplify(H2 - target))


def build_fan(Ls):
    """vertices: 0=s, 1=t, 2=a, 3=b, 4=c0, then path internals."""
    E = [(0, 2), (0, 3), (1, 2), (1, 3), (1, 4), (0, 4)]
    nid = 5
    for L in Ls:
        cur = [0]
        for _ in range(L - 1):
            cur.append(nid)
            nid += 1
        cur.append(1)
        for i in range(len(cur) - 1):
            E.append(tuple(sorted((cur[i], cur[i + 1]))))
    return nid, [tuple(sorted(x)) for x in E]


def brute(Ls):
    import r1749_vertex_atoms as Ao
    from r1773_increment import type_polys
    n, E = build_fan(Ls)
    u, v, w = 2, 0, 3
    g = (1, 4)
    e, f = (0, 2), (0, 3)
    E0 = [x for x in E if x not in (e, f, g)]
    z, uu = type_polys(n, E0, u, v, w, extra=g)
    H2 = sp.expand(uu[1] * z[2] + uu[2] * z[1] - uu[0] * z[3] - uu[3] * z[0])
    Ypred = sp.Integer(1)
    for L in Ls:
        Ypred *= ((1 + t) ** L - t ** L)
    pred = 2 * t ** 2 * (1 + t) ** 3 * Ypred ** 2
    return H2, pred, sp.expand(H2 - pred)


def main():
    d = universal_identity()
    print('[universal] (H2) - 2t^2(1+t)^3 Y^2 =', d)
    rows = []
    for Ls in [(2,), (3,), (2, 2), (2, 3), (3, 3), (2, 2, 2), (2, 2, 3), (3, 3, 2),
               (4,), (4, 4), (2, 4)]:
        if len(Ls) >= 3 and sum(Ls) > 8:
            continue
        H2, pred, diff = brute(Ls)
        rows.append(dict(Ls=list(Ls), H2=str(sp.factor(H2)), ok=(diff == 0)))
        print('  Ls=%-10s diff=%s  H2=%s' % (str(Ls), diff, sp.factor(H2)))
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1784_fan_family.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(
        dict(universal=str(d), rows=rows), indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
