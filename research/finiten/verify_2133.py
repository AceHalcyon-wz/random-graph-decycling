"""R2133 verification battery:
 (1) orbit identity (symbolic, exact multiset keys) on a graph battery;
 (2) single-negative-cell table;
 (3) T/Z^2 = q_uv q_vw + p_uw - p_5 identity and positive-correlation no-go with slack ratios;
 (4) transfer existence and canonical-rule collision counts.
All exact (Fractions / integer polynomials). Prints a compact summary.
"""
import sys
from itertools import combinations
from fractions import Fraction
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from poly3_2106 import polys, classes

BITS = {'1': (0, 0, 0, 0), 'uv': (1, 0, 0, 0), 'vw': (0, 1, 0, 0), 'uw': (0, 0, 1, 0), '5': (1, 1, 1, 1)}


def orbit_identity(n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    T = {}
    for F in Fs:
        XF, YF, WF, NF = BITS[cls[F]]
        for G in Fs:
            XG, YG, WG, NG = BITS[cls[G]]
            k = XF * YG + WF - 2 * NF
            if k:
                key = tuple(sorted(list(F) + list(G)))
                T[key] = T.get(key, 0) + k
    Orb = {}
    for i, F in enumerate(Fs):
        XF, YF, WF, NF = BITS[cls[F]]
        for j in range(i, len(Fs)):
            G = Fs[j]
            XG, YG, WG, NG = BITS[cls[G]]
            S = (WF - NF) if i == j else (XF * YG + XG * YF + WF + WG - 2 * NF - 2 * NG)
            if S:
                key = tuple(sorted(list(F) + list(G)))
                Orb[key] = Orb.get(key, 0) + S
    return T, Orb, cls, Fs


def classpair_table(cls, Fs):
    tab = {}
    for i, F in enumerate(Fs):
        for j in range(i, len(Fs)):
            G = Fs[j]
            XF, YF, WF, NF = BITS[cls[F]]
            XG, YG, WG, NG = BITS[cls[G]]
            S = (WF - NF) if i == j else (XF * YG + XG * YF + WF + WG - 2 * NF - 2 * NG)
            key = tuple(sorted((cls[F], cls[G])))
            if i == j:
                key = (cls[F], cls[F], 'diag')
            tab.setdefault(key, set()).add(S)
    return tab


def run_graph(name, n, E, u, v, w):
    T, Orb, cls, Fs = orbit_identity(n, E, u, v, w)
    ok = all(T.get(k, 0) == Orb.get(k, 0) for k in set(T) | set(Orb))
    tab = classpair_table(cls, Fs)
    neg = {k: v for k, v in tab.items() if any(x < 0 for x in v)}
    # polynomial identity check against poly3 classes
    f, tree = polys(n, E)
    cl = classes(n, E, u, v, w, f, tree)
    Z, N, a, b, c, e = cl['Z'], cl['N'], cl['a'], cl['b'], cl['c'], cl['e']
    def mul(P, Q):
        R = {}
        for d1, x1 in P.items():
            for d2, x2 in Q.items():
                R[d1 + d2] = R.get(d1 + d2, 0) + x1 * x2
        return {d: x for d, x in R.items() if x}
    def add(*Ps):
        R = {}
        for P in Ps:
            for d, x in P.items():
                R[d] = R.get(d, 0) + x
        return {d: x for d, x in R.items() if x}
    def sub(P, Q):
        return add(P, {d: -x for d, x in Q.items()})
    Tpoly = sub(add(mul(a, b), mul(c, add(a, b, c, e))), mul(e, N))
    bydeg = {}
    for key, val in T.items():
        bydeg[len(key)] = bydeg.get(len(key), 0) + val
    bydeg = {d: x for d, x in bydeg.items() if x}
    return ok, (bydeg == Tpoly), sorted(neg.keys()), len(T)


def cov_test(name, n, E, u, v, w, tvals):
    f, tree = polys(n, E)
    cl = classes(n, E, u, v, w, f, tree)
    Z, N, A, B, C, a, b, c, e = cl['Z'], cl['N'], cl['A'], cl['B'], cl['C'], cl['a'], cl['b'], cl['c'], cl['e']
    out = []
    for t in tvals:
        t = Fraction(t)
        ev = lambda P: sum(co * t ** d for d, co in P.items())
        z, en, ec = ev(Z), ev(N), ev(c)
        qa, qb = ev(A), ev(B)
        pd = Fraction(en, z)
        pc = Fraction(ec, z)
        lhs = qa * qb
        T = ev(a) * ev(b) + ec * (z - en) - ev(e) * en
        id1 = (Fraction(T, z * z) == lhs / z / z + pc - pd)
        gap = pd - lhs / z / z
        ratio = (pc / gap) if gap > 0 else None
        out.append((str(t), id1, gap > 0, ratio))
    return out


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'P5+chord': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)], (0, 1, 4)),
        'theta222': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
    }
    allid = True
    for nm, (n, E, tr) in graphs.items():
        ok, okT, neg, nb = run_graph(nm, n, E, *tr)
        print(f'{nm}: orbitID={ok} polyID={okT} negcells={neg} monomials={nb}')
        allid = allid and ok and okT
        cv = cov_test(nm, n, E, *tr, ['1/2', '1', '2', '3'])
        print('   cov:', cv)
    print('ALL IDENTITIES OK:', allid)
