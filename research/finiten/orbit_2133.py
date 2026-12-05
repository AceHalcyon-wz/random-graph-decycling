"""R2133: symmetric-orbit decomposition of T_c and the single negative cell (5,1).

Claims to verify:
 (A) T = sum_{F<=G} S(F,G) x^F x^G  with
     S(F,F) = W_F - N_F  (class-uw indicator),
     S(F,G) = X_F Y_G + X_G Y_F + W_F + W_G - 2N_F - 2N_G   (F != G),
     and S >= 0 for every unordered pair except {class 1, class 5}, where S = -1.
 (B) value-level: (Z_uv + Z_5)(Z_vw + Z_5) >= Z_5 * Z  at t in {1/3,1/2,1,2,3}  (negative correlation)
 (C) coefficientwise status of that inequality.
Also measures the single-edge arm transfer width for (1,5) pairs.
"""
import sys
from itertools import combinations
from fractions import Fraction

sys.path.insert(0, '.')
from poly3_2106 import polys, classes


def forests_of(n, E):
    out = []
    for r in range(len(E) + 1):
        for S in combinations(range(len(E)), r):
            # acyclicity check via DSU
            par = list(range(n))
            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            ok = True
            for i in S:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if ok:
                out.append(frozenset(S))
    return out


def cls_of(n, E, F, u, v, w):
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = (f(u) == f(v)); y = (f(v) == f(w)); c = (f(u) == f(w))
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if c:
        return 'uw'
    return '1'


def bits(cl):
    X = 1 if cl in ('uv', '5') else 0
    Y = 1 if cl in ('vw', '5') else 0
    W = 1 if cl in ('uw', '5') else 0
    N = 1 if cl == '5' else 0
    return X, Y, W, N


def orbit_check(n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    # T via class sums (polynomial dicts)
    f, tree = polys(n, E)
    cl = classes(n, E, u, v, w, f, tree)
    Z, N, A, B, C = cl['Z'], cl['N'], cl['A'], cl['B'], cl['C']
    a, b, c, e = cl['a'], cl['b'], cl['c'], cl['e']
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
    T = sub(add(mul(a, b), mul(c, add(a, b, c, e))), mul(e, N))
    # orbit sum
    acc = {}
    bad = 0
    negcells = []
    for i, F in enumerate(Fs):
        XF, YF, WF, NF = bits(cls[F])
        for j in range(i, len(Fs)):
            G = Fs[j]
            XG, YG, WG, NG = bits(cls[G])
            if i == j:
                S = WF - NF
            else:
                S = XF * YG + XG * YF + WF + WG - 2 * NF - 2 * NG
            if S < 0:
                negcells.append((sorted(cls[F]), sorted(cls[G]), S))
                bad += 1
            if S:
                mon = len(F | G) if False else None
                # multiset union degree and monomial as frozenset of edges in multiset
                d = len(F) + len(G)
                acc[d] = acc.get(d, 0) + S
    # coefficientwise compare of orbit sum with T: need per-monomial, not per-degree
    # do exact multiset-keyed comparison
    acc = {}
    for i, F in enumerate(Fs):
        XF, YF, WF, NF = bits(cls[F])
        for j in range(i, len(Fs)):
            G = Fs[j]
            XG, YG, WG, NG = bits(cls[G])
            S = (WF - NF) if i == j else (XF * YG + XG * YF + WF + WG - 2 * NF - 2 * NG)
            if S:
                key = tuple(sorted(list(F) + list(G)))
                acc[key] = acc.get(key, 0) + S
    # T coefficientwise via brute force: count pairs weighted by class products
    acc2 = {}
    for F in Fs:
        XF, YF, WF, NF = bits(cls[F])
        for G in Fs:
            XG, YG, WG, NG = bits(cls[G])
            k = XF * YG + WF - 2 * NF
            if k:
                key = tuple(sorted(list(F) + list(G)))
                acc2[key] = acc2.get(key, 0) + k
    ok_orbit = (acc == acc2)
    ok_T = True
    # compare acc2 against T polynomial by degree
    bydeg = {}
    for key, val in acc2.items():
        bydeg[len(key)] = bydeg.get(len(key), 0) + val
    bydeg = {d: x for d, x in bydeg.items() if x}
    ok_T = (bydeg == T)
    return ok_orbit, ok_T, T, negcells, cls, Fs


def mcorr_test(n, E, u, v, w, tvals):
    f, tree = polys(n, E)
    cl = classes(n, E, u, v, w, f, tree)
    Z, N = cl['Z'], cl['N']
    a, b, c, e = cl['a'], cl['b'], cl['c'], cl['e']
    res = []
    for t in tvals:
        t = Fraction(t)
        def ev(P):
            return sum(co * t ** d for d, co in P.items())
        z = ev(Z); ea = ev(a); eb = ev(b); ec = ev(c); ee = ev(e)
        lhs = (ea + ee) * (eb + ee)
        rhs = ee * z
        res.append((str(t), lhs >= rhs, lhs - rhs))
    return res


def width_scan(n, E, u, v, w, cls, Fs):
    """for each (F in 1, G in 5): min swap size to a good pair; single edge first."""
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    stats = {'pairs': 0, 'w1': 0, 'w2': 0, 'w3': 0, 'wmore': 0, 'none': 0}
    hard = []
    GOOD = {('uv', 'vw'), ('vw', 'uv'), ('uv', 'uw'), ('uw', 'uv'),
            ('vw', 'uw'), ('uw', 'vw'), ('1', 'uw'), ('uw', '1'), ('uw', 'uw')}
    for F in ones:
        for G in fives:
            stats['pairs'] += 1
            base = sorted(list(F) + list(G))
            # width 1: swap one edge a in F, b in G  (F-a+b, G-b+a)
            found = None
            for ai in F:
                for bi in G - F:
                    F2 = frozenset((set(F) - {ai}) | {bi})
                    G2 = frozenset((set(G) - {bi}) | {ai})
                    if not acyclic(n, E, F2) or not acyclic(n, E, G2):
                        continue
                    pr = (cls_of(n, E, F2, u, v, w), cls_of(n, E, G2, u, v, w))
                    if pr in GOOD or (pr[1], pr[0]) in GOOD:
                        found = 1
                        break
                if found:
                    break
            if found:
                stats['w1'] += 1
                continue
            # width 2
            w2 = False
            for a1, a2 in combinations(sorted(F), 2):
                for b1, b2 in combinations(sorted(G - F), 2):
                    F2 = frozenset((set(F) - {a1, a2}) | {b1, b2})
                    G2 = frozenset((set(G) - {b1, b2}) | {a1, a2})
                    if not acyclic(n, E, F2) or not acyclic(n, E, G2):
                        continue
                    pr = (cls_of(n, E, F2, u, v, w), cls_of(n, E, G2, u, v, w))
                    if pr in GOOD or (pr[1], pr[0]) in GOOD:
                        w2 = True
                        break
                if w2:
                    break
            if w2:
                stats['w2'] += 1
            else:
                stats['wmore'] += 1
                if len(hard) < 5:
                    hard.append((sorted(F), sorted(G)))
    return stats, hard


def acyclic(n, E, F):
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'theta222': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
    }
    tvals = ['1/3', '1/2', '1', '2', '3']
    for name, (n, E, (u, v, w)) in graphs.items():
        ok_orbit, ok_T, T, negcells, cls, Fs = orbit_check(n, E, u, v, w)
        negset = set()
        for A, Bk, S in negcells:
            negset.add((A[0], Bk[0]))
        mr = mcorr_test(n, E, u, v, w, tvals)
        st, hard = width_scan(n, E, u, v, w, cls, Fs)
        print(name, 'orbitID=', ok_orbit, 'Tmatch=', ok_T, 'negcells=', sorted(negset),
              '| classes=', {k: sum(1 for F in Fs if cls[F] == k) for k in ['1', 'uv', 'vw', 'uw', '5']})
        print('   mcorr:', mr)
        print('   width:', st, 'example hard:', hard[:2])
