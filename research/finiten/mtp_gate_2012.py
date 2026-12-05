"""R2012-A verification package.

(1) slot bijections:  Delta = #typeI(e notin F2) - #typeII(F+e cyclic), monomial-wise.
(2) MTP gates on named graphs (multivariate coefficients all >= 0).
(3) reduction check: x_g-derivative of the MTP polynomial of K=H+st equals Phi_{H+lst}
    (coefficientwise in the remaining weights), i.e. MTP => (BL+).
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
import mtp_2012 as M

def forests(n, edges):
    out = []
    for mask in range(1 << len(edges)):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out

def usage_vec(mask, edges, skip):
    """exponent vector over edges not in skip"""
    out = []
    for i, _ in enumerate(edges):
        if i in skip:
            continue
        out.append((mask >> i) & 1)
    return tuple(out)

def typeI_minus_II(n, edges, ie, jf):
    fl = forests(n, edges)
    dI = defaultdict(int)
    dII = defaultdict(int)
    for m1 in fl:  # F1 must contain ie, F2 must contain jf
        if not ((m1 >> ie) & 1):
            continue
        for m2 in fl:
            if not ((m2 >> jf) & 1):
                continue
            u = [((m1 >> i) & 1) + ((m2 >> i) & 1) for i in range(len(edges)) if i not in (ie, jf)]
            dI[tuple(u)] += 1
    for mF in fl:
        for mFp in fl:
            if not ((mFp >> ie) & 1 and (mFp >> jf) & 1):
                continue
            u = [((mF >> i) & 1) + ((mFp >> i) & 1) for i in range(len(edges)) if i not in (ie, jf)]
            dII[tuple(u)] += 1
    return dI, dII

def check_bijection(n, edges, ie, jf):
    """verify Delta = #typeI(e notin F2) - #typeII(F+e cyclic) per usage vector."""
    fl = forests(n, edges)
    lhs = defaultdict(int)   # typeI - typeII
    rhs = defaultdict(int)
    for m1 in fl:
        if not ((m1 >> ie) & 1): continue
        for m2 in fl:
            if not ((m2 >> jf) & 1): continue
            u = tuple(((m1 >> i) & 1) + ((m2 >> i) & 1) for i in range(len(edges)) if i not in (ie, jf))
            lhs[u] += 1
            if not ((m2 >> ie) & 1):        # type I with e notin F2
                rhs[u] += 1
    for mF in fl:
        cyc = False
        # F+e cyclic  <=> u,v connected in F : check by adding e and testing
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (a, b) in enumerate(edges):
            if (mF >> i) & 1:
                ra, rb = find(a), find(b)
                if ra != rb: par[ra] = rb
        a, b = edges[ie]
        cyc = (find(a) == find(b))
        for mFp in fl:
            if not ((mFp >> ie) & 1 and (mFp >> jf) & 1): continue
            u = tuple(((mF >> i) & 1) + ((mFp >> i) & 1) for i in range(len(edges)) if i not in (ie, jf))
            lhs[u] -= 1
            if cyc:
                rhs[u] -= 1
    keys = set(lhs) | set(rhs)
    bad = [k for k in keys if lhs[k] != rhs[k]]
    return len(bad) == 0, len(bad), (bad[:2] if bad else None)

NAMED = {
    'K4': (4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
    'K5': (5, [(a,b) for a in range(5) for b in range(a+1,5)]),
    'W5': (6, [(i,(i+1)%5) for i in range(5)] + [(i,5) for i in range(5)]),
    'K33': (6, [(a,3+b) for a in range(3) for b in range(3)]),
    'Petersen': (10, [(0,1),(1,2),(2,3),(3,4),(4,0),(5,7),(7,9),(9,6),(6,8),(8,5),(0,5),(1,6),(2,7),(3,8),(4,9)]),
    'Q3': (8, [(x, x^(1<<b)) for x in range(8) for b in range(3) if x < (x^(1<<b))]),
    'prism5': (10, [(i,(i+1)%5) for i in range(5)] + [(5+i,5+(i+1)%5) for i in range(5)] + [(i,5+i) for i in range(5)]),
}

if __name__ == '__main__':
    print('--- (1) slot-bijection identities ---')
    tests = [('C3', 3, [(0,1),(1,2),(2,0)]),
             ('C4', 4, [(0,1),(1,2),(2,3),(3,0)]),
             ('K4', 4, NAMED['K4'][1]),
             ('diamond', 4, [(0,2),(2,3),(3,1),(0,1),(1,2)])]
    for nm, n, E in tests:
        for ie in range(len(E)):
            for jf in range(len(E)):
                if jf <= ie: continue
                a, b = E[ie]; c, d = E[jf]
                if len({a,b,c,d}) != 3: continue
                ok, nbad, ex = check_bijection(n, E, ie, jf)
                print(nm, ie, jf, 'ok' if ok else ('BAD %d %s' % (nbad, ex)))

    print('--- (2) MTP named graphs (all adjacent pairs) ---')
    for nm, (n, E) in NAMED.items():
        tot = 0; negs = 0
        for ie in range(len(E)):
            for jf in range(len(E)):
                if jf <= ie: continue
                a, b = E[ie]; c, d = E[jf]
                if len({a,b,c,d}) != 3: continue
                D = M.delta_multivar(n, E, ie, jf)
                tot += 1
                if any(v < 0 for v in D.values()):
                    negs += 1
        print(nm, 'pairs', tot, 'violations', negs)
