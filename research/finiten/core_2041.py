"""R2041: peeling reduction and the core family of the base class B.

Peeling: if x is a pendant vertex of H with single edge e=ux (x not in {u,v,w}), then every
forest either avoids or contains e without creating cycles, so each of the five counts and hence
T multiplies by (1+t_e):  T(H) = (1+t_e)^2 T(H-x).
Core family: after peeling, every outside vertex has 2 or 3 neighbours among {u,v,w}; plus possibly
the single edge uw.  Parameterised by (n_uv, n_uw, n_vw, n_uvw, eps) with n_* = numbers of leaves
adjacent to exactly that subset (all distinct vertices), eps = 1 if uw in E(H).
Test: (a) peeling identity on random graphs; (b) T >= 0 on all core instances with <= 5 leaves.
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks


def five(n, E, u, v, w):
    E = [(x, y) for (x, y) in [(t[1], t[2]) if len(t) == 3 else (t[0], t[1]) for t in E]]
    nv = len(E)
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(nv):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(nv):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {cc: find(cc) for cc in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    out = {t: dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']}
    out['d'] = psub_dict(Z, dict(cls['5']))
    return out


def Tform(f):
    T1 = pmul_dict(f['uv'], f['vw'])
    T2 = pmul_dict(f['uw'], f['d'])
    T3 = pmul_dict(f['5'], f['1'])
    T = {}
    for k in set(T1) | set(T2) | set(T3):
        x = T1.get(k, 0) + T2.get(k, 0) - T3.get(k, 0)
        if x:
            T[k] = x
    return T


def binom(poly):
    """multiply polynomial by (1+x_e)^2 for e = last slot? -> handled elsewhere."""
    return poly


def shift(poly, slot, amount, nv):
    out = {}
    for k, x in poly.items():
        k2 = list(k) + [0] * (nv - len(k))
        k2[slot] += amount
        out[tuple(k2)] = out.get(tuple(k2), 0) + x
    return out


if __name__ == '__main__':
    print('--- (a) peeling identity ---', flush=True)
    rng = random.Random(606)
    okP = tot = 0
    for trial in range(14):
        n = rng.randint(5, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = rng.randint(4, 7)
        E = [(i, a, b) for i, (a, b) in enumerate(allE[:m])]
        nv = m
        ES = set(tuple(sorted((a, b))) for (_, a, b) in E)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        if not cand:
            continue
        u, v, w = rng.choice(cand)
        # find pendant outside vertex
        deg = defaultdict(int)
        for (orig, a, b) in E:
            deg[a] += 1
            deg[b] += 1
        pend = [x for x in range(n) if x not in (u, v, w) and deg[x] == 1]
        if not pend:
            continue
        x = pend[0]
        ei = [i for i, (orig, a, b) in enumerate(E) if x in (a, b)][0]
        e_orig = E[ei][0]
        fH = five(n, E, u, v, w)
        TH = Tform(fH)
        E2 = [e for i, e in enumerate(E) if i != ei]
        f2 = five(n, E2, u, v, w)
        T2 = Tform(f2)
        nv2 = nv
        rhs = {}
        # multiply T2 by (1+x_e)^2 = 1 + 2x_e + x_e^2
        for k, val in T2.items():
            for mult, sh in ((1, 0), (2, 1), (1, 2)):
                k2 = list(k) + [0] * (nv2 - len(k))
                k2[e_orig] += sh
                kk = tuple(k2)
                rhs[kk] = rhs.get(kk, 0) + mult * val
        rhs = {k: v for k, v in rhs.items() if v}
        ok = (rhs == TH)
        tot += 1
        okP += ok
        print('peel t%02d n=%d m=%d tp=(%d,%d,%d) x=%d  identity=%s' % (trial, n, m, u, v, w, x, ok), flush=True)
    print('peeling: %d/%d' % (okP, tot), flush=True)

    print('--- (b) core family, <=5 leaves ---', flush=True)
    bad = 0
    cnt = 0
    for n_uv in range(0, 4):
        for n_uw in range(0, 4):
            for n_vw in range(0, 4):
                for n_uvw in range(0, 3):
                    if n_uv + n_uw + n_vw + n_uvw > 5:
                        continue
                    for eps in (0, 1):
                        # build: centers 0=u,1=v,2=w ; leaves from 3
                        E = []
                        n = 3
                        for _ in range(n_uv):
                            E += [(0, n), (1, n)]
                            n += 1
                        for _ in range(n_uw):
                            E += [(0, n), (2, n)]
                            n += 1
                        for _ in range(n_vw):
                            E += [(1, n), (2, n)]
                            n += 1
                        for _ in range(n_uvw):
                            E += [(0, n), (1, n), (2, n)]
                            n += 1
                        if eps:
                            E.append((0, 2))
                        E = [(i, a, b) for i, (a, b) in enumerate(E)]
                        f = five(n, E, 0, 1, 2)
                        T = Tform(f)
                        neg = sum(1 for x in T.values() if x < 0)
                        cnt += 1
                        if neg:
                            bad += 1
                            print('NEG core', (n_uv, n_uw, n_vw, n_uvw, eps), neg, flush=True)
    print('core instances %d, negative %d' % (cnt, bad), flush=True)
