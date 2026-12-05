"""R1977: bivariate quadratic structure of shells, pendant theorem, B_c gate.

Delta computed by the contraction form Delta = Z_{X/e}Z_{X/f} - Z_X Z_{X/ef}
(edge labels tracked through contractions; loops dropped = never in a forest).
"""
import sys, itertools, random
sys.path.insert(0, '.')
from second_shell_electrical import forest_counts, connected


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def padd(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]


def psub(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]


def contract_labels(n, edges, labels):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (a, b, lab) in edges:
        if lab in labels:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    out = []
    for (a, b, lab) in edges:
        if lab in labels:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x == y:
            continue
        out.append((x, y, lab))
    return len(verts), out


def Zof(n, edges):
    E = [(a, b) for (a, b, l) in edges]
    return forest_counts(n, E)


def delta_of(n, edges, labe, labf):
    n0, e0 = contract_labels(n, edges, set())
    n1, e1 = contract_labels(n, edges, {labe})
    n2, e2 = contract_labels(n, edges, {labf})
    n3, e3 = contract_labels(n, edges, {labe, labf})
    return psub(pmul(Zof(n1, e1), Zof(n2, e2)), pmul(Zof(n0, e0), Zof(n3, e3)))


def shift(p, s):
    return [0] * s + list(p)


def Hk(d, n, k):
    i = 2 * n - 4 - k
    return d[i] if 0 <= i < len(d) else 0


def random_setup(rng, nlo=5, nhi=8):
    n = rng.randint(nlo, nhi)
    allpairs = list(itertools.combinations(range(n), 2))
    m = rng.randint(n, min(len(allpairs), n + 6))
    es = rng.sample(allpairs, m)
    if not connected(n, es):
        return None
    # adjacent pair e=(u,v), f=(v,w)
    cands = []
    for v in range(n):
        nb = sorted({y for (x, y) in es if x == v} | {x for (x, y) in es if y == v})
        for u, w in itertools.combinations(nb, 2):
            cands.append((u, v, w))
    if not cands:
        return None
    u, v, w = rng.choice(cands)
    nonedges = [p for p in allpairs if p not in es and tuple(sorted(p)) not in
                [tuple(sorted(q)) for q in es]]
    if not nonedges:
        return None
    g = rng.choice(nonedges)
    return n, es, (u, v, w), g


def lab_edges(es):
    return [(a, b, ('e' if i == 0 else 'x%d' % i)) for i, (a, b) in enumerate(es)]


def run_quadratic(trials=30, seed=11):
    rng = random.Random(seed)
    bad = 0
    nchk = 0
    for _ in range(trials):
        st = random_setup(rng)
        if st is None:
            continue
        n, es, (u, v, w), g = st
        def eidx(a, b):
            for i, (x, y) in enumerate(es):
                if {x, y} == {a, b}:
                    return i
            return None
        ie, jf = eidx(u, v), eidx(v, w)
        if ie is None or jf is None:
            continue
        base = lab_edges(es)
        le, lf = base[ie][2], base[jf][2]
        X = base
        d0 = delta_of(n, X, le, lf)
        Xg = base + [(g[0], g[1], 'g1')]
        d1 = delta_of(n, Xg, le, lf)
        Xgg = base + [(g[0], g[1], 'g1'), (g[0], g[1], 'g2')]
        d2 = delta_of(n, Xgg, le, lf)
        Xggg = base + [(g[0], g[1], 'g1'), (g[0], g[1], 'g2'), (g[0], g[1], 'g3')]
        d3 = delta_of(n, Xggg, le, lf)
        # Delta(X/g) via contracting g1
        nq, eq = contract_labels(n, Xg, {'g1'})
        # find images of le, lf
        def find_lab(edges, lab):
            for (a, b, l) in edges:
                if l == lab:
                    return a, b
            return None
        im_e = find_lab(eq, le)
        im_f = find_lab(eq, lf)
        if im_e is None or im_f is None:
            continue
        dq = delta_of(nq, eq, le, lf)
        d2w = shift(dq, 2)
        tau_cross = psub(d1, padd(d0, d2w))
        pred2 = padd(padd(d0, [2 * c for c in tau_cross]), [4 * c for c in d2w])
        pred3 = padd(padd(d0, [3 * c for c in tau_cross]), [9 * c for c in d2w])
        ok = (padd(pred2, [-c for c in d2]) == [0] * max(len(pred2), len(d2)))
        ok = ok and (padd(pred3, [-c for c in d3]) == [0] * max(len(pred3), len(d3)))
        # shell-level identity q_k'(1) = S_k
        for k in range(0, 3):
            q0 = Hk(d0, n, k)
            q1 = Hk(d1, n, k)
            qq = Hk(dq, nq, k)
            Sk = q1 - q0 + qq
            Bc = q1 - q0 - qq
            if Bc + 2 * qq != Sk:
                ok = False
        nchk += 1
        if not ok:
            bad += 1
            print('QUAD FAIL', n, es, (u, v, w), g)
    print('quadratic-identity checks:', nchk, 'fail', bad)


def run_pendant(trials=30, seed=13):
    rng = random.Random(seed)
    bad = 0
    nchk = 0
    for _ in range(trials):
        st = random_setup(rng)
        if st is None:
            continue
        n, es, (u, v, w), g = st
        def eidx(a, b):
            for i, (x, y) in enumerate(es):
                if {x, y} == {a, b}:
                    return i
            return None
        ie, jf = eidx(u, v), eidx(v, w)
        if ie is None or jf is None:
            continue
        base = lab_edges(es)
        le, lf = base[ie][2], base[jf][2]
        d = delta_of(n, base, le, lf)
        # pendant: new vertex n, edge (x0,n), x0 not in {u,v,w}
        safe = [z for z in range(n) if z not in (u, v, w)]
        if not safe:
            continue
        x0 = rng.choice(safe)
        Xp = base + [(x0, n, 'g')]
        dp = delta_of(n + 1, Xp, le, lf)
        ok = True
        for k in range(0, 3):
            lhs = Hk(dp, n + 1, k)
            rhs = 2 * Hk(d, n, k) + Hk(d, n, k + 1)
            if lhs != rhs:
                ok = False
        # (1+t)^2 Delta check full polynomial
        quad = pmul([1, 2, 1], d)
        L = max(len(quad), len(dp))
        if [(quad[i] if i < len(quad) else 0) - (dp[i] if i < len(dp) else 0) for i in range(L)] != [0] * L:
            ok = False
        nchk += 1
        if not ok:
            bad += 1
            print('PENDANT FAIL', n, es, (u, v, w), x0)
    print('pendant checks:', nchk, 'fail', bad)


def run_bc_gate(trials=400, seed=17):
    rng = random.Random(seed)
    cases = neg = zero = 0
    zero_info = []
    for _ in range(trials):
        st = random_setup(rng)
        if st is None:
            continue
        n, es, (u, v, w), g = st
        def eidx(a, b):
            for i, (x, y) in enumerate(es):
                if {x, y} == {a, b}:
                    return i
            return None
        ie, jf = eidx(u, v), eidx(v, w)
        if ie is None or jf is None:
            continue
        base = lab_edges(es)
        le, lf = base[ie][2], base[jf][2]
        d0 = delta_of(n, base, le, lf)
        Xg = base + [(g[0], g[1], 'g')]
        d1 = delta_of(n, Xg, le, lf)
        nq, eq = contract_labels(n, Xg, {'g'})
        # image triple nondegenerate: images of u,v,w distinct
        img = {}
        for z in (u, v, w):
            pass
        # compute images via union-find replicating contract
        # (simple: contract g in a copy of the vertex map)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ra, rb = find(g[0]), find(g[1])
        if ra != rb:
            par[ra] = rb
        verts = sorted(set(find(x) for x in range(n)))
        idx = {vv: i for i, vv in enumerate(verts)}
        triple = [idx[find(z)] for z in (u, v, w)]
        if len(set(triple)) != 3:
            continue
        if find_lab_safe(eq, le) is None or find_lab_safe(eq, lf) is None:
            continue
        dq = delta_of(nq, eq, le, lf)
        Bc = Hk(d1, n, 1) - Hk(d0, n, 1) - Hk(dq, nq, 1)
        cases += 1
        if Bc < 0:
            neg += 1
            print('NEG', n, es, (u, v, w), g, Bc)
        elif Bc == 0:
            zero += 1
            # features
            terms = {u, v, w}
            nt = len({g[0], g[1]} & terms)
            degx = sum(1 for (a, b) in es if a == g[0] or b == g[0])
            degy = sum(1 for (a, b) in es if a == g[1] or b == g[1])
            nx = {b if a == g[0] else a for (a, b) in es if g[0] in (a, b)}
            ny = {b if a == g[1] else a for (a, b) in es if g[1] in (a, b)}
            tri = 1 if nx & ny else 0
            zero_info.append((n, len(es), nt, degx, degy, tri))
    print('Bc gate: cases', cases, 'neg', neg, 'zero', zero)
    feats = {}
    for z in zero_info:
        key = (z[2], z[5])
        feats[key] = feats.get(key, 0) + 1
    print('zero features (nterm, triangle):', sorted(feats.items()))
    print('zero detail (n,m,nterm,degx,degy,tri):', zero_info[:20])


def find_lab_safe(edges, lab):
    for (a, b, l) in edges:
        if l == lab:
            return a, b
    return None


if __name__ == '__main__':
    run_quadratic()
    run_pendant()
    run_bc_gate()
