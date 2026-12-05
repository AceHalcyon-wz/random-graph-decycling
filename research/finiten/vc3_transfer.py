import numpy as np, itertools, random, json, sys

# Transfer-matrix computation of the five-type counts for graphs with vertex cover 3.
# Terminals u,v,w are the cover.  B = independent set; each b in B has neighbourhood N(b) subset {u,v,w}.
# State = partition of {u,v,w}:  0=A(u|v|w) 1=B(uv|w) 2=B'(vw|u) 3=E(uw|v) 4=D(uvw)
# Edge uw may be present in H (processed as an initial step); uv, vw must be non-edges.

def mat_for_neighbourhood(S0, mask_uw_present=False):
    """5x5 list of coefficient arrays (polynomials in t), row=from, col=to."""
    M = [[np.array([0], dtype=np.int64) for _ in range(5)] for _ in range(5)]
    def add(i, j, p):
        M[i][j] = np.pad(M[i][j], (0, max(0, len(p) - len(M[i][j])))) + np.pad(p, (0, max(0, len(M[i][j]) - len(p))))
    one = np.array([1], dtype=np.int64)
    t1 = np.array([0, 1], dtype=np.int64)
    t2 = np.array([0, 0, 1], dtype=np.int64)
    t3 = np.array([0, 0, 0, 1], dtype=np.int64)
    ku = ('u' in S0); kv = ('v' in S0); kw = ('w' in S0)
    size = int(ku) + int(kv) + int(kw)
    # A -> A
    add(0, 0, one)
    for _ in range(size):
        add(0, 0, t1)
    if ku and kv: add(0, 1, t2)
    if kv and kw: add(0, 2, t2)
    if ku and kw: add(0, 3, t2)
    if ku and kv and kw: add(0, 4, t3)
    # B -> B / D
    add(1, 1, one)
    for _ in range(size): add(1, 1, t1)
    if ku and kw: add(1, 4, t2)
    if kv and kw: add(1, 4, t2)
    # B' -> B' / D
    add(2, 2, one)
    for _ in range(size): add(2, 2, t1)
    if ku and kv: add(2, 4, t2)
    if ku and kw: add(2, 4, t2)
    # E -> E / D
    add(3, 3, one)
    for _ in range(size): add(3, 3, t1)
    if ku and kv: add(3, 4, t2)
    if kv and kw: add(3, 4, t2)
    # D -> D
    add(4, 4, one)
    for _ in range(size): add(4, 4, t1)
    return M

def matvec(M, v):
    out = []
    for j in range(5):
        acc = np.array([0], dtype=np.int64)
        for i in range(5):
            p = np.convolve(v[i], M[i][j])
            L = max(len(acc), len(p))
            acc = np.pad(acc, (0, L - len(acc))) + np.pad(p, (0, L - len(p)))
        out.append(acc)
    return out

def types_for_profile(profile, uw_edge=False):
    """profile: dict subset-of-'uvw' string -> count"""
    v = [np.array([1], dtype=np.int64), np.array([0], dtype=np.int64), np.array([0], dtype=np.int64),
         np.array([0], dtype=np.int64), np.array([0], dtype=np.int64)]
    if uw_edge:
        # initial step: edge uw may be skipped (weight 1) or included (weight t) -> merge u,w
        Muw = [[np.array([0], dtype=np.int64) for _ in range(5)] for _ in range(5)]
        one = np.array([1], dtype=np.int64); t1 = np.array([0, 1], dtype=np.int64)
        for i in range(5):
            Muw[i][i] = one.copy()
        Muw[0][3] = t1.copy()   # A -> E (include uw)
        Muw[1][4] = t1.copy()   # B -> D (include uw)
        Muw[2][4] = t1.copy()   # B' -> D (include uw)
        v = matvec(Muw, v)
    for S0, cnt in profile.items():
        if cnt == 0: continue
        M = mat_for_neighbourhood(set(S0))
        for _ in range(cnt):
            v = matvec(M, v)
    return v

def delta_from_types(v):
    L0 = max(len(p) for p in v)
    A, B, Bp, E, D = [np.pad(p, (0, L0 - len(p))) for p in v]
    lhs = np.convolve(B + E, Bp + E)
    rhs = np.convolve(A, D - E)
    L = max(len(lhs), len(rhs))
    lhs = np.pad(lhs, (0, L - len(lhs))); rhs = np.pad(rhs, (0, L - len(rhs)))
    return lhs - rhs

if __name__ == '__main__':
    # sanity: K_{3,n}
    for n in [1, 2, 3, 5]:
        v = types_for_profile({'uvw': n})
        d = delta_from_types(v)
        s = np.array([1, 3], dtype=np.int64); p1 = np.array([1], dtype=np.int64)
        for _ in range(2 * n - 2): p1 = np.convolve(p1, s)
        pred = np.convolve(np.convolve(np.array([0, 0, n]), p1), np.array([1, 2, n]))
        L = max(len(d), len(pred)); d2 = np.pad(d, (0, L - len(d))); p2 = np.pad(pred, (0, L - len(pred)))
        print('K3n', n, 'match', np.array_equal(d2, p2), 'coeff_nonneg', bool(np.all(d >= 0)))
    # random profiles: check coefficient-level nonnegativity
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    subsets = ['', 'u', 'v', 'w', 'uv', 'uw', 'vw', 'uvw']
    bad = 0; tested = 0; ex = None
    for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 300):
        profile = {s: rng.randint(0, 6) for s in subsets}
        tot = sum(profile.values())
        if tot == 0: continue
        uw = rng.random() < 0.5
        v = types_for_profile(profile, uw_edge=uw)
        d = delta_from_types(v)
        tested += 1
        if not np.all(d >= 0):
            bad += 1
            if ex is None:
                ex = {'profile': profile, 'uw': uw, 'd': [int(x) for x in d]}
            continue
        # value-level at several t
        for tt in (0.2, 0.5, 1, 2, 5, 30):
            if np.polyval(d[::-1], tt) < 0:
                bad += 1
                if ex is None: ex = {'profile': profile, 'uw': uw, 't': tt}
                break
    print(json.dumps({'tested': tested, 'bad': bad, 'ex': ex}, default=str))
