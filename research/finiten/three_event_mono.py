import numpy as np, itertools, random, json, sys, time

# Exact polynomial engine on the FOREST measure of a multigraph.
# F(H;u,v,w) = C_uv * C_vw * C_uw - Z * C_uvw^2  (integers coefficients in t)
# three-event inequality <-> F >= 0 for all t>0.
# Also tests edge-addition monotonicity F(H+g) >= F(H) on the application domain
# (uv, vw non-edges, and g not creating those adjacencies).

def forest_data(n, edges):
    m = len(edges)
    E = np.zeros((m, n, n), dtype=np.int64)
    for i, (a, b) in enumerate(edges):
        E[i, a, b] = 1
        E[i, b, a] = 1
    N = 1 << m
    states = np.arange(N)
    bits = ((states[:, None] >> np.arange(m)[None, :]) & 1).astype(np.int64)
    A = np.einsum('sm,mij->sij', bits, E) > 0
    R = A | np.eye(n, dtype=bool)[None, :, :]
    k = 0
    while (1 << k) < n - 1:
        R = np.matmul(R.astype(np.int64), R.astype(np.int64)) > 0
        k += 1
    pc = bits.sum(axis=1)
    touched = A.any(axis=2)  # (N,n)
    # representative of each vertex class = min vertex in its class
    big = np.full((N, n, n), n, dtype=np.int64)
    idx = np.arange(n)[None, None, :]
    rep = np.min(np.where(R, idx, big), axis=2)  # (N,n)
    comps = ((touched & (rep == np.arange(n)[None, :])).sum(axis=1))
    ntouch = touched.sum(axis=1)
    forest = (pc == ntouch - comps)
    return R, pc, forest, m, N

def poly_counts(n, edges, u, v, w):
    if len(edges) == 0:
        z = np.array([1], dtype=np.int64)
        zero = np.array([0], dtype=np.int64)
        return z, zero.copy(), zero.copy(), zero.copy(), zero.copy()
    R, pc, forest, m, N = forest_data(n, edges)
    Z = np.bincount(pc[forest], minlength=m + 1).astype(np.int64)
    Cuv = np.bincount(pc[forest & R[:, u, v]], minlength=m + 1).astype(np.int64)
    Cvw = np.bincount(pc[forest & R[:, v, w]], minlength=m + 1).astype(np.int64)
    Cuw = np.bincount(pc[forest & R[:, u, w]], minlength=m + 1).astype(np.int64)
    C3 = np.bincount(pc[forest & R[:, u, v] & R[:, v, w]], minlength=m + 1).astype(np.int64)
    return Z, Cuv, Cvw, Cuw, C3

def polymul(*ps):
    out = np.array([1], dtype=np.int64)
    for p in ps:
        out = np.convolve(out, p)
    return out

def F_defect(n, edges, u, v, w):
    Z, a, b, c, d = poly_counts(n, edges, u, v, w)
    lhs = polymul(a, b, c)
    rhs = polymul(Z, d, d)
    L = max(len(lhs), len(rhs))
    lhs = np.pad(lhs, (0, L - len(lhs)))
    rhs = np.pad(rhs, (0, L - len(rhs)))
    return lhs - rhs

def is_connected(n, edges):
    if n == 0:
        return True
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    seen = [False] * n
    seen[0] = True
    st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if not seen[y]:
                seen[y] = True
                st.append(y)
    return all(seen)

def brute_check(n, edges, u, v, w, t):
    from fractions import Fraction as Fr
    m = len(edges)
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    Z = Fr(0); a = Fr(0); b = Fr(0); c = Fr(0); d = Fr(0)
    for mask in range(1 << m):
        par[:] = list(range(n))
        wgt = Fr(1); ok = True
        for i in range(m):
            if (mask >> i) & 1:
                x, y = edges[i]
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
                wgt *= t
        if not ok:
            continue
        Z += wgt
        ru, rv, rw = find(u), find(v), find(w)
        A = (ru == rv); B = (rv == rw); C = (ru == rw)
        if A: a += wgt
        if B: b += wgt
        if C: c += wgt
        if A and B: d += wgt
    return Z, a, b, c, d

def run(seed, trials, nmax=8, mmax=12, tvals=(0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0)):
    random.seed(seed)
    stat = {'trials': 0, 'F_neg': 0, 'mono_coeff_viol': 0, 'mono_value_viol': 0,
            'examples': [], 'nonneg_F': 0, 'mono_coeff_ok': 0}
    tvals = np.array(tvals)
    for _ in range(trials):
        n = random.choice([5, 6, 7, 8])
        pairs = list(itertools.combinations(range(n), 2))
        m = random.randint(4, min(mmax, len(pairs) - 1))
        e = random.sample(pairs, m)
        if not is_connected(n, e):
            continue
        u, v, w = random.sample(range(n), 3)
        uv = (min(u, v), max(u, v)); vw = (min(v, w), max(v, w))
        if uv in e or vw in e:
            continue
        rem = [p for p in pairs if p not in e and p != uv and p != vw and p != (min(u, w), max(u, w))]
        if not rem:
            continue
        g = random.choice(rem)
        F0 = F_defect(n, e, u, v, w)
        F1 = F_defect(n, e + [g], u, v, w)
        L = max(len(F0), len(F1))
        F0p = np.pad(F0, (0, L - len(F0)))
        F1p = np.pad(F1, (0, L - len(F1)))
        Dp = F1p - F0p
        stat['trials'] += 1
        bad = False
        for tt in tvals:
            fv = int(round(np.polyval(F0p[::-1], tt)))
            if fv < 0:
                stat['F_neg'] += 1
                bad = True
                if len(stat['examples']) < 8:
                    stat['examples'].append({'type': 'F_neg', 'n': n, 'e': e, 'u': u, 'v': v, 'w': w,
                                             't': float(tt), 'F': fv})
                break
        if not bad:
            stat['nonneg_F'] += 1
        if np.any(Dp < 0):
            stat['mono_coeff_viol'] += 1
            if len(stat['examples']) < 8:
                stat['examples'].append({'type': 'mono_coeff', 'n': n, 'e': e, 'g': g,
                                         'u': u, 'v': v, 'w': w, 'D': [int(x) for x in Dp]})
        else:
            stat['mono_coeff_ok'] += 1
        for tt in tvals:
            dv = int(round(np.polyval(Dp[::-1], tt)))
            if dv < 0:
                stat['mono_value_viol'] += 1
                if len(stat['examples']) < 8:
                    stat['examples'].append({'type': 'mono_value', 'n': n, 'e': e, 'g': g,
                                             'u': u, 'v': v, 'w': w, 't': float(tt), 'd': dv})
                break
    return stat

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    if len(sys.argv) > 3 and sys.argv[3] == 'selftest':
        n = 5; e = [(0, 2), (1, 3), (0, 1), (1, 2), (0, 3), (3, 4), (1, 4)]; u, v, w = 3, 2, 4
        Z, a, b, c, d = poly_counts(n, e, u, v, w)
        print('vec', Z, a, b, c, d)
        Zb, ab, bb, cb, db = brute_check(n, e, u, v, w, 1)
        print('brute t=1', Zb, ab, bb, cb, db)
        print('vec at t=1', [int(np.polyval(p[::-1], 1)) for p in (Z, a, b, c, d)])
        sys.exit(0)
    json.dump(run(seed, trials), sys.stdout, default=str)
    print()
