import numpy as np, itertools, random, json, sys, time

# Independent exact engine (subset enumeration, batch numpy) for the five-type counts
# A,B,B',E,D of the forest measure of a (multi)graph H with terminals u,v,w.
# Supports parallel edges.  Validated against a Fraction brute force.

def closure_batch(n, edges):
    m = len(edges)
    E = np.zeros((m, n, n), dtype=np.int64)
    for i, (a, b) in enumerate(edges):
        if a == b:
            continue
        E[i, a, b] += 1
        E[i, b, a] += 1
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
    touched = A.any(axis=2)
    big = np.full((N, n, n), n, dtype=np.int64)
    idx = np.arange(n)[None, None, :]
    rep = np.min(np.where(R, idx, big), axis=2)
    comps = (touched & (rep == np.arange(n)[None, :])).sum(axis=1)
    ntouch = touched.sum(axis=1)
    forest = (pc == ntouch - comps)
    return R, pc, forest, m

def five_types(n, edges, u, v, w):
    if len(edges) == 0:
        z = np.array([1], dtype=np.int64)
        zz = np.array([0], dtype=np.int64)
        return z, zz.copy(), zz.copy(), zz.copy(), zz.copy()
    R, pc, forest, m = closure_batch(n, edges)
    A_ = R[:, u, v]; B_ = R[:, v, w]; C_ = R[:, u, w]
    def cnt(mask):
        return np.bincount(pc[forest & mask], minlength=m + 1).astype(np.int64)
    D = cnt(A_ & B_)
    B = cnt(A_ & ~B_)           # u~v, v not~ w   (w separate from v; note if u~v and v~w then all)
    Bp = cnt(B_ & ~A_)          # v~w, u separate
    E = cnt(C_ & ~A_ & ~B_)     # u~w only
    A = cnt(~A_ & ~B_ & ~C_)
    return A, B, Bp, E, D

def polymul(*ps):
    out = np.array([1], dtype=np.int64)
    for p in ps:
        out = np.convolve(out, p)
    return out

def polyadd(a, b, sign=1):
    L = max(len(a), len(b))
    a2 = np.pad(a, (0, L - len(a))); b2 = np.pad(b, (0, L - len(b)))
    return a2 + sign * b2

def delta_poly(n, edges, u, v, w):
    A, B, Bp, E, D = five_types(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    d1 = polymul(A + Bp + E, A + B + E)
    d2 = polymul(A, Z)
    delta = polyadd(d1, d2, -1)
    # cross-check the R1831-A form
    t1 = polymul(B + E, Bp + E)
    t2 = polymul(A, D - E)
    delta2 = polyadd(t1, t2, -1)
    ok = np.array_equal(delta, delta2)
    return delta, ok, (A, B, Bp, E, D)

def polar5(A, B, Bp, E, D, a, b, bp, e, d):
    # Phi = polar_Q(c, c') with Q(c)=BB'+BE+B'E+E^2+AE-AD ; returns polynomial
    P_BB = polyadd(polymul(B, bp), polymul(b, Bp))
    P_E = polyadd(polyadd(polymul(B, e), polymul(b, E)),
                  polyadd(polyadd(polymul(Bp, e), polymul(bp, E)), polymul(2 * E, e)))
    P_AE = polyadd(polymul(A, e), polymul(a, E))
    N_AD = polyadd(polymul(A, d), polymul(a, D))
    return polyadd(polyadd(P_BB, P_E), polyadd(P_AE, N_AD, -1))

def contract_edge(n, edges, g):
    a, b = edges[g]
    if a == b:
        return None
    # merge b into a, drop g and self-loops, dedupe by keeping multiplicity
    mapping = list(range(n))
    mapping[b] = a
    order = [x for x in range(n) if x != b]
    newidx = {x: i for i, x in enumerate(order)}
    new_edges = []
    for i, (x, y) in enumerate(edges):
        if i == g:
            continue
        x2, y2 = mapping[x], mapping[y]
        if x2 == y2:
            continue
        new_edges.append((newidx[x2], newidx[y2]))
    T = {u: newidx[u] for u in range(n) if u != b}
    return len(order), new_edges, T

def is_connected(n, edges):
    if n == 0: return True
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    seen = [False] * n; seen[0] = True; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if not seen[y]:
                seen[y] = True; st.append(y)
    return all(seen)

def two_connected(n, edges):
    if n <= 2: return True
    # brute: remove each vertex, check remaining connected
    for z in range(n):
        rem = [x for x in range(n) if x != z]
        idx = {x: i for i, x in enumerate(rem)}
        ee = [(idx[a], idx[b]) for (a, b) in edges if a != z and b != z and a != b]
        if len(rem) >= 2 and not is_connected(len(rem), ee):
            return False
    return is_connected(n, edges)

def sample_graph(n, m, rng):
    pairs = list(itertools.combinations(range(n), 2))
    return rng.sample(pairs, min(m, len(pairs)))

def check_instance(n, edges, u, v, w, tvals):
    """returns dict with flags; assumes uv, vw are non-edges"""
    res = {}
    delta, ok, c = delta_poly(n, edges, u, v, w)
    res['identity'] = bool(ok)
    res['delta_coeff_nonneg'] = bool(np.all(delta >= 0))
    res['delta_vals'] = [float(np.polyval(delta[::-1], t)) for t in tvals]
    res['delta_min'] = min(res['delta_vals'])
    # (BL): Phi over every edge g with <=1 terminal endpoint
    bad_phi = []
    phi_all = True
    for g, (x, y) in enumerate(edges):
        if (x in (u, v, w)) and (y in (u, v, w)):
            continue
        cH = c
        new = contract_edge(n, edges, g)
        if new is None or new[0] < 3:
            continue
        n2, e2, T = new
        try:
            tu, tv, tw = T[u], T[v], T[w]
        except KeyError:
            continue
        if len({tu, tv, tw}) < 3:
            continue
        a, b, bp, e, d = five_types(n2, e2, tu, tv, tw)
        phi = polar5(*cH, a, b, bp, e, d)
        if not np.all(phi >= 0):
            phi_all = False
            if len(bad_phi) < 4:
                bad_phi.append({'g': g, 'phi': [int(t) for t in phi]})
        # also value-level at sampled t
        for t in tvals:
            if np.polyval(phi[::-1], t) < 0:
                phi_all = False
                if len(bad_phi) < 4:
                    bad_phi.append({'g': g, 't': float(t), 'phi_val': float(np.polyval(phi[::-1], t))})
                break
    res['BL_ok'] = bool(phi_all)
    res['BL_bad'] = bad_phi
    return res

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'selftest'
    tvals = [0.2, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0]
    if mode == 'selftest':
        # validate five_types against a Fraction brute force on random small multigraphs
        from fractions import Fraction as Fr
        rng = random.Random(7)
        def brute(n, edges, u, v, w, t):
            m = len(edges); par = list(range(n))
            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]; x = par[x]
                return x
            A=B=Bp=E=D=Fr(0)
            for mask in range(1 << m):
                par[:] = list(range(n)); wgt = Fr(1); ok = True
                for i in range(m):
                    if (mask >> i) & 1:
                        x, y = edges[i]
                        rx, ry = find(x), find(y)
                        if rx == ry: ok = False; break
                        par[rx] = ry; wgt *= t
                if not ok: continue
                ru, rv, rw = find(u), find(v), find(w)
                if ru == rv and rv == rw: D += wgt
                elif ru == rv: B += wgt
                elif rv == rw: Bp += wgt
                elif ru == rw: E += wgt
                else: A += wgt
            return A, B, Bp, E, D
        bad = 0
        for trial in range(40):
            n = rng.choice([4, 5, 6])
            pairs = list(itertools.combinations(range(n), 2))
            m = rng.randint(3, min(9, len(pairs) + 2))
            edges = []
            for _ in range(m):
                if edges and rng.random() < 0.15:
                    edges.append(edges[rng.randrange(len(edges))])  # parallel copy
                else:
                    edges.append(rng.choice(pairs))
            u, v, w = rng.sample(range(n), 3)
            A, B, Bp, E, D = five_types(n, edges, u, v, w)
            t = Fr(3, 2)
            vv = [int(np.polyval(p[::-1], t)) for p in (A, B, Bp, E, D)]
            bb = brute(n, edges, u, v, w, t)
            if [int(x) for x in vv] != [int(x) for x in bb]:
                bad += 1
                print('MISMATCH', n, edges, u, v, w, vv, bb)
        print('selftest mismatches:', bad, 'of 40')
    elif mode == 'search':
        seed = int(sys.argv[2]); trials = int(sys.argv[3])
        rng = random.Random(seed)
        stat = {'inst': 0, 'delta_coeff_viol': 0, 'delta_value_viol': 0, 'BL_viol': 0,
                'identity_fail': 0, 'examples': []}
        for _ in range(trials):
            n = rng.choice([7, 8, 9, 10])
            m = rng.randint(n, min(2 * n - 2, n + 6))
            edges = sample_graph(n, m, rng)
            if not is_connected(n, edges):
                continue
            if rng.random() < 0.5 and not two_connected(n, edges):
                continue
            u, v, w = rng.sample(range(n), 3)
            if (min(u,v),max(u,v)) in edges or (min(v,w),max(v,w)) in edges:
                continue
            r = check_instance(n, edges, u, v, w, tvals)
            stat['inst'] += 1
            if not r['identity']: stat['identity_fail'] += 1
            if not r['delta_coeff_nonneg']: stat['delta_coeff_viol'] += 1
            if r['delta_min'] < 0: stat['delta_value_viol'] += 1
            if not r['BL_ok']: stat['BL_viol'] += 1
            if (not r['BL_ok'] or not r['delta_coeff_nonneg'] or r['delta_min'] < 0) and len(stat['examples']) < 10:
                stat['examples'].append({'n': n, 'edges': edges, 'u': u, 'v': v, 'w': w,
                                         'minus': r['delta_min'], 'BL': r['BL_bad'],
                                         'coeff_ok': r['delta_coeff_nonneg']})
        json.dump(stat, sys.stdout, default=str); print()
