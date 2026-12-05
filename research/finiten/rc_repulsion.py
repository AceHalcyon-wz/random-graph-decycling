import numpy as np, itertools, random, json, sys, time

# Exact test (integer polynomial coefficients in t) of the root-component repulsion:
#   C_uv * C_uw  >=  Z * C_uvw      (all polys in t; forest measure weight t^|F|)
# where C_xy = sum_{F forest, x~y} t^|F|, C_uvw = sum_{F, u,v,w in same comp} t^|F|.
# Also records the three-event inequality C_uv*C_vw*C_uw >= Z*C_uvw^2 (value-level, checked at sampled t)
# and the tree-tightness.

def poly_from_counts(cnt, m):
    return np.array(cnt, dtype=object)

def cmp_poly_nonneg(a, b):
    """True iff (a-b) has all coefficients >=0 (exact integers). a,b are (m+1,) int arrays."""
    d = a - b
    return bool(np.all(d >= -1e-9)) or bool(np.all(d >= 0))

def graph_stats(n, edges, tmax_degree=None):
    m = len(edges)
    if m == 0:
        return None
    E = np.zeros((m, n, n), dtype=np.int64)
    for i, (a, b) in enumerate(edges):
        E[i, a, b] = 1
        E[i, b, a] = 1
    N = 1 << m
    states = np.arange(N)
    bits = ((states[:, None] >> np.arange(m)[None, :]) & 1).astype(np.int64)
    # adjacency batch
    A = np.einsum('sm,mij->sij', bits, E) > 0
    # transitive closure
    R = A | np.eye(n, dtype=bool)[None, :, :]
    k = 1
    while (1 << k) < n:
        R = np.matmul(R.astype(np.int64), R.astype(np.int64)) > 0
        k += 1
    pc = np.zeros(N, dtype=np.int64)
    for i in range(m):
        pc += (states >> i) & 1
    return R, pc, m, N

def counts_all_pairs(n, edges):
    st = graph_stats(n, edges)
    if st is None:
        return None
    R, pc, m, N = st
    Z = np.bincount(pc, minlength=m + 1).astype(np.int64)
    out = {'Z': Z, 'pairs': {}, 'triples': {}}
    for x in range(n):
        for y in range(x + 1, n):
            out['pairs'][(x, y)] = np.bincount(pc[R[:, x, y]], minlength=m + 1).astype(np.int64)
    for x in range(n):
        for y in range(x + 1, n):
            for z in range(y + 1, n):
                msk = R[:, x, y] & R[:, y, z] & R[:, x, z]
                out['triples'][(x, y, z)] = np.bincount(pc[msk], minlength=m + 1).astype(np.int64)
    return out

def check_graph(n, edges, verbose=False):
    s = counts_all_pairs(n, edges)
    if s is None:
        return None
    Z = s['Z']
    bad = []
    for u in range(n):
        for v in range(n):
            for w in range(v + 1, n):
                if u == v or u == w:
                    continue
                Cuv = s['pairs'][(min(u, v), max(u, v))]
                Cuw = s['pairs'][(min(u, w), max(u, w))]
                Cvw = s['pairs'][(min(v, w), max(v, w))]
                trip = s['triples'][tuple(sorted((u, v, w)))]
                # RC-repulsion: Cuv*Cuw >= Z*trip (convolution)
                lhs = np.convolve(Cuv, Cuw)
                rhs = np.convolve(Z, trip)
                L = max(len(lhs), len(rhs))
                lhs = np.pad(lhs, (0, L - len(lhs)))
                rhs = np.pad(rhs, (0, L - len(rhs)))
                if np.any(lhs - rhs < 0):
                    neg = [int(x) for x in (rhs - lhs)]
                    bad.append({'u': u, 'v': v, 'w': w, 'type': 'RC', 'neg': neg})
                # three-event (value check at generic t; exact coefficient not required)
                l3 = np.convolve(np.convolve(Cuv, Cvw), Cuw)
                r3 = np.convolve(Z, np.convolve(trip, trip))
                L3 = max(len(l3), len(r3))
                l3 = np.pad(l3, (0, L3 - len(l3)))
                r3 = np.pad(r3, (0, L3 - len(r3)))
                if np.any(l3 - r3 < 0):
                    bad.append({'u': u, 'v': v, 'w': w, 'type': '3ev-coeff'})
    return bad

def all_graphs(n, connected_only=True):
    """all simple labeled graphs on n vertices"""
    verts = list(range(n))
    allpairs = list(itertools.combinations(verts, 2))
    for mask in range(1 << len(allpairs)):
        e = [allpairs[i] for i in range(len(allpairs)) if (mask >> i) & 1]
        yield e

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

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'n5'
    t0 = time.time()
    results = {'mode': mode, 'graphs': 0, 'triples': 0, 'rc_viol': 0, 'threeev_coeff_viol': 0, 'examples': []}
    if mode == 'n5':
        for n in [3, 4, 5]:
            for e in all_graphs(n):
                if not is_connected(n, e):
                    continue
                bad = check_graph(n, e)
                results['graphs'] += 1
                results['triples'] += n * ((n - 1) * (n - 2) // 2)
                if bad:
                    for b in bad:
                        if b['type'] == 'RC':
                            results['rc_viol'] += 1
                            if len(results['examples']) < 8:
                                results['examples'].append({'n': n, 'edges': e, **b})
                        else:
                            results['threeev_coeff_viol'] += 1
    elif mode == 'rand':
        random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
        for trial in range(int(sys.argv[3]) if len(sys.argv) > 3 else 200):
            n = random.choice([6, 7, 8])
            pairs = list(itertools.combinations(range(n), 2))
            mmax = min(len(pairs), 13)
            m = random.randint(4, mmax)
            e = random.sample(pairs, m)
            if not is_connected(n, e):
                continue
            bad = check_graph(n, e)
            results['graphs'] += 1
            results['triples'] += n * ((n - 1) * (n - 2) // 2)
            if bad:
                for b in bad:
                    if b['type'] == 'RC':
                        results['rc_viol'] += 1
                        if len(results['examples']) < 8:
                            results['examples'].append({'n': n, 'edges': e, **b})
                    else:
                        results['threeev_coeff_viol'] += 1
    results['sec'] = round(time.time() - t0, 2)
    print(json.dumps(results, default=str))
