import numpy as np, itertools, json, sys, time, os

# Exhaustive gate: coefficient-level Delta >= 0 for ALL 2-connected labelled graphs on n=7
# with m edges in a given range, and ALL ordered triples (u,v,w) with uv, vw non-edges.
# Exact integer polynomials.  Writes incremental JSON to a checkpoint file.

def closure_batch(n, edges):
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
    touched = A.any(axis=2)
    big = np.full((N, n, n), n, dtype=np.int64)
    idx = np.arange(n)[None, None, :]
    rep = np.min(np.where(R, idx, big), axis=2)
    comps = (touched & (rep == np.arange(n)[None, :])).sum(axis=1)
    ntouch = touched.sum(axis=1)
    forest = (pc == ntouch - comps)
    return R, pc, forest, m

def check_all_triples(n, edges):
    """returns (n_triples, n_viol_coeff, n_viol_value, example)"""
    m = len(edges)
    R, pc, forest, _ = closure_batch(n, edges)
    fs = forest
    idxs = np.where(fs)[0]
    if len(idxs) == 0:
        return 0, 0, 0, None
    pcf = pc[fs]
    Z = np.bincount(pcf, minlength=m + 1).astype(np.int64)
    edge_set = set(edges)
    nt = 0; vc = 0; vv = 0; ex = None
    tvals = (0.5, 1, 2, 5)
    for u in range(n):
        for v in range(n):
            if v == u:
                continue
            if (min(u, v), max(u, v)) in edge_set:
                continue
            for w in range(n):
                if w == u or w == v:
                    continue
                if (min(v, w), max(v, w)) in edge_set:
                    continue
                # only unordered {v,w} pairs to halve work: fix ordering by requiring v<w? keep simple: use unordered (u; v<w)
                if u != 0 or v > w:
                    pass
                nt += 1
                uv = R[:, u, v]; vw = R[:, v, w]; uw = R[:, u, w]
                D = np.bincount(pcf[uv[fs] & vw[fs]], minlength=m + 1).astype(np.int64)
                B = np.bincount(pcf[uv[fs] & ~vw[fs]], minlength=m + 1).astype(np.int64)
                Bp = np.bincount(pcf[vw[fs] & ~uv[fs]], minlength=m + 1).astype(np.int64)
                E = np.bincount(pcf[uw[fs] & ~uv[fs] & ~vw[fs]], minlength=m + 1).astype(np.int64)
                # Delta = (B+E)(B'+E) - A(D-E), A = Z - B-B'-E-D
                A = Z - B - Bp - E - D
                lhs = np.convolve(B + E, Bp + E)
                rhs = np.convolve(A, D - E)
                L = max(len(lhs), len(rhs))
                lhs = np.pad(lhs, (0, L - len(lhs))); rhs = np.pad(rhs, (0, L - len(rhs)))
                d = lhs - rhs
                if np.any(d < 0):
                    vc += 1
                    if ex is None:
                        ex = {'u': u, 'v': v, 'w': w, 'd': [int(x) for x in d]}
                else:
                    for t in tvals:
                        if np.polyval(d[::-1], t) < 0:
                            vv += 1
                            break
    return nt, vc, vv, ex

def is_connected(n, edges):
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
    if n <= 2:
        return True
    if not is_connected(n, edges):
        return False
    for z in range(n):
        rem = [x for x in range(n) if x != z]
        idx = {x: i for i, x in enumerate(rem)}
        ee = [(idx[a], idx[b]) for (a, b) in edges if a != z and b != z]
        if not is_connected(len(rem), ee):
            return False
    return True

def main(m_lo, m_hi, out_path):
    n = 7
    pairs = list(itertools.combinations(range(n), 2))
    P = len(pairs)
    t0 = time.time()
    res = {'n': n, 'm_range': [m_lo, m_hi], 'graphs': 0, 'triples': 0,
           'coeff_viol': 0, 'value_viol': 0, 'examples': [], 'sec': 0}
    for m in range(m_lo, m_hi + 1):
        for comb in itertools.combinations(range(P), m):
            edges = [pairs[i] for i in comb]
            if not two_connected(n, edges):
                continue
            res['graphs'] += 1
            nt, vc, vv, ex = check_all_triples(n, edges)
            res['triples'] += nt
            res['coeff_viol'] += vc
            res['value_viol'] += vv
            if ex is not None and len(res['examples']) < 10:
                res['examples'].append({'edges': edges, **ex})
            if res['graphs'] % 2000 == 0:
                res['sec'] = round(time.time() - t0, 1)
                with open(out_path, 'w') as f:
                    json.dump(res, f, default=str)
    res['sec'] = round(time.time() - t0, 1)
    with open(out_path, 'w') as f:
        json.dump(res, f, default=str)
    print(json.dumps(res, default=str))

if __name__ == '__main__':
    m_lo = int(sys.argv[1]); m_hi = int(sys.argv[2]); out = sys.argv[3]
    main(m_lo, m_hi, out)
