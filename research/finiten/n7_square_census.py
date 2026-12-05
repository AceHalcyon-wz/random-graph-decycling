import numpy as np, itertools, json, sys, random
sys.path.insert(0, 'research/finiten')
import sympy as sp

t = sp.symbols('t')

def closure_batch(n, edges):
    m = len(edges)
    E = np.zeros((m, n, n), dtype=np.int64)
    for i, (a, b) in enumerate(edges):
        E[i, a, b] = 1; E[i, b, a] = 1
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

def five(R, pc, forest, m, u, v, w):
    def cnt(mask):
        return np.bincount(pc[forest & mask], minlength=m + 1).astype(np.int64)
    A = cnt(~R[:, u, v] & ~R[:, v, w] & ~R[:, u, w])
    B = cnt(R[:, u, v] & ~R[:, v, w])
    Bp = cnt(R[:, v, w] & ~R[:, u, v])
    E = cnt(R[:, u, w] & ~R[:, u, v] & ~R[:, v, w])
    D = cnt(R[:, u, v] & R[:, v, w])
    return A, B, Bp, E, D

def poly_add(p, q, s=1):
    L = max(len(p), len(q)); p = np.pad(p, (0, L - len(p))); q = np.pad(q, (0, L - len(q)))
    return p + s * q

def poly_mul(p, q):
    return np.convolve(p, q)

def delta_of(A, B, Bp, E, D):
    return poly_add(poly_mul(B + E, Bp + E), poly_mul(A, D - E), -1)

def square_form(coeffs):
    """test: coeffs = t^a (1+t)^b P^2 with P in Z[t]"""
    c = [int(x) for x in coeffs]
    while c and c[-1] == 0: c.pop()
    if not c: return True, 'zero'
    a = 0
    while a < len(c) and c[a] == 0: a += 1
    q = c[a:]
    P = sp.Poly(q, t, domain=sp.ZZ)
    b = 0
    lin = sp.Poly(1 + t, t, domain=sp.ZZ)
    while True:
        qq, r = sp.div(P, lin, t)
        qq = sp.Poly(qq, t, domain=sp.ZZ)
        if r.is_zero:
            P = qq; b += 1
        else:
            break
    if P.degree() < 0: return True, 'zero'
    if P.degree() % 2 != 0: return False, str(sp.factor(P.as_expr()))
    cont = P.content()
    fl = sp.factor_list(P.as_expr())
    all_even = all(e % 2 == 0 for f, e in fl[1])
    is_sq_const = False
    if all_even:
        k = int(round(abs(cont) ** 0.5))
        is_sq_const = (k * k == abs(cont))
    if all_even and is_sq_const:
        return True, 'sq'
    return False, str(sp.factor(P.as_expr()))

def is_connected(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    seen = [False] * n; seen[0] = True; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if not seen[y]: seen[y] = True; st.append(y)
    return all(seen)

def two_connected(n, edges):
    if n <= 2: return True
    if not is_connected(n, edges): return False
    for z in range(n):
        rem = [x for x in range(n) if x != z]
        idx = {x: i for i, x in enumerate(rem)}
        ee = [(idx[a], idx[b]) for (a, b) in edges if a != z and b != z]
        if not is_connected(len(rem), ee): return False
    return True

if __name__ == '__main__':
    m_edges = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
    n = 7
    pairs = list(itertools.combinations(range(n), 2))
    P = len(pairs)
    stats = {'graphs': 0, 'triples': 0, 'sq_form': 0, 'has_square_factor_only': 0, 'neither': 0,
             'examples_sq': [], 'examples_neither': []}
    t0 = 0
    for comb in itertools.combinations(range(P), m_edges):
        edges = [pairs[i] for i in comb]
        if not two_connected(n, edges): continue
        stats['graphs'] += 1
        R, pc, forest, m = closure_batch(n, edges)
        Eset = set(edges)
        for u, v, w in itertools.permutations(range(n), 3):
            if (min(u,v),max(u,v)) in Eset or (min(v,w),max(v,w)) in Eset: continue
            A, B, Bp, E, D = five(R, pc, forest, m, u, v, w)
            d = delta_of(A, B, Bp, E, D)
            stats['triples'] += 1
            ok, info = square_form(d)
            if ok:
                stats['sq_form'] += 1
                if len(stats['examples_sq']) < 3 and info == 'sq*k':
                    stats['examples_sq'].append([u, v, w, [int(x) for x in d]])
            else:
                # does it at least contain a square factor?
                if '**2' in info:
                    stats['has_square_factor_only'] += 1
                else:
                    stats['neither'] += 1
                    if len(stats['examples_neither']) < 3:
                        stats['examples_neither'].append([u, v, w, [int(x) for x in d], info])
        if stats['graphs'] >= limit:
            break
    print(json.dumps(stats, default=str))
