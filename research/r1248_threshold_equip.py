"""
R1248. Two decisive computations on the (L) core (Kahn k=2 edge negative correlation).

  R_ef(t) = Z_{G/e}(t) Z_{G/f}(t) - Z_G(t) Z_{G/ef}(t),   Z_G(t) = sum over forests F of t^{|F|}.
  Kahn (k=2) <=> R_ef(t) >= 0 for all t > 0, all edge pairs (e,f).

(A) Characterize the "equipotential" residual pairs H0 = H1 = 0 (H_i = coef of the
    lambda-expansion, i.e. top coefficients of R_ef in the ASCENDING t-degree) on atlas n<=7.
(B) The large-lambda threshold  C_G = max over pairs of the largest positive root of R_ef(t);
    study whether C_G grows with n (this decides whether the near-UST / Burton-Pemantle
    route closes (L) at a FIXED lambda).

Engine: Z via connected-partition SUBSET DP, O(3^n), exact integer arithmetic.
Cross-validated against research/kahn_verify.py (Bell(n) partition enumeration).
ASCII only (convention D-79).
"""
import sys, time, itertools, random
import numpy as np
sys.path.insert(0, '.')
from research.kahn_verify import GraphEngine, det_bareiss

# ----------------------------------------------------------------------------
# subset-DP forest partition function  (ascending-degree integer coeff list)
# ----------------------------------------------------------------------------
def z_poly_dp(n, edges):
    if n == 0:
        return [1]
    N = 1 << n
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= (1 << b)
        adj[b] |= (1 << a)
    conn = bytearray(N)
    conn[0] = 1
    for S in range(1, N):
        low = S & (-S)
        seen = low
        frontier = low
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & (-f)
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            nxt &= S & ~seen
            seen |= nxt
            frontier = nxt
        if seen == S:
            conn[S] = 1
    tau = [0] * N
    for S in range(1, N):
        if not conn[S]:
            continue
        k = bin(S).count('1')
        if k == 1:
            tau[S] = 1
            continue
        verts = [i for i in range(n) if (S >> i) & 1]
        idx = {v: i for i, v in enumerate(verts)}
        L = [[0] * k for _ in range(k)]
        for (a, b) in edges:
            if ((S >> a) & 1) and ((S >> b) & 1):
                ia = idx[a]; ib = idx[b]
                L[ia][ia] += 1; L[ib][ib] += 1
                L[ia][ib] -= 1; L[ib][ia] -= 1
        M = [row[:k - 1] for row in L[:k - 1]]
        tau[S] = det_bareiss(M)
    Z = [None] * N
    Z[0] = [1]
    for S in range(1, N):
        k = bin(S).count('1')
        low = S & (-S)
        rest = S ^ low
        acc = [0] * k
        sub = rest
        while True:
            T = sub | low
            if conn[T]:
                zr = Z[S ^ T]
                off = bin(T).count('1') - 1
                cpv = tau[T]
                for j, cv in enumerate(zr):
                    if cv:
                        acc[off + j] += cpv * cv
            if sub == 0:
                break
            sub = (sub - 1) & rest
        while len(acc) > 1 and acc[-1] == 0:
            acc.pop()
        Z[S] = acc
    return Z[N - 1]


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i + j] += a * b
    return r


def psub(p, q):
    m = max(len(p), len(q))
    r = [0] * m
    for i in range(m):
        a = p[i] if i < len(p) else 0
        b = q[i] if i < len(q) else 0
        r[i] = a - b
    return r


def ptrim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def contract(n, edges, elist):
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b) in elist:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    roots = {}
    newlab = []
    for v in range(n):
        r = find(v)
        if r not in roots:
            roots[r] = len(roots)
        newlab.append(roots[r])
    ne = []
    for (a, b) in edges:
        x, y = newlab[a], newlab[b]
        if x != y:
            ne.append((x, y))
    return len(roots), ne


def R_poly(n, edges, e, f):
    Z = z_poly_dp(n, edges)
    ne, ee = contract(n, edges, [e]); Z1 = z_poly_dp(ne, ee)
    nf, ef = contract(n, edges, [f]); Z2 = z_poly_dp(nf, ef)
    ng, eg = contract(n, edges, [e, f]); Z3 = z_poly_dp(ng, eg)
    return ptrim(psub(pmul(Z1, Z2), pmul(Z, Z3)))


def largest_pos_root(p):
    p = list(p)
    i = 0
    while i < len(p) - 1 and p[i] == 0:
        i += 1
    p = p[i:]
    if len(p) <= 1:
        return None
    c = np.array(p, dtype=float)
    mx = np.max(np.abs(c))
    if mx == 0:
        return None
    c = c / mx
    r = np.roots(c[::-1])
    best = None
    for z in r:
        if abs(z.imag) <= 1e-7 * max(1.0, abs(z.real)) and z.real > 1e-9:
            if best is None or z.real > best:
                best = z.real
    return best


def all_edge_pairs(n, edges):
    for i, j in itertools.combinations(range(len(edges)), 2):
        e, f = edges[i], edges[j]
        if set(e) & set(f):
            continue
        yield e, f


# ----------------------------------------------------------------------------
def cross_validate():
    print("=== cross-validation: subset-DP Z vs Bell-partition Z (connected n<=6) ===")
    bad = 0; tot = 0
    for n in range(2, 7):
        pairs = list(itertools.combinations(range(n), 2))
        seen = set(); lst = []
        for mask in range(1, 1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            g = GraphEngine(n, edges)
            if not g.block_connected(tuple(range(n))):
                continue
            best = None
            for perm in itertools.permutations(range(n)):
                ee = tuple(sorted(tuple(sorted((perm[a], perm[b]))) for (a, b) in edges))
                if best is None or ee < best:
                    best = ee
            if best in seen:
                continue
            seen.add(best); lst.append(edges)
        for edges in lst:
            Za = [int(x) for x in GraphEngine(n, edges).Z_poly_uniform()]
            Zb = z_poly_dp(n, edges)
            tot += 1
            if Za != Zb:
                bad += 1
                print("  MISMATCH n=%d edges=%s  %s vs %s" % (n, edges, Za, Zb))
    print("  checked %d connected graphs, mismatches %d" % (tot, bad))
    return bad == 0


def part_A(nmax=7):
    """H0 = [t^{2n-4}] R_ef, H1 = [t^{2n-5}] R_ef  (ascending degree; D = 2n-4)."""
    import networkx as nx
    print()
    print("=== (A) equipotential pairs (H0=H1=0) on atlas n<=%d ===" % nmax)
    resid = []
    Rzero = 0
    for g in nx.graph_atlas_g():
        n = g.number_of_nodes()
        if n < 4 or n > nmax or not nx.is_connected(g):
            continue
        edges = [tuple(sorted(e)) for e in g.edges()]
        two = nx.is_biconnected(g)
        D = 2 * n - 4
        for (e, f) in all_edge_pairs(n, edges):
            R = R_poly(n, edges, e, f)
            H0 = R[D] if D < len(R) else 0
            H1 = R[D - 1] if D - 1 < len(R) else 0
            if H0 == 0 and H1 == 0:
                if all(c == 0 for c in R):
                    Rzero += 1
                else:
                    resid.append((n, edges, e, f, list(R), two))
    print("  pairs with H0=H1=0 and R == 0 identically : %d" % Rzero)
    print("  residual pairs H0=H1=0 but R != 0         : %d" % len(resid))
    dist = {}
    for (n, edges, e, f, R, two) in resid:
        s = sep_size(n, edges, e, f)
        key = (two, s)
        dist[key] = dist.get(key, 0) + 1
    print("  (2-connected?, min-vertex-cut) histogram:")
    for k in sorted(dist, key=lambda z: (not z[0], -1 if z[1] is None else z[1])):
        print("     two=%s cut=%s : %d" % (k[0], k[1], dist[k]))
    neg = [r for r in resid if any(c < 0 for c in r[4])]
    print("  residual pairs with a NEGATIVE coefficient:", len(neg))
    print("  non-2-connected residual pairs (potential R1206-A exception):")
    for (n, edges, e, f, R, two) in resid:
        if not two:
            s = sep_size(n, edges, e, f)
            print("    n=%d edges=%s e=%s f=%s cut=%s R=%s" % (n, edges, e, f, s, R))
    print("  2-connected residual pairs needing a >=3-vertex cut:")
    for (n, edges, e, f, R, two) in resid:
        if two:
            s = sep_size(n, edges, e, f)
            if s is not None and s >= 3:
                print("    n=%d edges=%s e=%s f=%s cut=%s R=%s" % (n, edges, e, f, s, R))
    return resid


def sep_size(n, edges, e, f):
    ve = set(e); vf = set(f)
    others = [v for v in range(n) if v not in ve and v not in vf]
    for k in range(0, len(others) + 1):
        for S in itertools.combinations(others, k):
            Sset = set(S)
            adj = {v: set() for v in range(n) if v not in Sset}
            for (a, b) in edges:
                if a in adj and b in adj:
                    adj[a].add(b); adj[b].add(a)
            stack = [v for v in ve if v not in Sset]
            seen = set(stack)
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y); stack.append(y)
            if not (seen & (vf - Sset)):
                return k
    return None


# ----------------------------------------------------------------------------
def part_B():
    print()
    print("=== (B) large-lambda threshold C_G (max over pairs of largest positive root) ===")
    families = []
    for n in range(4, 9):
        families.append(("K%d" % n, n, [(i, j) for i in range(n) for j in range(i + 1, n)]))
    for n in range(6, 13):
        families.append(("C%d" % n, n, [(i, (i + 1) % n) for i in range(n)]))
    for n in range(3, 7):
        families.append(("Ladder%d" % n, 2 * n,
                         [(i, i + 1) for i in range(n - 1)] + [(n + i, n + i + 1) for i in range(n - 1)]
                         + [(i, n + i) for i in range(n)]))
    rng = random.Random(20261007)
    for n in range(8, 12):
        m = int(round(1.5 * n))
        edges = set()
        while len(edges) < m:
            a, b = rng.sample(range(n), 2)
            edges.add((min(a, b), max(a, b)))
        families.append(("ER%d(m=%d)" % (n, len(edges)), n, sorted(edges)))
    print("  %-14s %-4s %-6s %-9s %-9s" % ("graph", "n", "pairs", "maxroot", "argmax"))
    for (name, n, edges) in families:
        t0 = time.time()
        pairs = list(all_edge_pairs(n, edges))
        lim = 25 if n <= 11 else 12
        if len(pairs) > lim:
            pairs = random.Random(1).sample(pairs, lim)
        mx = -1.0; arg = None
        for (e, f) in pairs:
            R = R_poly(n, edges, e, f)
            r = largest_pos_root(R)
            if r is not None and r > mx:
                mx = r; arg = (e, f)
        print("  %-14s %-4d %-6d %-9.4f %s   (%.1fs)" % (name, n, len(pairs), mx, arg, time.time() - t0),
              flush=True)


if __name__ == "__main__":
    ok = cross_validate()
    if not ok:
        print("CROSS-VALIDATION FAILED -> abort")
        sys.exit(1)
    part_A()
    part_B()
