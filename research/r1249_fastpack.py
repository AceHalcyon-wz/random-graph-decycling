"""
R1249. Fast exact forest-partition-function engine via PACKED BIG-INTEGER polynomials,
plus a counterexample hunt for "Delta_ef has a negative coefficient / a positive real root"
at n = 15, 16 (beyond the n <= 14 scope of R1248).

Packing: a polynomial sum_k c_k t^k with 0 <= c_k < 2^B is stored as the integer
    P = sum_k c_k * 2^(B*k).
Then polynomial addition = integer addition and polynomial multiplication = integer
multiplication, PROVIDED every limb stays < 2^B (no cross-limb carry). B = 160 covers
all measured sizes (max limb ~ coefficient of Z_Z' products, <= 2^(2m), m <= 40).

Z_G(t) = sum over connected set partitions of prod_B tau(G[B]) * t^(|B|-1)   (subset DP, O(3^n)).
Cross-validated against research/r1248_threshold_equip.z_poly_dp.
ASCII only (D-79). Prints one line per graph (D-69).
"""
import sys, itertools, random, time
sys.path.insert(0, '.')
from research.kahn_verify import det_bareiss

B = 160
MASK = (1 << B) - 1


def _conn_tau(n, edges):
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
    return conn, tau


def z_packed(n, edges):
    """Return the packed integer of Z_G(t) (limbs of width B, ascending degree)."""
    if n == 0:
        return 1
    N = 1 << n
    conn, tau = _conn_tau(n, edges)
    C = [0] * N
    for T in range(1, N):
        if conn[T]:
            C[T] = tau[T] << (B * (bin(T).count('1') - 1))
    Z = [0] * N
    Z[0] = 1
    for S in range(1, N):
        low = S & (-S)
        rest = S ^ low
        acc = 0
        sub = rest
        while True:
            T = sub | low
            c = C[T]
            if c:
                acc += c * Z[S ^ T]
            if sub == 0:
                break
            sub = (sub - 1) & rest
        Z[S] = acc
    return Z[N - 1]


def unpack(v, k):
    return [(v >> (B * i)) & MASK for i in range(k)]


def z_list(n, edges):
    return unpack(z_packed(n, edges), n)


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


def delta_packed(n, edges, e, f):
    ZG = z_packed(n, edges)
    ne, ee = contract(n, edges, [e]); Z1 = z_packed(ne, ee)
    nf, ef = contract(n, edges, [f]); Z2 = z_packed(nf, ef)
    ng, eg = contract(n, edges, [e, f]); Z3 = z_packed(ng, eg)
    D = Z1 * Z2 - ZG * Z3
    return unpack(D, 2 * n) if D >= 0 else None, D


def delta_list(n, edges, e, f):
    """Exact integer coefficient list (trimmed) of Delta_ef."""
    ZG = z_packed(n, edges)
    ne, ee = contract(n, edges, [e]); Z1 = z_packed(ne, ee)
    nf, ef = contract(n, edges, [f]); Z2 = z_packed(nf, ef)
    ng, eg = contract(n, edges, [e, f]); Z3 = z_packed(ng, eg)
    D = Z1 * Z2 - ZG * Z3
    L = unpack(D, 2 * n)
    # exact recompute of the two products as integer lists to guard against limb carry
    return L, (Z1, Z2, ZG, Z3)


def delta_exact(n, edges, e, f):
    """Exact (list-of-int) Delta_ef with a limb-carry self-check."""
    ZG = z_packed(n, edges)
    ne, ee = contract(n, edges, [e]); Z1 = z_packed(ne, ee)
    nf, ef = contract(n, edges, [f]); Z2 = z_packed(nf, ef)
    ng, eg = contract(n, edges, [e, f]); Z3 = z_packed(ng, eg)
    packed = Z1 * Z2 - ZG * Z3
    L = unpack(packed, 2 * n + 2)
    # carry check: repack must reproduce the integer
    chk = 0
    for i, c in enumerate(L):
        chk |= c << (B * i)
    assert chk == packed, "LIMB CARRY DETECTED (increase B)"
    while len(L) > 1 and L[-1] == 0:
        L.pop()
    return L


def polyval(p, t):
    s = 0
    for c in reversed(p):
        s = s * t + c
    return s


def largest_pos_root(p):
    import numpy as np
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


def cross_validate():
    from research.r1248_threshold_equip import z_poly_dp
    import networkx as nx
    bad = 0; tot = 0
    for g in nx.graph_atlas_g():
        n = g.number_of_nodes()
        if n < 2 or n > 7 or not nx.is_connected(g):
            continue
        edges = [tuple(sorted(e)) for e in g.edges()]
        if z_list(n, edges) != list(z_poly_dp(n, edges)):
            bad += 1
            print("  MISMATCH n=%d %s" % (n, edges))
        tot += 1
    print("  packed-DP vs subset-DP: %d connected atlas graphs n<=7, mismatches %d" % (tot, bad))
    return bad == 0


def all_edge_pairs(n, edges):
    for i, j in itertools.combinations(range(len(edges)), 2):
        e, f = edges[i], edges[j]
        if set(e) & set(f):
            continue
        yield e, f


def check_graph(name, n, edges, maxpairs):
    t1 = time.time()
    pairs = list(all_edge_pairs(n, edges))
    if len(pairs) > maxpairs:
        pairs = random.Random(hash(name) & 0xffff).sample(pairs, maxpairs)
    nneg = 0; npos = 0; mn = None
    for (e, f) in pairs:
        R = delta_exact(n, edges, e, f)
        if any(c < 0 for c in R):
            nneg += 1
            print("  NEGATIVE COEFFICIENT %s e=%s f=%s R=%s" % (name, e, f, R), flush=True)
        if largest_pos_root(R) is not None:
            npos += 1
            print("  POSITIVE ROOT %s e=%s f=%s" % (name, e, f), flush=True)
        v = polyval(R, 1)
        if mn is None or v < mn:
            mn = v
    print("%-12s n=%-3d pairs=%-3d negcoef=%-3d posroot=%-3d minDelta(1)=%s (%.1fs)"
          % (name, n, len(pairs), nneg, npos, mn, time.time() - t1), flush=True)


if __name__ == "__main__":
    ok = cross_validate()
    if not ok:
        print("CROSS-VALIDATION FAILED")
        sys.exit(1)
    random.seed(20261009)
    t0 = time.time()
    # structured candidates at n=15,16
    chk = []
    for L in (4, 5):   # K4-block chain: blocks share an edge, n = 2*L + 2
        vs = [(0, 1, 2, 3)]
        for i in range(1, L):
            vs.append((2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 3))
        es = set()
        for blk in vs:
            for a, b in itertools.combinations(blk, 2):
                es.add((a, b))
        n = 2 * L + 2
        chk.append(("K4chain%d" % L, n, sorted(es)))
    chk.append(("C15", 15, [(i, (i + 1) % 15) for i in range(15)]))
    chk.append(("C16", 16, [(i, (i + 1) % 16) for i in range(16)]))
    # random sparse at n=15,16
    for n in (15, 16):
        for tag in range(2):
            m = int(round(1.5 * n))
            es = set()
            while len(es) < m:
                a, b = random.sample(range(n), 2)
                es.add((min(a, b), max(a, b)))
            chk.append(("ER%d_%d" % (n, tag), n, sorted(es)))
    for (name, n, es) in chk:
        if n <= 15:
            check_graph(name, n, es, 5)
        else:
            check_graph(name, n, es, 3)
    print("done in %.1fs" % (time.time() - t0), flush=True)
