"""
R1207 -- Rayleigh reformulation of the compensation inequality (GAP-43/44/45/46 core).

THEORY (all algebra below is exact integer arithmetic on layer-counts):

  H finite (multi)graph, terminals u,v,a,b (distinct for the identity test).
  Z_H(w) := sum_{F forest of H} prod_{e in F} w_e          (forest / arboreal-gas polynomial)
  For a forest F write X=[u<->v], Y=[a<->b], cross, BAD=(~X)(~Y)(~cross).
  Z_A := sum_{F in class A} prod w.

  LEMMA 1 (two-ghost-edge identity).  Put G := H + e1 + e2, e1={u,v}, e2={a,b}
  (new edges, weights r and s; edges of H carry weight t).  Then
        Z_G(r,s) = Z_H + r Z_{~Y} + s Z_{~X} + r s Z_BAD .
  Proof: a forest of G uses e1 iff its H-part lies in ~X; uses both iff the H-part lies
  in ~X and ~Y and additionally creates no cycle through BOTH ghost edges, i.e. not cross.  []

  LEMMA 2 (Rayleigh form).  With P(r,s):=Z_G(r,s),
        (dP/dr)(dP/ds) - P (d^2P/dr ds)  |_{r=s=t}  =  Z_{~X} Z_{~Y} - Z_BAD Z  =:  N(H).
  Hence
        N(H) >= 0   <=>   (partial_e1 partial_e2) ln Z_G <= 0
                      <=>   Cov_{mu_G}(1[e1 in F], 1[e2 in F]) <= 0 ,
  i.e. the compensation inequality is EXACTLY the statement that the two occupancy
  indicators of the two ghost edges are negatively correlated for the arboreal gas,
  i.e. that the forest polynomial has the RAYLEIGH property in that pair.

CONJECTURE R1207 (strong form).  For every (multi)graph G, every pair of distinct edges
e,f and every positive weight vector, (d_e Z)(d_f Z) - Z (d_e d_f Z) >= 0.
If true this settles the compensation inequality outright (and much more:
GAP-43 (L)'s only living positive route, GAP-44/45/46 become moot).

TESTS
  A: Lemma 1, exact, all graphs n<=5 + random multigraphs.
  B: Lemma 2, exact (N equals the Rayleigh residual computed the other way).
  C: Conjecture R1207, uniform gauge, coefficient-wise in t, ALL simple graphs n<=5
     and ALL pairs -- counterexample hunt.
  D: Conjecture R1207, multivariate in independent edge weights (small graphs).
  E: Conjecture restricted to the ghost-pair structure of the compensation inequality,
     random multigraphs, terminals possibly coincident.
"""
import sys, itertools, random
from collections import defaultdict


# ---------------- exact poly helpers (coeff lists over Z) ----------------
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    A = list(a) + [0] * (n - len(a))
    B = list(b) + [0] * (n - len(b))
    return [x - y for x, y in zip(A, B)]


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


# ---------------- forest enumeration with "addable edge" bookkeeping ----------------
def forest_data(nv, edges):
    """Enumerate every forest (acyclic edge subset) of the multigraph (range(nv), edges).
       Return:
         Z  : list, Z[k] = #forests with k edges
         D1 : dict i -> list, #forests F with i addable, by |F|
         D2 : dict (i,j) -> list, #forests F with i,j both addable (i<j), by |F|
       'addable' = e not in F and the two ends of e lie in different components of F."""
    m = len(edges)
    e0 = [e[0] for e in edges]
    e1 = [e[1] for e in edges]
    Z = defaultdict(lambda: [0])
    cntZ = [0] * (m + 1)
    cnt1 = [[0] * (m + 1) for _ in range(m)]
    cnt2 = {}
    for i, j in itertools.combinations(range(m), 2):
        cnt2[(i, j)] = [0] * (m + 1)

    def find(p, v):
        while p[v] != v:
            p[v] = p[p[v]]
            v = p[v]
        return v

    def rec(i, part, size, chosen):
        # at node: forest = chosen so far, edges 0..i-1 decided
        if i == m:
            cntZ[size] += 1
            add = [k for k in range(m) if (k not in chosen) and find(part, e0[k]) != find(part, e1[k])]
            for k in add:
                cnt1[k][size] += 1
            for k, l in itertools.combinations(add, 2):
                cnt2[(k, l)][size] += 1
            return
        # skip edge i
        rec(i + 1, part, size, chosen)
        # take edge i if acyclic
        a = find(part, e0[i]); b = find(part, e1[i])
        if a != b:
            p2 = part[:]
            p2[a] = b
            chosen2 = chosen | {i}
            rec(i + 1, p2, size + 1, chosen2)

    rec(0, list(range(nv)), 0, frozenset())
    return trim(cntZ), [trim(c) for c in cnt1], {k: trim(v) for k, v in cnt2.items()}


def forest_data_fast(nv, edges):
    """Same but DFS over subsets with incremental addable computation (bitmask)."""
    m = len(edges)
    cntZ = [0] * (m + 1)
    cnt1 = [[0] * (m + 1) for _ in range(m)]
    cnt2 = {(i, j): [0] * (m + 1) for i, j in itertools.combinations(range(m), 2)}
    e0 = [e[0] for e in edges]; e1 = [e[1] for e in edges]

    def find(p, v):
        while p[v] != v:
            p[v] = p[p[v]]; v = p[v]
        return v

    def rec(i, part, size, mask):
        if i == m:
            cntZ[size] += 1
            # SINGLE addable:  e not in F, ends in different components of F   -> d_e Z
            add = [k for k in range(m)
                   if not (mask >> k) & 1 and find(part, e0[k]) != find(part, e1[k])]
            for k in add:
                cnt1[k][size] += 1
            # JOINTLY addable: F + {e,f} still acyclic (stronger than separately!) -> d_e d_f Z
            for k, l in itertools.combinations(add, 2):
                p2 = part[:]
                a = find(p2, e0[k]); b = find(p2, e1[k])
                p2[a] = b
                if find(p2, e0[l]) != find(p2, e1[l]):
                    cnt2[(k, l)][size] += 1
            return
        rec(i + 1, part, size, mask)
        x = find(part, e0[i]); y = find(part, e1[i])
        if x != y:
            p2 = part[:]; p2[x] = y
            rec(i + 1, p2, size + 1, mask | (1 << i))

    rec(0, list(range(nv)), 0, 0)
    return trim(cntZ), [trim(c) for c in cnt1], {k: trim(v) for k, v in cnt2.items()}


# ---------------- five-class decomposition of H ----------------
def five_class(nv, H, u, v, a, b):
    m = len(H)
    names = ["XY", "Xo", "Yo", "D1", "D2", "BAD", "Z", "notX", "notY", "notXnotY"]
    acc = {k: [0] * (m + 1) for k in names}
    e0 = [x[0] for x in H]; e1 = [x[1] for x in H]

    def find(p, x):
        while p[x] != x:
            p[x] = p[p[x]]; x = p[x]
        return x

    for mask in range(1 << m):
        part = list(range(nv)); sz = 0; ok = True
        for q in range(m):
            if (mask >> q) & 1:
                sz += 1
                x = find(part, e0[q]); y = find(part, e1[q])
                if x == y:
                    ok = False; break
                part[x] = y
        if not ok:
            continue
        X = find(part, u) == find(part, v)
        Y = find(part, a) == find(part, b)
        if X and Y:      k = "XY"
        elif X:          k = "Xo"
        elif Y:          k = "Yo"
        else:
            c1 = find(part, u) == find(part, a) and find(part, v) == find(part, b)
            c2 = find(part, u) == find(part, b) and find(part, v) == find(part, a)
            k = "D1" if c1 else ("D2" if c2 else "BAD")
        acc[k][sz] += 1
        acc["Z"][sz] += 1
        if not X: acc["notX"][sz] += 1
        if not Y: acc["notY"][sz] += 1
        if not X and not Y: acc["notXnotY"][sz] += 1
    return {k: trim(x) for k, x in acc.items()}


def ghost_class(nv, H, e1i, e2i):
    """graded pieces of Z_{H+e1+e2}: dict (kr,ks) -> poly in t (t = weight of H-edges,
       ghost edges carry weight 1 each so we record the H-part size)."""
    G = H + [e1i, e2i]
    m = len(G)
    out = {(0, 0): [0] * (m + 1), (1, 0): [0] * (m + 1), (0, 1): [0] * (m + 1), (1, 1): [0] * (m + 1)}
    e0 = [x[0] for x in G]; e1 = [x[1] for x in G]

    def find(p, x):
        while p[x] != x:
            p[x] = p[p[x]]; x = p[x]
        return x

    for mask in range(1 << m):
        part = list(range(nv)); sz = 0; ok = True
        for q in range(m):
            if (mask >> q) & 1:
                sz += 1
                x = find(part, e0[q]); y = find(part, e1[q])
                if x == y:
                    ok = False; break
                part[x] = y
        if not ok:
            continue
        kr = (mask >> (m - 2)) & 1
        ks = (mask >> (m - 1)) & 1
        out[(kr, ks)][sz - kr - ks] += 1
    return {k: trim(v) for k, v in out.items()}


# ---------------- graph generators ----------------
def all_simple(nv):
    pairs = list(itertools.combinations(range(nv), 2))
    for k in range(len(pairs) + 1):
        for es in itertools.combinations(pairs, k):
            yield list(es)


def rand_multi(nv, me, rng, loops_ok=False):
    es = []
    for _ in range(me):
        x = rng.randrange(nv); y = rng.randrange(nv)
        while y == x and not loops_ok:
            y = rng.randrange(nv)
        es.append((x, y))
    return es


# ---------------- Tests ----------------
def testA_lemma1(rng, n):
    bad = 0
    for _ in range(n):
        nv = rng.choice([4, 5, 6])
        me = rng.randint(2, 7)
        H = rand_multi(nv, me, rng)
        for (u, v, a, b) in [(x, y, z, w) for x in range(nv) for y in range(nv)
                             for z in range(nv) for w in range(nv)][:40]:
            if len({u, v, a, b}) < 4:
                continue
            F = five_class(nv, H, u, v, a, b)
            gh = ghost_class(nv, H, (u, v), (a, b))
            want = {(0, 0): F["Z"], (1, 0): F["notX"], (0, 1): F["notY"], (1, 1): F["BAD"]}
            # ghost_class keys: (kr,ks) with r=e1={u,v} -> forests using e1 need ~X
            # so (1,0) piece = Z_{~X} ; (0,1) = Z_{~Y} ; (1,1)=BAD
            for k in want:
                if gh.get(k, [0]) != want[k]:
                    bad += 1
                    print("A MISMATCH", nv, H, (u, v, a, b), k, gh.get(k), want[k]); break
    print(f"TEST A (Lemma 1, exact ghost-edge identity): {n} graphs, mismatches = {bad}")
    return bad == 0


def testB_lemma2(rng, n):
    """N computed from the five classes  ==  Rayleigh residual of Z_{aug} at (t,t)."""
    bad = 0
    for _ in range(n):
        nv = rng.choice([4, 5, 6])
        me = rng.randint(2, 7)
        H = rand_multi(nv, me, rng)
        for (u, v, a, b) in [(x, y, z, w) for x in range(nv) for y in range(nv)
                             for z in range(nv) for w in range(nv)][:40]:
            if len({u, v, a, b}) < 4:
                continue
            F = five_class(nv, H, u, v, a, b)
            N = trim(psub(pmul(F["notX"], F["notY"]), pmul(F["BAD"], F["Z"])))
            G = H + [(u, v), (a, b)]
            Zg, d1, d2 = forest_data_fast(nv, G)
            i, j = len(G) - 2, len(G) - 1
            R = trim(psub(pmul(d1[i], d1[j]), pmul(Zg, d2[(i, j)])))
            if N != R:
                bad += 1
                print("B MISMATCH", nv, H, (u, v, a, b), N, R)
                if bad > 3: return False
    print(f"TEST B (Lemma 2, N == Rayleigh residual): {n} graphs, mismatches = {bad}")
    return bad == 0


def testC_allpairs(nv_max=5, verbose=8):
    ncase = 0; negs = []
    for nv in range(2, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 2 or m > 9:
                continue
            Zg, d1, d2 = forest_data_fast(nv, G)
            for (i, j), Dp in d2.items():
                R = trim(psub(pmul(d1[i], d1[j]), pmul(Zg, Dp)))
                ncase += 1
                if min(R) < 0:
                    negs.append((nv, G, G[i], G[j], R))
                    if len(negs) >= verbose:
                        break
            if len(negs) >= verbose: break
        if len(negs) >= verbose: break
    print(f"TEST C (uniform-t, coefficientwise, all simple graphs n<={nv_max}, all pairs): "
          f"{ncase} pairs tested, {len(negs)} negative")
    for r in negs:
        print("   NEG graph", r[1], "pair", r[2], r[3], "residual", r[4])
    return len(negs) == 0


def testE_ghostpair(rng, ntrial=250):
    """Concentrate on the pairs that actually matter: e1,e2 disjoint ghost edges of a graph H
       (i.e. the compensation-inequality shape), coefficientwise in t, multigraphs."""
    ncase = 0; negs = 0; minh = None; arg = None
    for _ in range(ntrial):
        nv = rng.choice([4, 5, 6, 7])
        me = rng.randint(2, 9)
        H = rand_multi(nv, me, rng)
        quads = [(x, y, z, w) for x in range(nv) for y in range(nv)
                 for z in range(nv) for w in range(nv) if len({x, y, z, w}) == 4][:25]
        for (u, v, a, b) in quads:
            F = five_class(nv, H, u, v, a, b)
            N = trim(psub(pmul(F["notX"], F["notY"]), pmul(F["BAD"], F["Z"])))
            ncase += 1
            mn = min(N)
            if mn < 0:
                negs += 1
                print("E NEG", nv, H, (u, v, a, b), N)
                if negs > 4: return False
            if minh is None or mn < minh:
                minh, arg = mn, (nv, H, (u, v, a, b))
    print(f"TEST E (ghost-pair, multigraphs, coefficientwise in t): {ncase} cases, {negs} negative, "
          f"worst min-coeff = {minh} at {arg[1] if arg else None} {arg[2] if arg else None}")
    return negs == 0


if __name__ == "__main__":
    rng = random.Random(20260919)
    which = sys.argv[1:] or ["A", "B", "C", "E"]
    ok = True
    if "A" in which: ok &= testA_lemma1(rng, 120)
    if "B" in which: ok &= testB_lemma2(rng, 60)
    if "C" in which: ok &= testC_allpairs(5)
    if "E" in which: ok &= testE_ghostpair(rng, 60)
    print("RESULT:", "ALL PASS" if ok else "FAILURES")
