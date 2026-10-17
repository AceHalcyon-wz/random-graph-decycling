"""
R1265. ONE-EDGE POSITIVITY for SERIES-PARALLEL two-terminal networks.

For a two-terminal network N with terminals a,b and a distinguished edge e put
    Z^s(N,e) = total weight of forests F of N with [e in F] = s   (all edge weights
               except that of e; e itself is not weighted),
    B^s(N,e) = the same, restricted to forests in which a and b are connected,
    X(N,e)   = Z^1 B^0 - Z^0 B^1      ( = A^1 B^0 - A^0 B^1 of R1262 ).
"X <= 0" is equivalent to  P(a ~ b | e in F) >= P(a ~ b | e not in F),
i.e. "e in F" is POSITIVELY correlated with "a ~ b" (R1263).

THEOREM (proved here, exact gates).
Let N1 have terminals a,c and N2 terminals c,b (series) or a,b (parallel), with
e in E(N1).  Then
    SERIES   N = N1 * N2 :  X(N,e) = Z(N2) * B(N2)          * X(N1,e),
    PARALLEL N = N1 || N2:  X(N,e) = ( Z(N2) - B(N2) )^2    * X(N1,e),
where Z(M)=total forest weight of M, B(M)=weight of forests of M connecting the
terminals of M.  Both multipliers are >= 0 (Z >= B >= 0, and Z - B >= 1 > 0 since
the empty forest never connects the two terminals).  The BASE CASE is the single
edge a-b: X = -1 < 0.  Induction on the SP decomposition tree gives:

    X(N,e) < 0  for EVERY edge e of EVERY two-terminal series-parallel network.

This script (i) verifies the two recursions exactly on random SP trees by
assembling the actual graph and brute-forcing the forest measure (non-circular),
and (ii) checks X < 0 exhaustively over all SP decomposition trees with m <= 6
leaves (all edges), plus an end-to-end gate for the R1262 corollary.  ASCII (D-79).
"""
import sys
from fractions import Fraction
import random
sys.path.insert(0, '.')
from research.r1254b_series_identity import delta_num


# ---------- composition trees -> actual two-terminal networks ----------

def build(t):
    """t = ('E', w) leaf | ('S', L, R) | ('P', L, R).  -> (n, edges, wlist, (a,b))."""
    if t[0] == 'E':
        return 2, [(0, 1)], [t[1]], (0, 1)
    op, L, R = t
    n1, e1, w1, (a1, b1) = build(L)
    n2, e2, w2, (a2, b2) = build(R)
    if op == 'S':
        # identify a2 with b1 (= the shared vertex c); all other R vertices are new
        mp = {a2: b1}
        nxt = n1
        for v in range(n2):
            if v not in mp:
                mp[v] = nxt
                nxt += 1
        e2s = [(mp[x], mp[y]) for (x, y) in e2]
        return nxt, e1 + e2s, w1 + w2, (a1, mp[b2])
    else:
        mp = {a2: a1, b2: b1}
        nxt = n1
        for v in range(n2):
            if v not in mp:
                mp[v] = nxt
                nxt += 1
        e2s = [(mp[x], mp[y]) for (x, y) in e2]
        return nxt, e1 + e2s, w1 + w2, (a1, b1)


def zb(n, edges, wlist, a, b, ie):
    """(Z^0,Z^1,B^0,B^1).  ie = index of the distinguished edge e (weight excluded),
    or -1 when there is no distinguished edge."""
    m = len(edges)
    Z = [Fraction(0), Fraction(0)]
    B = [Fraction(0), Fraction(0)]
    for mask in range(1 << m):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        ok = True
        w = Fraction(1)
        s = 0
        for i in range(m):
            if (mask >> i) & 1:
                p, q = edges[i]
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                parent[rq] = rp
                if i == ie:
                    s = 1
                else:
                    w *= wlist[i]
        if not ok:
            continue
        Z[s] += w
        if find(a) == find(b):
            B[s] += w
    return Z[0], Z[1], B[0], B[1]


def X_of_graph(n, edges, wlist, a, b, ie):
    z0, z1, b0, b1 = zb(n, edges, wlist, a, b, ie)
    return z1 * b0 - z0 * b1


# ---------- random SP trees ----------

def rand_tree(rng, m, wk):
    if m == 1:
        return ('E', wk())
    k = rng.randrange(1, m)
    return (rng.choice('SP'), rand_tree(rng, k, wk), rand_tree(rng, m - k, wk))


def main():
    rng = random.Random(20261023)

    def wk():
        return Fraction(rng.randint(1, 9), rng.randint(1, 6))

    # ---------- gate: the two recursions, exact, on random SP trees ----------
    print("== recursion gates (assembled graph vs closed form) ==", flush=True)
    good = tot = 0
    srs = prs = 0
    for _ in range(400):
        m = rng.randint(2, 10)
        op = rng.choice('SP')
        k = rng.randrange(1, m)
        L = rand_tree(rng, k, wk)
        R = rand_tree(rng, m - k, wk)
        n1, e1, w1, (a1, b1) = build(L)
        n2, e2, w2, (a2, b2) = build(R)
        ie = rng.randrange(len(e1))
        xL = X_of_graph(n1, e1, w1, a1, b1, ie)
        zR = zb(n2, e2, w2, a2, b2, -1)
        Z_R = zR[0] + zR[1]
        B_R = zR[2] + zR[3]
        t = (op, L, R)
        n, edges, wlist, (A, B) = build(t)
        xW = X_of_graph(n, edges, wlist, A, B, ie)
        if op == 'S':
            pred = Z_R * B_R * xL
            srs += 1
        else:
            pred = (Z_R - B_R) ** 2 * xL
            prs += 1
        tot += 1
        if xW == pred:
            good += 1
        else:
            print("  MISMATCH op=%s m=%d ie=%d  got=%s pred=%s"
                  % (op, m, ie, xW, pred), flush=True)
    print("  recursion identity: %d/%d exact (series=%d parallel=%d)"
          % (good, tot, srs, prs), flush=True)

    # ---------- exhaustive: X < 0 for all SP trees with m <= 6 leaves ----------
    print("== exhaustive SP: X < 0 over all decomposition trees, m <= 6 ==",
          flush=True)
    counter = [0]

    def all_trees(m):
        if m == 1:
            yield ('E', None)
            return
        for k in range(1, m):
            for L in all_trees(k):
                for R in all_trees(m - k):
                    yield ('S', L, R)
                    yield ('P', L, R)

    def fill(t):
        """assign deterministic positive weights to the leaves (left to right)."""
        if t[0] == 'E':
            counter[0] += 1
            return ('E', Fraction(1 + (counter[0] * 7) % 5, 1 + (counter[0] * 3) % 4))
        return (t[0], fill(t[1]), fill(t[2]))

    ntree = nedge = nneg = nzero = 0
    for m in range(1, 7):
        for t in all_trees(m):
            counter[0] = 0
            tt = fill(t)
            n, edges, wlist, (a, b) = build(tt)
            ntree += 1
            for ie in range(len(edges)):
                x = X_of_graph(n, edges, wlist, a, b, ie)
                nedge += 1
                if x < 0:
                    nneg += 1
                elif x == 0:
                    nzero += 1
                else:
                    print("  COUNTEREXAMPLE X>0: m=%d edges=%s ie=%d X=%s"
                          % (m, edges, ie, x), flush=True)
    print("  trees=%d, (tree,edge) cases=%d, X<0: %d, X=0: %d, X>0: %d"
          % (ntree, nedge, nneg, nzero, nedge - nneg - nzero), flush=True)

    # ---------- end-to-end corollary gate: G = N1 || N2 (both SP), e in N1, f in N2 ---
    print("== corollary gate: Delta_G(e,f) = X(N1,e)*X(N2,f) > 0 ==", flush=True)
    cgood = ctot = 0
    for _ in range(60):
        s1 = rng.randint(1, 4)
        s2 = rng.randint(1, 4)
        N1 = rand_tree(rng, s1, wk)
        N2 = rand_tree(rng, s2, wk)
        n1, E1, W1, (a1, b1) = build(N1)
        n2, E2, W2, (a2, b2) = build(N2)
        # parallel-join N1 and N2 at their terminals: reuse build
        G = ('P', N1, N2)
        n, edges, wlist, (A, B) = build(G)
        if len(edges) > 11:
            continue
        ie1 = rng.randrange(len(E1))
        ie2 = rng.randrange(len(E2))
        eG = ie1
        fG = len(E1) + ie2
        if eG == fG:
            continue
        lhs = delta_num(n, edges, wlist, eG, fG)
        x1 = X_of_graph(n1, E1, W1, a1, b1, ie1)
        x2 = X_of_graph(n2, E2, W2, a2, b2, ie2)
        ok = (lhs == x1 * x2 and lhs > 0 and x1 < 0 and x2 < 0)
        ctot += 1
        cgood += 1 if ok else 0
        if not ok:
            print("  FAIL  Delta=%s  X1*X2=%s  X1=%s X2=%s"
                  % (lhs, x1 * x2, x1, x2), flush=True)
    print("  corollary cases: %d/%d  (Delta>0 from product of two negatives)"
          % (cgood, ctot), flush=True)


if __name__ == "__main__":
    main()
