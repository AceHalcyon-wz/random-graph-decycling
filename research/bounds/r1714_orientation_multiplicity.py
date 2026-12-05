"""R1714 verification: the multiplicity of out-degree-<=1 orientations of a pseudoforest.

THEOREM (R1714). Let G be a finite simple graph and A subset of V(G) with G[A] a pseudoforest
(every component has at most one cycle). Let

    m(A) := #{ orientations of G[A] with out-degree <= 1 }

(direction of EVERY edge of G[A] is chosen; the constraint is that no vertex is the tail of
more than one edge -- equivalently, an orientation whose tail map E(G[A]) -> A is injective).
Writing the components of G[A] as C and u(A) for the number of unicyclic components,

    m(A) = ( prod_{C tree component} |C| ) * 2^{u(A)}.

Consequence (the no-go).  With tau ranging over assignments of a direction to every edge of G
(three states per edge: absent / -> / <-, and "absent" allowed only in the sense below),

    sum_{tau} lambda^{|V(tau)|}  [tau uses no edge twice, outdeg(tau) <= 1]

      = sum_{A pseudoforest} lambda^{|A|} * prod_{tree C} |C| * 2^{u(A)}
      != sum_{A pseudoforest} lambda^{|A|},

so the naive 3-state edge model does NOT compute the induced-pseudoforest count: it carries a
component-level weight.  (Here tau is a partial orientation; V(tau) is its set of endpoints and
A is the underlying vertex set with all G[A] edges oriented.)

Proof.  An orientation with out-degree <= 1 assigns to every edge e = {x,y} one of its two
endpoints as tail, and no vertex is used twice.  Tree component with v vertices, v-1 edges:
we must choose v-1 distinct tails out of v vertices, i.e. omit exactly one vertex r; then every
edge points away from r along the unique path to r... more precisely each edge's tail is its
endpoint farther from r, which is forced.  So exactly one orientation per root r: v of them.
Unicyclic component with v vertices, v edges: the tail map is a bijection E -> V; on the cycle
this forces one of the two cyclic orientations and every attached tree then points towards the
cycle.  So exactly 2.  Components are independent.

Gate: exhaustive over all simple graphs with n <= 6 and all vertex subsets A, exact integers;
plus random simple graphs at n = 7, 8.
"""

import itertools

import numpy as np


def components_of(vs, edges):
    """Connected components of the subgraph induced by vertex list `vs`."""
    vs = sorted(vs)
    if not vs:
        return []
    idx = {v: i for i, v in enumerate(vs)}
    p = list(range(len(vs)))

    def find(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for a, b in edges:
        if a in idx and b in idx:
            ra, rb = find(idx[a]), find(idx[b])
            if ra != rb:
                p[ra] = rb
    comp = {}
    for i, v in enumerate(vs):
        comp.setdefault(find(i), []).append(v)
    return list(comp.values())


def is_pseudoforest(vs, edges):
    sub = [(a, b) for (a, b) in edges if a in set(vs) and b in set(vs)]
    for C in components_of(vs, sub):
        s = set(C)
        e = sum(1 for a, b in sub if a in s and b in s)
        if e > len(C):
            return False
    return True


def m_bruteforce(vs, edges):
    """Orient every induced edge, tail-map injective; count the orientations."""
    vs = sorted(vs)
    S = set(vs)
    sub = [(a, b) for (a, b) in edges if a in S and b in S]
    if not sub:
        return 1
    cnt = 0
    for choice in range(1 << len(sub)):
        tails = []
        ok = True
        for i, (a, b) in enumerate(sub):
            tails.append(a if (choice >> i) & 1 else b)
        if len(set(tails)) == len(tails):
            cnt += 1
    return cnt


def formula(vs, edges):
    vs = sorted(vs)
    S = set(vs)
    sub = [(a, b) for (a, b) in edges if a in S and b in S]
    prod = 1
    for C in components_of(vs, sub):
        s = set(C)
        e = sum(1 for a, b in sub if a in s and b in s)
        v = len(C)
        if e == v - 1:
            prod *= v
        elif e == v:
            prod *= 2
        else:
            return None
    return prod


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if mask >> i & 1]


def check_graph(n, edges):
    bad = []
    nA = 0
    for r in range(n + 1):
        for A in itertools.combinations(range(n), r):
            if not is_pseudoforest(A, edges):
                continue
            nA += 1
            m = m_bruteforce(A, edges)
            f = formula(A, edges)
            if m != f:
                bad.append((A, m, f))
    return bad, nA


def main():
    print("=" * 74)
    print("R1714 gate: m(A) = prod_{tree C}|C| * 2^{u(A)}   (all simple graphs n<=6, all A)")
    tot_g = tot_A = 0
    for n in range(1, 7):
        bad_all = 0
        A_all = 0
        for edges in all_graphs(n):
            bad, nA = check_graph(n, edges)
            tot_g += 1
            tot_A += nA
            A_all += nA
            if bad:
                bad_all += 1
                if bad_all <= 3:
                    print("   FAIL n=%d edges=%s  first=%s" % (n, edges, bad[:2]))
        print("  n=%d  graphs=%d  pseudoforest A checked=%d  graphs with a failure=%d"
              % (n, 2 ** (n * (n - 1) // 2), A_all, bad_all))
    print("  TOTAL graphs=%d  (A,graph) pairs=%d" % (tot_g, tot_A))

    print("=" * 74)
    print("random simple graphs n=7,8")
    rng = np.random.default_rng(20261027)
    nbad = 0
    nchk = 0
    for n in (7, 8):
        for _ in range(40):
            m = int(rng.integers(n, 2 * n))
            edges = [tuple(sorted(rng.choice(n, 2, replace=False).tolist())) for _ in range(m)]
            edges = list(dict.fromkeys(edges))
            bad, nA = check_graph(n, edges)
            nchk += nA
            if bad:
                nbad += 1
                print("   FAIL n=%d %s" % (n, bad[:2]))
    print("  (A,graph) pairs=%d  graphs with a failure=%d" % (nchk, nbad))

    print("=" * 74)
    print("Illustration")
    for v in (2, 3, 4, 5):
        edges = [(i, i + 1) for i in range(v - 1)]
        print("   path P_%d (v=%d): m=%d formula=%d  (expect v)"
              % (v, v, m_bruteforce(range(v), edges), formula(range(v), edges)))
    for l in (3, 4, 5):
        edges = [(i % l, (i + 1) % l) for i in range(l)]
        print("   cycle C_%d: m=%d formula=%d  (expect 2)"
              % (l, m_bruteforce(range(l), edges), formula(range(l), edges)))
    edges = [(0, 1), (1, 2), (2, 3), (3, 1)]
    print("   triangle + pendant (v=4): m=%d formula=%d  (expect 4*2=8)"
          % (m_bruteforce(range(4), edges), formula(range(4), edges)))
    # two disjoint triangles: v=6, u=2 -> 2^2=4
    edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)]
    print("   two disjoint triangles (v=6): m=%d formula=%d  (expect 4)"
          % (m_bruteforce(range(6), edges), formula(range(6), edges)))
    # 4-cycle with a pendant vertex 4 attached to 0: v=5, e=5 -> unicyclic, expect 2
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)]
    print("   4-cycle + pendant (v=5): m=%d formula=%d  (expect 2)"
          % (m_bruteforce(range(5), edges), formula(range(5), edges)))

    print("=" * 74)
    print("no-go illustration: Z_check vs Ztilde on K_3 at lambda=1")
    # K_3: pseudoforest A's: all 8 vertex subsets
    edges = [(0, 1), (1, 2), (2, 0)]
    n = 3
    Z = 0
    Zt = 0
    for r in range(n + 1):
        for A in itertools.combinations(range(n), r):
            # K_3[A] is a pseudoforest except A = {0,1,2} (triangle) -> actually triangle IS unicyclic = pseudoforest
            Z += 1
            Zt += formula(A, edges)
    print("   Z(1) = sum_A 1 = %d ;  Ztilde(1) = sum_A prod|C|2^u = %d" % (Z, Zt))
    print("   (all 8 subsets of K_3 induce a pseudoforest: triangle is unicyclic)")


if __name__ == "__main__":
    main()
