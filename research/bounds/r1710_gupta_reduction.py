"""R1710/R1711 verification: Gupta-type exact reduction of pairwise negative correlation
for the t-arboreal gas, and the closed-form single-cycle ratio.

All checks are EXACT (integer polynomials in t, evaluated at rational t with Fraction),
so no floating point decides any inequality.

Objects
-------
For a finite graph G (simple or multi) and t >= 0 let
    Z(t)      = sum_{F forest} t^{|F|}                      (t-arboreal gas partition function)
    PE[e]     = sum_{F forest, e in F} t^{|F|}
    PE2[e,f]  = sum_{F forest, e,f in F} t^{|F|}
    M1 = sum_F t^{|F|} m,  M2 = sum_F t^{|F|} m^2,  DD = sum_F t^{|F|} D,
    m = |F|,  D = sum_v deg_F(v)^2.

Identity R1710-A (polynomial identity in t, multiplied through by Z^2):
    Sum_{e perp f} [PE2[e,f] Z - PE[e] PE[f]]
      = (M2 Z - M1^2) - M1 Z + Sum_e PE[e]^2 - Sum_{e ~ f} [PE2[e,f] Z - PE[e] PE[f]]
    where 'perp' = disjoint ordered pairs, '~' = ordered pairs sharing exactly one vertex.

Identity R1710-B:   DD - 2 M1 = Sum_{e ~ f} PE2[e,f].

R1711: on C_l with l >= 3, for s = 1/t and S_j = (1+t)^j - t^j = h_{j-1}(1+t,t),
    p_e = t*S_{l-1}/S_l,   p_{ef} = t^2*S_{l-2}/S_l   (the t powers must NOT be dropped),
    p_ef / p_e^2 = S_{l-2}*S_l / S_{l-1}^2
                 = 1 - s^2 (1+s)^{l-2} / ((1+s)^{l-1} - 1)^2   <= 1,
    and 1 - ratio = 1/((l-1)^2 t^2) * (1 + O(1/t)).
"""

import itertools
import sys
from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------- graph utils
def edges_of(n, edge_list):
    return [tuple(e) for e in edge_list]


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        self.p[ra] = rb
        return True


def forest_polys(n, edges):
    """Return (Z, PE, PE2, M1, M2, DD) as integer-coefficient lists in t."""
    m = len(edges)
    Z = [0] * (m + 2)
    M1 = [0] * (m + 2)
    M2 = [0] * (m + 2)
    DD = [0] * (m + 2)
    PE = [[0] * (m + 2) for _ in range(m)]
    PE2 = {}
    for mask in range(1 << m):
        dsu = DSU(n)
        ok = True
        k = 0
        deg = [0] * n
        sel = []
        for i in range(m):
            if mask >> i & 1:
                a, b = edges[i]
                if not dsu.union(a, b):
                    ok = False
                    break
                deg[a] += 1
                deg[b] += 1
                k += 1
                sel.append(i)
        if not ok:
            continue
        Z[k] += 1
        M1[k] += k
        M2[k] += k * k
        D = sum(d * d for d in deg)
        DD[k] += D
        for i in sel:
            PE[i][k] += 1
        for i, j in itertools.combinations(sel, 2):
            key = (i, j)
            if key not in PE2:
                PE2[key] = [0] * (m + 2)
            PE2[key][k] += 1
    return Z, PE, PE2, M1, M2, DD


def _pp(a, b):
    """product of integer polynomials (lists)."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def _sub(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
    return out


def _add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
    return out


def check_identity(n, edges, tag=""):
    Z, PE, PE2, M1, M2, DD = forest_polys(n, edges)
    m = len(edges)
    zero = [0] * (m + 2)
    allpairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
    # E[D] identity
    rhs = [0] * (m + 2)
    for (i, j) in allpairs:
        poly = PE2.get((i, j), zero)
        a, b = edges[i]
        c, d = edges[j]
        if len({a, b, c, d}) <= 3:  # share at least one vertex (parallel included; PE2=0 there)
            rhs = _add(rhs, poly)
            rhs = _add(rhs, poly)  # ordered
    lhs = _sub(DD, [2 * x for x in M1])
    okB = lhs == rhs
    # main identity
    ZZ = _pp(Z, Z)
    LHS = [0] * len(ZZ)
    RHS = _sub(_pp(M2, Z), _pp(M1, M1))
    RHS = _sub(RHS, _pp(M1, Z))
    for i in range(m):
        RHS = _add(RHS, _pp(PE[i], PE[i]))
    for (i, j) in allpairs:
        poly = PE2.get((i, j), zero)
        a, b = edges[i]
        c, d = edges[j]
        term = _sub(_pp(poly, Z), _pp(PE[i], PE[j]))
        inter = len({a, b, c, d})
        if inter == 4:  # disjoint
            LHS = _add(LHS, term)
            LHS = _add(LHS, term)  # ordered
        elif inter <= 3:  # adjacent (share >=1 vertex; parallel edges have PE2=0)
            RHS = _sub(RHS, term)
            RHS = _sub(RHS, term)
    okA = LHS == RHS
    return okA, okB, (LHS, RHS)


def sign_at(poly, t):
    v = Fraction(0)
    tt = Fraction(1)
    for c in poly:
        v += c * tt
        tt *= t
    return v


# ---------------------------------------------------------------- families
def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if mask >> i & 1]


def cycle_graph(l, offset=0):
    return [((offset + i) % l, (offset + i + 1) % l) for i in range(l)]


def main():
    print("=" * 78)
    print("R1710-A/B identity gate: all labelled graphs with n <= 5, polynomial identity")
    tot = 0
    bad = []
    for n in range(2, 6):
        for edges in all_graphs(n):
            okA, okB, _ = check_identity(n, edges)
            tot += 1
            if not (okA and okB):
                bad.append((n, edges, okA, okB))
        print("  n=%d  cumulative graphs=%d  failures=%d" % (n, tot, len(bad)))
    print("  TOTAL %d graphs, failures = %d" % (tot, len(bad)))
    for b in bad[:5]:
        print("   FAIL", b)

    print("=" * 78)
    print("R1710 random multigraph gate (n=6,7,8, incl. doubled edges)")
    rng = np.random.default_rng(20261027)
    nfail = 0
    ntot = 0
    for n in (6, 7, 8):
        for _ in range(60):
            m = int(rng.integers(n - 1, min(2 * n, 11)))
            edges = [tuple(sorted(rng.choice(n, 2, replace=False))) for _ in range(m)]
            okA, okB, _ = check_identity(n, edges)
            ntot += 1
            if not (okA and okB):
                nfail += 1
                print("   FAIL n=%d edges=%s A=%s B=%s" % (n, edges, okA, okB))
    print("  %d random multigraphs, failures = %d" % (ntot, nfail))

    print("=" * 78)
    print("R1711 closed form on C_l:  ratio = p_dis/p_e^2 = 1 - s^2(1+s)^{l-2}/((1+s)^{l-1}-1)^2")
    print("     l   t        ratio(exact float)     1-1/((l-1)^2 t^2)     deficit*t^2*(l-1)^2")
    for l in range(4, 13):
        edges = cycle_graph(l)
        Z, PE, PE2, M1, M2, DD = forest_polys(l, edges)
        for t in (Fraction(1), Fraction(2), Fraction(10), Fraction(100)):
            s = 1 / t
            x = 1 + s
            pred = 1 - s * s * x ** (l - 2) / (x ** (l - 1) - 1) ** 2
            # exact
            Ze = sign_at(Z, t)
            pe = sign_at(PE[0], t) / Ze
            # a disjoint pair: (0,2) for l>=4
            key = (0, 2)
            p2 = sign_at(PE2[key], t) / Ze
            ratio = p2 / (pe * pe)
            d = float(1 - ratio) * float(t) ** 2 * (l - 1) ** 2
            print("   %2d  %6s   %.18f   %.18f   %.10f"
                  % (l, str(t), float(ratio), float(pred), d))
            assert ratio == pred, (l, t, ratio, pred)
    print("  closed form matches exact enumeration on C_4..C_12 for t = 1,2,10,100")

    print("=" * 78)
    print("R1711 limit: deficit * t^2 * (l-1)^2 -> 1  (t -> inf), i.e. ratio = 1 - 1/((l-1)^2 t^2)")
    for l in (4, 6, 10):
        for t in (10, 100, 1000, 10000):
            s = 1 / t
            x = 1 + s
            d = float(s * s * x ** (l - 2) / (x ** (l - 1) - 1) ** 2) * t * t * (l - 1) ** 2
            print("   l=%2d t=%6d  deficit*t^2*(l-1)^2 = %.12f" % (l, t, d))

    print("=" * 78)
    print("K_n large-t check (Stark: disjoint ratio = 1 - n^-2 + O(n^-3))")
    for n in range(4, 9):
        edges = list(itertools.combinations(range(n), 2))
        if len(edges) > 15:
            continue
        Z, PE, PE2, M1, M2, DD = forest_polys(n, edges)
        for t in (Fraction(10), Fraction(100)):
            Ze = sign_at(Z, t)
            pe = sign_at(PE[0], t) / Ze
            # find a disjoint pair
            key = None
            for (i, j) in PE2:
                a, b = edges[i]
                c, d = edges[j]
                if len({a, b, c, d}) == 4:
                    key = (i, j)
                    break
            if key is None:
                continue
            p2 = sign_at(PE2[key], t) / Ze
            print("   K_%d t=%s  ratio = %.12f   1-1/n^2 = %.12f"
                  % (n, str(t), float(p2 / (pe * pe)), 1 - 1.0 / n / n))

    print("=" * 78)
    print("ER sign gate:  Sigma_perp <= 0  on random ER graphs (exact integers)")
    for n in (8, 9, 10):
        for c in (2.0, 3.0, 4.0):
            p = c / n
            neg = 0
            vals = []
            for seed in range(6):
                r = np.random.default_rng(1000 * n + 100 * int(c) + seed)
                edges = [tuple(sorted(r.choice(n, 2, replace=False)))
                         for _ in range(int(r.binomial(n * (n - 1) // 2, p)))]
                edges = list(dict.fromkeys(edges))
                if len(edges) > 18:
                    continue
                okA, okB, (LHS, RHS) = check_identity(n, edges)
                if not (okA and okB):
                    print("   IDENTITY FAIL", n, c, seed)
                # evaluate at t=1 and t=2
                for t in (Fraction(1), Fraction(2)):
                    v = sign_at(LHS, t)
                    vals.append((t, v))
                    if v <= 0:
                        neg += 1
            if vals:
                tot_v = len(vals)
                print("   n=%2d c=%.0f  pairs=%d  <=0: %d/%d"
                      % (n, c, len(vals), neg, tot_v))

    print("=" * 78)
    print("cactus / tree gates:  trees give exact equality (no disjoint pairs),")
    print("cactus = product of blocks => Sigma_perp = sum over cycle blocks")
    for l in (3, 4, 5, 6):
        # two cycles sharing a vertex (figure-eight) -> still a cactus
        n = 2 * l - 1
        edges = cycle_graph(l, 0) + cycle_graph(l, l - 1)
        okA, okB, (LHS, RHS) = check_identity(n, edges)
        s1 = sign_at(LHS, Fraction(2))
        s2 = sign_at(LHS, Fraction(10))
        print("   figure-eight C_%d+C_%d (n=%d): identity=%s  Sigma_perp(t=2)=%s  (t=10)=%s"
              % (l, l, n, okA and okB, s1, s2))


if __name__ == "__main__":
    main()
