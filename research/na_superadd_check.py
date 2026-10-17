"""Exact-rational superadditivity check for (C1)-ii.

For graph G, terminals (u,v,a,b), added edge e={p,q} (weight w),
  Delta(w) = Z_negX(w)*Z_negY(w) - Z(w)*Z_BAD(w),   Delta(w)=D0 + w B + w^2 D1.
Superadditivity  <=>  B >= 0  <=>  Delta(G+e)|_{w=1} >= Delta(G) + Delta(G/e).
We enumerate all small (multi)graphs and all (terminals, added-edge) choices and
report the sign of B, plus (when B<0) whether the discriminant saves it.

Exact rational arithmetic in t (uniform edge weight of G). Added edge weight w=1
for the Delta(G+e) evaluation (any w; B is w-independent).
"""
from fractions import Fraction
from itertools import combinations


def forests(n, edges):
    """Yield (mask, part) for all forests; part = tuple of component reps."""
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            yield mask, tuple(find(i) for i in range(n))


def Zclass(n, edges, t, cls):
    """Sum of t^|F| over forests F of `edges` whose terminal-pattern == cls.
    cls in {'all','negX','negY','BAD','negXnegY'}; terminals global (U,V,A,B)."""
    tot = Fraction(0)
    for mask, part in forests(n, edges):
        k = bin(mask).count("1")
        if cls == "all":
            tot += t ** k
            continue
        x = part[U] == part[V]
        y = part[A] == part[B]
        if cls == "negX":
            good = not x
        elif cls == "negY":
            good = not y
        elif cls == "negXnegY":
            good = (not x) and (not y)
        elif cls == "BAD":
            cross = (part[U] == part[A] and part[V] == part[B]) or \
                    (part[U] == part[B] and part[V] == part[A])
            good = (not x) and (not y) and (not cross)
        else:
            raise ValueError(cls)
        if good:
            tot += t ** k
    return tot


def Delta(n, edges, t):
    return Zclass(n, edges, t, "negX") * Zclass(n, edges, t, "negY") - \
        Zclass(n, edges, t, "all") * Zclass(n, edges, t, "BAD")


def check_one(n, edges, t, u, v, a, b, e):
    """Return (B, D0, D1). Globals U,V,A,B set for Zclass."""
    global U, V, A, B
    U, V, A, B = u, v, a, b
    G = [tuple(x) for x in edges]
    Ge = G + [tuple(e)]
    p, q = e
    # contraction G/e : identify p,q -> p ; drop self-loops
    mp = {}
    nxt = 0
    for i in range(n):
        mp[i] = p if i == q else i
    Gc = []
    for (x, y) in G:
        X, Y = mp[x], mp[y]
        if X != Y:
            Gc.append((X, Y))
    D0 = Delta(n, G, t)
    D1 = Delta(n if q not in (v, b) else n, Gc, t)  # n may shrink; safe: use max
    # recompute D1 with correct vertex count (identify p,q)
    nodes = sorted(set(i for x in Gc for i in x)) if Gc else [0]
    # remap to 0..n'-1
    remap = {w: i for i, w in enumerate(sorted(set(range(n)) - {q}))}
    Gc2 = [(remap[mp[x]], remap[mp[y]]) for (x, y) in G]
    Gc2 = [(x, y) for (x, y) in Gc2 if x != y]
    n2 = len(remap)
    D1 = Delta(n2, Gc2, t)
    DGe = Delta(n, Ge, t)
    B = DGe - D0 - D1
    return B, D0, D1


def main():
    t = Fraction(1, 1)
    nmax = 5
    total = negB = disc_saved = 0
    examples = []
    # enumerate simple graphs on n vertices via edge subsets
    for n in range(3, nmax + 1):
        allpairs = list(combinations(range(n), 2))
        for mask in range(1 << len(allpairs)):
            E = [allpairs[i] for i in range(len(allpairs)) if (mask >> i) & 1]
            if len(E) < 1:
                continue
            Eset = set(E)
            nonedges = [e for e in allpairs if e not in Eset]
            if not nonedges:
                continue
            for quad in combinations(range(n), 4):
                for pairing in range(3):
                    if pairing == 0:
                        U, V, A, B = quad[0], quad[1], quad[2], quad[3]
                    elif pairing == 1:
                        U, V, A, B = quad[0], quad[2], quad[1], quad[3]
                    else:
                        U, V, A, B = quad[0], quad[3], quad[1], quad[2]
                    for e in nonedges:
                        Bv, D0, D1 = check_one(n, E, t, U, V, A, B, e)
                        total += 1
                        if Bv < 0:
                            negB += 1
                            if Bv * Bv <= 4 * D0 * D1:
                                disc_saved += 1
                            if len(examples) < 20:
                                examples.append((n, E, (U, V, A, B), e, Bv, D0, D1))
    print(f"total configs      : {total}")
    print(f"B<0                : {negB}")
    print(f"  discriminant saved: {disc_saved}")
    for ex in examples:
        print("  negB example:", ex)


if __name__ == "__main__":
    main()
