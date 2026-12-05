"""R2270: is the three-terminal MTP form Delta_3 = Z_uv Z_vw + (Z-Z_5) Z_uw - Z_5 Z_1
a variance functional (Gupta transfer trial)?  Exact sympy, full forest enumeration."""
import sympy as sp
t = sp.symbols('t', positive=True)


def forest_poly(n, edges, cond=None):
    tot = 0
    for mask in range(1 << len(edges)):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        ok = True; k = 0
        for i, (a, b) in enumerate(edges):
            if mask >> i & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                par[ra] = rb; k += 1
        if not ok:
            continue
        if cond is not None and not cond(find):
            continue
        tot += t ** k
    return sp.expand(tot)


def report(name, n, edges, u, v, w):
    Z = forest_poly(n, edges)
    Z1 = forest_poly(n, edges, lambda f: f(u) != f(v) and f(u) != f(w) and f(v) != f(w))
    Zuv = forest_poly(n, edges, lambda f: f(u) == f(v) and f(u) != f(w))
    Zuw = forest_poly(n, edges, lambda f: f(u) == f(w) and f(u) != f(v))
    Zvw = forest_poly(n, edges, lambda f: f(v) == f(w) and f(u) != f(v))
    Z5 = forest_poly(n, edges, lambda f: f(u) == f(v) == f(w))
    D3 = sp.expand(Zuv * Zvw + (Z - Z5) * Zuw - Z5 * Z1)
    E1 = sp.simplify(t * sp.diff(Z, t) / Z)
    E2 = sp.simplify(t * sp.diff(t * sp.diff(Z, t), t) / Z)
    Var = sp.simplify(E2 - E1 ** 2)
    print(f"{name}")
    print(f"  Z        = {Z}")
    print(f"  Delta_3  = {sp.factor(D3)}")
    print(f"  Var(|F|) = {sp.factor(Var)}")
    print(f"  equal?   = {sp.simplify(D3 - Var) == 0}")
    return D3, Var


if __name__ == "__main__":
    for args in [
        ("P4 (1-2-3-4), u=1,v=2,w=4", 4, [(0, 1), (1, 2), (2, 3)], 0, 1, 3),
        ("C4, u=0,v=1,w=2", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], 0, 1, 2),
        ("K_{1,3}, u,v,w = leaves", 4, [(0, 1), (0, 2), (0, 3)], 1, 2, 3),
        ("triangle+bridge", 4, [(0, 1), (1, 2), (2, 0), (2, 3)], 0, 1, 3),
    ]:
        report(*args)
