# -*- coding: utf-8 -*-
"""
R1341 -- Level-3 (adjacent-pair Kahn) : closed form when the shared vertex has degree 2.

Object.  N = (V,E,w), three marked vertices g (=shared vertex of the two ghost edges),
a, b.  Forest classes by the partition of {g,a,b} induced by the forest F:

    S    : g | a | b
    T_a  : {g,a} | b
    T_b  : {g,b} | a
    P    : g | {a,b}
    J    : {g,a,b}

    D_g(N) := (S+P+T_a)(S+P+T_b) - Z * S      (= Delta_{ga,gb}(N+ga+gb)/(w_ga w_gb))

Level-3  <=>  D_g >= 0  for every (N,g,a,b).

NEW (this round).  If N(g) = {a,b}  (g has degree 2, its two neighbours are exactly
the other marked vertices), then with  Nm := N - g  viewed as a two-terminal network
with terminals a,b:

    Zd := sum over forests F of Nm with a NOT~ b   of w(F)
    Zc := sum over forests F of Nm with a ~ b      of w(F)

    ** D_g(N) = Zc * (Zd + Zc) = Zc * Z(Nm) **     (manifestly >= 0, coefficientwise)

Modes
  sym    : symbolic proof check (sympy) on the generic degree-2 graph
  exh    : exhaustive over all N with n vertices and g of degree 2 (integer weights
           from a small set), exact Fraction arithmetic
  k4     : the K_4 counter-check (degree 3 -> formula does NOT apply)
Usage:  python research/r1341_level3_deg2.py sym
        python research/r1341_level3_deg2.py exh 6
"""
import sys
import itertools
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")


# ---------- generic forest machinery (exact, edge subsets; tiny n only) ----------

def forests(n, edges):
    """yield (frozenset of edge indices) for every acyclic edge subset."""
    m = len(edges)
    for mask in range(1 << m):
        # union-find
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                u, v, _ = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if ok:
            yield mask


def wprod(edges, mask, one=1):
    p = one
    for i in range(len(edges)):
        if mask >> i & 1:
            p = p * edges[i][2]
    return p


def comp_id(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def classes(n, edges, g, a, b):
    """Return (S,T_a,T_b,P,J,Z)."""
    S = Ta = Tb = P = J = 0
    for mask in forests(n, edges):
        w = wprod(edges, mask)
        par = list(range(n))
        for i in range(len(edges)):
            if mask >> i & 1:
                u, v, _ = edges[i]
                ru, rv = comp_id(par, u), comp_id(par, v)
                if ru != rv:
                    par[ru] = rv
        cg, ca, cb = comp_id(par, g), comp_id(par, a), comp_id(par, b)
        gab = (cg == ca)
        gbb = (cg == cb)
        abb = (ca == cb)
        if gab and gbb:
            J += w
        elif gab:
            Ta += w
        elif gbb:
            Tb += w
        elif abb:
            P += w
        else:
            S += w
    Z = S + Ta + Tb + P + J
    return S, Ta, Tb, P, J, Z


def Dval(n, edges, g, a, b):
    S, Ta, Tb, P, J, Z = classes(n, edges, g, a, b)
    return (S + P + Ta) * (S + P + Tb) - Z * S


# ---------- mode: sym ----------

def mode_sym():
    import sympy as sp
    # generic degree-2 configuration:
    #   Nm = N - g  is an ARBITRARY graph on vertices {a,b, 2..k}; we test several.
    out = []
    # --- (i) Nm = single edge a-b (weight al)  -> triangle, R1339(b) Delta closed form
    al, be, ga = sp.symbols("al be ga", positive=True)
    edges = [(0, 1, al), (1, 2, be), (0, 2, ga)]   # 0=a,1=b,2=g
    D = sp.expand(Dval(3, edges, 2, 0, 1))
    out.append(("Nm=edge(a-b) [triangle]", sp.simplify(D - al * (1 + al))))
    # --- (ii) Nm = path a - x - b (weights p,q)  -> 4-cycle
    p, q, be2, ga2 = sp.symbols("p q be2 ga2", positive=True)
    edges = [(0, 2, p), (2, 1, q), (1, 3, be2), (0, 3, ga2)]  # 0=a,1=b,2=x,3=g
    D = sp.expand(Dval(4, edges, 3, 0, 1))
    pred = sp.expand(p * q * (1 + p) * (1 + q))
    out.append(("Nm=path(a-x-b) [4-cycle]", sp.simplify(D - pred)))
    # --- (iii) Nm = triangle a,b,x (weights al,be3,ga3) -> K_4  (deg(g)=3! formula must FAIL)
    al3, be3, ga3, d1, d2, d3 = sp.symbols("al3 be3 ga3 d1 d2 d3", positive=True)
    edges = [(0, 1, al3), (1, 2, be3), (0, 2, ga3), (0, 3, d1), (1, 3, d2), (2, 3, d3)]
    D = sp.expand(Dval(4, edges, 3, 0, 1))
    # Nm = triangle(a,b,x): forests with a~b = {ab},{ab,bx},{ab,ax},{ax,bx}
    Zc = al3 * (1 + be3 + ga3) + be3 * ga3
    Zd = 1 + be3 + ga3
    pred = sp.expand(Zc * (Zc + Zd))
    out.append(("K_4 (deg g = 3) [control, expect NONZERO]", sp.factor(sp.simplify(D - pred))))
    # --- (iv) Nm = two disjoint edges a-b and x-y  (isolated part)
    al4, xy, be4, ga4 = sp.symbols("al4 xy be4 ga4", positive=True)
    edges = [(0, 1, al4), (2, 3, xy), (1, 4, be4), (0, 4, ga4)]  # 0=a,1=b,2,3=x,y,4=g
    D = sp.expand(Dval(5, edges, 4, 0, 1))
    Zc2 = al4 * (1 + xy)
    Zd2 = (1 + xy)
    pred = sp.expand(Zc2 * (Zc2 + Zd2))
    out.append(("Nm=edge(a-b)+edge(x-y)", sp.simplify(D - pred)))
    # --- (v) Nm = star: centre c joined to a and b (a-b not adjacent)  [Y config]
    ca5, cb5, be5, ga5 = sp.symbols("ca5 cb5 be5 ga5", positive=True)
    edges = [(0, 2, ca5), (1, 2, cb5), (1, 3, be5), (0, 3, ga5)]  # 0=a,1=b,2=c,3=g
    D = sp.expand(Dval(4, edges, 3, 0, 1))
    Zc3 = ca5 * cb5
    Zd3 = 1 + ca5 + cb5
    pred = sp.expand(Zc3 * (Zc3 + Zd3))
    out.append(("Nm=star a-c-b", sp.simplify(D - pred)))
    # --- (vi) g of degree 1 (only a):  neighbours {a}  subset of {a,b}
    al6, ga6 = sp.symbols("al6 ga6", positive=True)
    edges = [(0, 1, al6), (0, 2, ga6)]  # 0=a,1=b,2=g
    D = sp.expand(Dval(3, edges, 2, 0, 1))
    Zc4 = al6
    Zd4 = 1
    pred = sp.expand(Zc4 * (Zc4 + Zd4))
    out.append(("deg(g)=1, N(2)={a}", sp.simplify(D - pred)))
    for name, res in out:
        print(f"{name:45s} residual = {res}")
    return out


# ---------- mode: exh ----------

def mode_exh(nmax=6):
    """Exhaustive: all simple graphs on n<=nmax with a marked triple (g,a,b),
    g of degree exactly 2 with N(g)={a,b}; integer weights from {1,2,3};
    check D == Zc*(Zd+Zc) exactly (Fraction)."""
    tot = 0
    bad = 0
    for n in range(3, nmax + 1):
        g, a, b = 2, 0, 1
        others = [v for v in range(n) if v not in (g, a, b)]
        # possible edges: g-a, g-b are FIXED (degree 2, neighbours exactly a,b)
        free = [(u, v) for u, v in itertools.combinations(range(n), 2)
                if not (u == g or v == g)]
        for mask in range(1 << len(free)):
            edges = [(g, a, Fraction(1)), (g, b, Fraction(1))]
            for i in range(len(free)):
                if mask >> i & 1:
                    u, v = free[i]
                    edges.append((u, v, Fraction(2)))
            # Nm = N - g
            Nm_edges = [(u, v, w) for (u, v, w) in edges if u != g and v != g]
            # Zc, Zd on Nm with terminals a,b  (vertex labels unchanged, g absent)
            Zc = Zd = Fraction(0)
            for m2 in forests(n, Nm_edges):
                w = wprod(Nm_edges, m2)
                par = list(range(n))
                for i in range(len(Nm_edges)):
                    if m2 >> i & 1:
                        u, v, _ = Nm_edges[i]
                        ru, rv = comp_id(par, u), comp_id(par, v)
                        if ru != rv:
                            par[ru] = rv
                if comp_id(par, a) == comp_id(par, b):
                    Zc += w
                else:
                    Zd += w
            D = Dval(n, edges, g, a, b)
            pred = Zc * (Zc + Zd)
            tot += 1
            if D != pred:
                bad += 1
                if bad <= 3:
                    print("MISMATCH", n, edges, D, pred)
    print(f"exh: n<= {nmax}: {tot} graphs checked, {bad} mismatches")
    return tot, bad


def mode_exh_w(nmax=6, wset=(1, 2, 3)):
    """Same, but the two g-incident edges also get weights from wset."""
    tot = bad = 0
    for n in range(3, nmax + 1):
        g, a, b = 2, 0, 1
        free = [(u, v) for u, v in itertools.combinations(range(n), 2)
                if not (u == g or v == g)]
        for wga in wset:
            for wgb in wset:
                for mask in range(1 << len(free)):
                    edges = [(g, a, Fraction(wga)), (g, b, Fraction(wgb))]
                    for i in range(len(free)):
                        if mask >> i & 1:
                            u, v = free[i]
                            edges.append((u, v, Fraction(2)))
                    Nm_edges = [(u, v, w) for (u, v, w) in edges if u != g and v != g]
                    Zc = Zd = Fraction(0)
                    for m2 in forests(n, Nm_edges):
                        w = wprod(Nm_edges, m2)
                        par = list(range(n))
                        for i in range(len(Nm_edges)):
                            if m2 >> i & 1:
                                u, v, _ = Nm_edges[i]
                                ru, rv = comp_id(par, u), comp_id(par, v)
                                if ru != rv:
                                    par[ru] = rv
                        if comp_id(par, a) == comp_id(par, b):
                            Zc += w
                        else:
                            Zd += w
                    D = Dval(n, edges, g, a, b)
                    tot += 1
                    if D != Zc * (Zc + Zd):
                        bad += 1
                        if bad <= 3:
                            print("MISMATCH", n, edges, D, Zc * (Zc + Zd))
    print(f"exh_w: n<= {nmax}: {tot} checked, {bad} mismatches")
    return tot, bad


def mode_k4():
    """control: K_4, deg(g)=3 -> closed form must fail; report D and the prediction."""
    n = 4
    g, a, b, x = 3, 0, 1, 2
    edges = [(a, b, Fraction(1)), (a, x, Fraction(1)), (b, x, Fraction(1)),
             (g, a, Fraction(1)), (g, b, Fraction(1)), (g, x, Fraction(1))]
    D = Dval(n, edges, g, a, b)
    Nm = [(u, v, w) for (u, v, w) in edges if u != g and v != g]
    Zc = Zd = Fraction(0)
    for m2 in forests(n, Nm):
        w = wprod(Nm, m2)
        par = list(range(n))
        for i in range(len(Nm)):
            if m2 >> i & 1:
                u, v, _ = Nm[i]
                ru, rv = comp_id(par, u), comp_id(par, v)
                if ru != rv:
                    par[ru] = rv
        if comp_id(par, a) == comp_id(par, b):
            Zc += w
        else:
            Zd += w
    print(f"K_4 (unit): D = {D},  Zc={Zc} Zd={Zd},  Zc*(Zc+Zd) = {Zc*(Zc+Zd)}")
    return D, Zc * (Zc + Zd)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "sym"
    if mode == "sym":
        mode_sym()
    elif mode == "exh":
        mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    elif mode == "exh_w":
        mode_exh_w(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
    elif mode == "k4":
        mode_k4()
    elif mode == "all":
        mode_sym()
        mode_k4()
        mode_exh(6)
        mode_exh_w(5)
    else:
        print("unknown mode", mode)
