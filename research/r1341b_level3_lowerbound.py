# -*- coding: utf-8 -*-
"""
R1341-B -- Level-3 lower bound conjecture.

    D_g(N)  >=  Zc(N-g) * Z(N-g)          (coefficientwise?  valuewise?)

with N-g the graph obtained by deleting the shared marked vertex g, and
    Zc(N-g) = sum over forests F of N-g with a~b of w(F).

Equality is PROVED (R1341, this session) when N(g) subset of {a,b}.
Modes
  poly [nmax] [mmax] : coefficientwise test (exact integer polynomial arithmetic)
  val  [nmax] [trials] : valuewise test with random positive weights
Usage: python research/r1341b_level3_lowerbound.py poly 6 8
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")


def forests(n, edges):
    m = len(edges)
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        for i in range(m):
            if mask >> i & 1:
                u, v = edges[i]
                ru, rv = u, v
                while par[ru] != ru:
                    ru = par[ru]
                while par[rv] != rv:
                    rv = par[rv]
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if ok:
            yield mask


def monom(m, mask, k=1):
    """exponent vector of prod_{i in mask} w_i^k"""
    e = [0] * m
    for i in range(m):
        if mask >> i & 1:
            e[i] += k
    return tuple(e)


def pmul(a, b):
    return tuple(x + y for x, y in zip(a, b))


def padd(P, e, c=1):
    P[e] = P.get(e, 0) + c


def comps(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for i in range(len(edges)):
        if mask >> i & 1:
            u, v = edges[i]
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    return find


def build(n, edges, g, a, b):
    """Return polynomial dicts for S,Ta,Tb,P,J,Z (in edge-weight variables)."""
    m = len(edges)
    out = [dict() for _ in range(6)]  # S,Ta,Tb,P,J,Z
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        e = monom(m, mask)
        cg, ca, cb = find(g), find(a), find(b)
        gab, gbb, abb = cg == ca, cg == cb, ca == cb
        # out = [S, Ta, Tb, P, J, Z]
        if gab and gbb:
            idx = 4          # J
        elif gab:
            idx = 1          # Ta : {g,a}|b
        elif gbb:
            idx = 2          # Tb : {g,b}|a
        elif abb:
            idx = 3          # P  : g|{a,b}
        else:
            idx = 0          # S
        padd(out[idx], e)
        padd(out[5], e)
    return out


def psub(P, Q):
    R = dict(P)
    for e, c in Q.items():
        R[e] = R.get(e, 0) - c
        if R[e] == 0:
            del R[e]
    return R


def pmulpoly(P, Q):
    R = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            e = pmul(e1, e2)
            R[e] = R.get(e, 0) + c1 * c2
    if 0 in R and R[0] == 0:
        pass
    return {e: c for e, c in R.items() if c != 0}


def D_poly(n, edges, g, a, b):
    S, Ta, Tb, P, J, Z = build(n, edges, g, a, b)
    A1 = {}
    for src in (S, Tb, P):
        for e, c in src.items():
            A1[e] = A1.get(e, 0) + c
    A2 = {}
    for src in (S, Ta, P):
        for e, c in src.items():
            A2[e] = A2.get(e, 0) + c
    return psub(pmulpoly(A1, A2), pmulpoly(Z, S))


def lower_poly(n, edges, g, a, b):
    """Zc(N-g) * Z(N-g) as a polynomial in the remaining edge variables."""
    m = len(edges)
    keep = [i for i in range(m) if edges[i][0] != g and edges[i][1] != g]
    sub = [edges[i] for i in keep]
    Zc = {}
    Zn = {}
    for mask in forests(n - 1, [(u if u < g else u - 1, v if v < g else v - 1) for (u, v) in sub]):
        # translate back: vertices < g keep index; > g shift by 1
        pass
    # simpler: build on original labels with g removed by relabelling map
    idxmap = {v: (v if v < g else v - 1) for v in range(n) if v != g}
    sub2 = [(idxmap[u], idxmap[v]) for i, (u, v) in enumerate(edges) if i in keep]
    mm = len(sub2)
    aa, bb = idxmap[a], idxmap[b]
    for mask in forests(n - 1, sub2):
        find = comps(n - 1, sub2, mask)
        e = [0] * m
        for j in range(mm):
            if mask >> j & 1:
                e[keep[j]] += 1
        e = tuple(e)
        padd(Zn, e)
        if find(aa) == find(bb):
            padd(Zc, e)
    return pmulpoly(Zc, Zn)


def mode_poly(nmax=6, mmax=8):
    tot = bad = neg = 0
    worst = None
    for n in range(3, nmax + 1):
        allpairs = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allpairs)) + 1):
            for eset in itertools.combinations(allpairs, m):
                edges = list(eset)
                # require g connected enough? test all marked triples
                for g, a, b in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    D = D_poly(n, edges, g, a, b)
                    L = lower_poly(n, edges, g, a, b)
                    R = psub(D, L)
                    mn = min(R.values()) if R else 0
                    if mn < 0:
                        neg += 1
                        if worst is None or mn < worst[0]:
                            worst = (mn, n, edges, (g, a, b))
                        if neg <= 5:
                            print("NEG", n, edges, (g, a, b), mn)
    print(f"poly: {tot} (N,g,a,b) configs, {neg} with a negative coefficient")
    if worst:
        print("worst:", worst)
    return tot, neg


def mode_val(nmax=6, trials=40, seed=0):
    rnd = random.Random(seed)
    tot = bad = 0
    worst = None
    for n in range(3, nmax + 1):
        allpairs = list(itertools.combinations(range(n), 2))
        for m in range(1, len(allpairs) + 1):
            if m > 9:
                break
            for eset in itertools.combinations(allpairs, m):
                if m >= 4 and rnd.random() > 0.25:
                    continue
                for g, a, b in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    if len(eset) >= 7 and rnd.random() > 0.3:
                        continue
                    tot += 1
                    ws = [Fraction(rnd.randint(1, 20), rnd.randint(1, 20)) for _ in eset]
                    Dv = eval_poly(D_poly(n, list(eset), g, a, b), ws)
                    Lv = eval_poly(lower_poly(n, list(eset), g, a, b), ws)
                    if Dv < Lv:
                        bad += 1
                        if worst is None or Dv - Lv < worst[0]:
                            worst = (float(Dv - Lv), n, list(eset), (g, a, b), ws)
    print(f"val: {tot} configs, {bad} violations")
    if worst:
        print("worst:", worst)
    return tot, bad


def eval_poly(P, ws):
    s = Fraction(0)
    m = len(ws)
    for e, c in P.items():
        t = Fraction(c)
        for i in range(m):
            for _ in range(e[i]):
                t *= ws[i]
        s += t
    return s


if __name__ == "__main__":
    from fractions import Fraction
    mode = sys.argv[1] if len(sys.argv) > 1 else "poly"
    if mode == "poly":
        mode_poly(int(sys.argv[2]) if len(sys.argv) > 2 else 6,
                  int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    elif mode == "val":
        mode_val(int(sys.argv[2]) if len(sys.argv) > 2 else 6,
                 int(sys.argv[3]) if len(sys.argv) > 3 else 40)
    elif mode == "all":
        mode_poly(5, 7)
        mode_val(6, 30)
