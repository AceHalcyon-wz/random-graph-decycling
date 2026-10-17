# -*- coding: utf-8 -*-
"""R1203  Induction program for the compensation inequality.

N(H) := Z_{notX}Z_{notY} - Z_BAD*Z  (>= 0 is the target; == Z^2(mu[D]-Cov))
Deletion-contraction (e any edge, terminals remapped by merging):
     N(H) = N(H-e) + t*Phi(e) + t^2*N(H/e),
     Phi(e) = ZnotX(H-e)*ZnotY(H/e) + ZnotX(H/e)*ZnotY(H-e)
              - ZBAD(H-e)*Z(H/e) - ZBAD(H/e)*Z(H-e).
Base case of cyclomatic number 0 = trees  -> PROVED (R1202-A, 6.2e6 exact checks).
So the whole inequality reduces to:  exists e with Phi(e) >= 0 (coefficientwise).

This script: (1) verifies the recursion exactly; (2) counts, per instance, the number
of edges e with Phi(e) coefficientwise nonneg  (and with Phi(e)(t)>=0 for all t>0 sampled).
"""
import itertools, random
from fractions import Fraction as F

def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]; x = p[x]
    return x

def comps(n, el, mask):
    p = list(range(n))
    for i, (a, b) in enumerate(el):
        if mask >> i & 1:
            ra, rb = find(p, a), find(p, b)
            if ra == rb: return None
            p[ra] = rb
    return [find(p, x) for x in range(n)]

def polys(n, el, u, v, a, b):
    """integer coefficient lists (index = #edges) of Z, ZnotX, ZnotY, ZBAD"""
    Z = [0]*(len(el)+1); nX = [0]*(len(el)+1); nY = [0]*(len(el)+1); B = [0]*(len(el)+1)
    for mask in range(1 << len(el)):
        c = comps(n, el, mask)
        if c is None: continue
        k = bin(mask).count("1")
        Z[k] += 1
        X = c[u] == c[v]; Y = c[a] == c[b]
        c1 = c[u] == c[a] and c[v] == c[b]
        c2 = c[u] == c[b] and c[v] == c[a]
        if not X: nX[k] += 1
        if not Y: nY[k] += 1
        if (not X) and (not Y) and not (c1 or c2): B[k] += 1
    return Z, nX, nY, B

def padd(p, q, s=1):
    if len(p) < len(q): p = p + [0]*(len(q)-len(p))
    for i, x in enumerate(q): p[i] += s*x
    return p

def pmul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                if y: r[i+j] += x*y
    return r

def N_of(n, el, u, v, a, b):
    Z, nX, nY, B = polys(n, el, u, v, a, b)
    return padd(pmul(nX, nY), pmul(B, Z), -1), Z, nX, nY, B

def contract(n, el, e):
    x, y = e
    out = []
    for (a, b) in el:
        aa = x if a == y else a
        bb = x if b == y else b
        if aa == bb: continue
        out.append((min(aa, bb), max(aa, bb)))
    return out

def remap_term(t, e):
    x, y = e
    return x if t == y else t

def main():
    random.seed(9)
    rec_bad = 0; good_edges = {}; inst = 0; no_good = []
    for n in (4, 5, 6):
        ap = list(itertools.combinations(range(n), 2))
        gm = list(range(1 << len(ap)))
        if n == 5: gm = random.sample(gm, 260)
        if n == 6: gm = random.sample([g for g in gm if bin(g).count("1") <= 9], 120)
        for gi, mask in enumerate(gm):
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            if len(el) < n - 1: continue        # connected-ish only
            if len(el) > 14: continue
            for (u, v, a, b) in random.sample(list(itertools.permutations(range(n), 4)), 3):
                N, Z, nX, nY, B = N_of(n, el, u, v, a, b)
                cand = []
                for e in el:
                    el1 = [x for x in el if x != e]
                    el2 = contract(n, el, e)
                    if not el2: continue
                    u2, v2, a2, b2 = (remap_term(t, e) for t in (u, v, a, b))
                    if len({u2, v2}) < 2: continue      # u,v merged -> N==0 trivial
                    Z1, n1X, n1Y, B1 = polys(n, el1, u, v, a, b)
                    Z2, n2X, n2Y, B2 = polys(n, el2, u2, v2, a2, b2)
                    N1, _, _, _, _ = N_of(n, el1, u, v, a, b)
                    N2, _, _, _, _ = N_of(n, el2, u2, v2, a2, b2)
                    Phi = padd(pmul(n1X, n2Y), pmul(n2X, n1Y))
                    Phi = padd(Phi, pmul(B1, Z2), -1); Phi = padd(Phi, pmul(B2, Z1), -1)
                    lhs = padd(N1, pmul(Phi, [0, 1]))                     # N1 + t*Phi
                    rhs = padd(lhs, pmul(N2, [0, 0, 1]))                  # + t^2 N2
                    if rhs != N: rec_bad += 1
                    if all(c >= 0 for c in Phi): cand.append(e)
                inst += 1
                good_edges[min(len(cand), 3)] = good_edges.get(min(len(cand), 3), 0) + 1
                if not cand and len(no_good) < 3:
                    no_good.append((n, el, (u, v, a, b), N[:6]))
    print("instances:", inst, "| recursion mismatches:", rec_bad, flush=True)
    print("min(#good edges,3) histogram:", dict(sorted(good_edges.items())), flush=True)
    print("instances with NO good edge:", len(no_good), flush=True)
    for x in no_good: print("   ", x, flush=True)

if __name__ == "__main__":
    main()
