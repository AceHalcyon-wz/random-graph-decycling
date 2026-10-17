# -*- coding: utf-8 -*-
"""R1202  compensation inequality: deletion-contraction form (exact rational check).

Identities under test (H graph, e={a,b} not in E(H), G=H+e, u,v distinct terminals):
  (I1) N := Z_X*Z_Y - Z*Z_XY + Z*Z_D  ==  Z_Xo*Z_Yo + Z_D*(Z - Z_XY) - Z_XY*Z_BAD   [R1191-A]
  (I2) mu_G(u~v) == [Z_X(H) + t*Z_{u~v}(H^{ab})] / [Z_{notY}(H) + t*Z(H^{ab})]      [new]
       (H^{ab} = H with a,b contracted ; forests counted with multiplicity)
  (I3) mu_G(u~v) - mu_H(u~v) == t*(mu[D] - Cov)/ (1 + t*mu[notY])                   [R1184-B/R1190]
  (I4) target (N>=0)  <=>  Z_X*Z_Y >= t*Z(H^{ab})*Z*(mu_H(u~v) - mu_{H^{ab}}(u~v))  [new equivalence]
"""
import itertools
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

def contract_ab(n, el, a, b):
    """contract b onto a ; loops dropped ; keep multiplicities"""
    mp = {}
    new_el = []
    for (x, y) in el:
        xx = a if x == b else x
        yy = a if y == b else y
        if xx == yy:      # loop -> never in a forest
            continue
        k = (min(xx, yy), max(xx, yy))
        mp[k] = mp.get(k, 0) + 1
        new_el.append(k)
    return new_el

def polys(n, el, t, u, v, a, b):
    """returns dict of class partition functions evaluated at t (Fraction)."""
    Z = F(0); cls = {k: F(0) for k in ("XY","Xo","Yo","D1","D2","D","BAD")}
    for mask in range(1 << len(el)):
        c = comps(n, el, mask)
        if c is None: continue
        w = t ** bin(mask).count("1")
        Z += w
        X = c[u] == c[v]; Y = c[a] == c[b]
        c1 = c[u] == c[a] and c[v] == c[b]
        c2 = c[u] == c[b] and c[v] == c[a]
        if X and Y: cls["XY"] += w
        elif X: cls["Xo"] += w
        elif Y: cls["Yo"] += w
        elif c1: cls["D1"] += w; cls["D"] += w
        elif c2: cls["D2"] += w; cls["D"] += w
        else: cls["BAD"] += w
    return Z, cls

def z_uv(n, el, t, u, v):
    s = F(0)
    for mask in range(1 << len(el)):
        c = comps(n, el, mask)
        if c is None: continue
        if c[u] == c[v]: s += t ** bin(mask).count("1")
    return s

def check(n, el, u, v, a, b, t):
    el = [e for e in el if e != tuple(sorted((a, b)))]
    Z, cl = polys(n, el, t, u, v, a, b)
    ZX = cl["XY"] + cl["Xo"]; ZY = cl["XY"] + cl["Yo"]
    N = ZX*ZY - Z*cl["XY"] + Z*cl["D"]
    N2 = cl["Xo"]*cl["Yo"] + cl["D"]*(Z - cl["XY"]) - cl["XY"]*cl["BAD"]
    i1 = (N == N2)
    # G = H + e  (multigraph, new vertex id n)
    elG = el + [(min(a, b), max(a, b))]
    ZG, clG = polys(n, elG, t, u, v, a, b)          # same vertex set, edge list longer
    muG = (clG["XY"] + clG["Xo"]) / ZG              # u~v in G
    muH = (cl["XY"] + cl["Xo"]) / Z
    # contraction H^{ab}
    elC = contract_ab(n, el, a, b)
    ZC, clC = polys(n, elC, t, u, v, a, b)
    num = cl["XY"] + cl["Xo"] + t * (clC["XY"] + clC["Xo"])
    den = cl["Xo"] + cl["D"] + cl["BAD"] + t * ZC
    i2 = (muG == num/den)
    muC = (clC["XY"] + clC["Xo"]) / ZC
    i3 = (muG - muH == t*(cl["D"]/Z - (cl["XY"]/Z - (cl["XY"]+cl["Xo"])/Z*(cl["XY"]+cl["Yo"])/Z)) / (1 + t*(cl["Xo"]+cl["D"]+cl["BAD"])/Z))
    lhs = ZX*ZY
    rhs = t*ZC*Z*(muH - muC)
    i4 = ((N >= 0) == (lhs >= rhs))
    return dict(i1=i1, i2=i2, i3=i3, i4=i4, N=N, slack=lhs - rhs)

def main():
    bad = []
    cnt = 0
    for n in (4, 5):
        ap = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(ap)):
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            for (u, v, a, b) in itertools.permutations(range(n), 4):
                if tuple(sorted((a, b))) in el: continue
                for t in (F(1, 2), F(1), F(2), F(5)):
                    r = check(n, el, u, v, a, b, t)
                    cnt += 1
                    if not (r["i1"] and r["i2"] and r["i3"] and r["i4"]):
                        bad.append((n, el, u, v, a, b, str(t), r))
                        if len(bad) > 4: break
                if len(bad) > 4: break
            if len(bad) > 4: break
        if len(bad) > 4: break
    print("checks:", cnt, "failures:", len(bad), flush=True)
    for x in bad[:3]: print(x, flush=True)
    # tightness scan: min slack over a bigger sweep
    lo = None; arg = None
    for n in (5, 6):
        ap = list(itertools.combinations(range(n), 2))
        gm = list(range(1 << len(ap)))
        import random; random.seed(2)
        for mask in random.sample(gm, 400 if n == 6 else 200):
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            us = random.sample(range(n), 4)
            u, v, a, b = us
            if tuple(sorted((a, b))) in el: continue
            r = check(n, el, u, v, a, b, F(3, 7))
            s = r["slack"] / (r["N"] + abs(r["slack"]) + 1)   # normalized
            if lo is None or s < lo: lo, arg = s, (n, len(el), u, v, a, b, str(r["slack"]))
    print("min normalized slack:", float(lo), arg, flush=True)

if __name__ == "__main__":
    main()
