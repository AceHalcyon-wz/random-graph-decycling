# -*- coding: utf-8 -*-
"""R1202  (a) corrected contraction identity + (b) exact mechanism on the "path order" family.

Corrected facts (exact rational check):
 (C1) mu_G(u~v) = [Z_X(H) + t*Z_{u~v}(G/e)] / [Z(H) + t*Z_{notY}(H)],  G/e = H^{ab}
 (C2) Z(G/e) = Z_{notY}(H)   (bijection: forests of G containing e  <->  forests of H with a!~b)
 (C3) hence  target (mu_G >= mu_H)  <=>  mu_{G/e}(u~v) >= mu_H(u~v)      [R1186-A equivalence, 3-line proof]
 (C4) "path order" family: H = path with order u,a,v,b ; then exactly
         N/Z^2 = mu[D] - Cov = p^{|ua|+|vb|} (1 - p^{|av|})^2 ,  p = t/(1+t)
      i.e. Cov = mu[D]*p^{|av|}  <= mu[D]  with strict slack unless p=1 or |av|=0.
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

def sums(n, el, t, u, v, a, b):
    Z = F(0); zx = F(0); zy = F(0); zxy = F(0); zd = F(0); zb = F(0); zuev = F(0)
    for mask in range(1 << len(el)):
        c = comps(n, el, mask)
        if c is None: continue
        w = t ** bin(mask).count("1")
        Z += w
        X = c[u] == c[v]; Y = c[a] == c[b]
        c1 = c[u] == c[a] and c[v] == c[b]
        c2 = c[u] == c[b] and c[v] == c[a]
        if X: zx += w
        if Y: zy += w
        if X and Y: zxy += w
        if (not X) and (not Y) and (c1 or c2): zd += w
        if (not X) and (not Y) and not (c1 or c2): zb += w
    return Z, zx, zy, zxy, zd, zb

def contract(n, el, a, b):
    out = []
    for (x, y) in el:
        xx = a if x == b else x
        yy = a if y == b else y
        if xx == yy: continue
        out.append((min(xx, yy), max(xx, yy)))
    return out

def check_one(n, el, u, v, a, b, t):
    el = [e for e in el if e != tuple(sorted((a, b)))]
    Z, zx, zy, zxy, zd, zb = sums(n, el, t, u, v, a, b)
    muH = zx/Z
    elG = el + [(min(a, b), max(a, b))]
    ZG, zxG, _, _, _, _ = sums(n, elG, t, u, v, a, b)
    muG = zxG/ZG
    elC = contract(n, el, a, b)
    ZC, zxC, _, _, _, _ = sums(n, elC, t, u, v, a, b)
    muC = zxC/ZC
    c1 = (muG == (zx + t*zxC)/(Z + t*ZC))                       # (C1)
    c2 = (ZC == Z - zy)                                          # (C2)
    c3 = ((muG >= muH) == (muC >= muH))                          # (C3)
    N = zx*zy - Z*zxy + Z*zd
    cov = zxy/Z - (zx/Z)*(zy/Z)
    c4 = (N/Z**2 == zd/Z - cov)
    return c1, c2, c3, c4, (N/Z**2), (zd/Z - cov)

def path_case(L1, L2, L3, t):
    """path with segments of lengths L1=u-a, L2=a-v, L3=v-b"""
    verts = list(range(L1+L2+L3+1))
    el = [(i, i+1) for i in range(len(verts)-1)]
    u, a, v, b = 0, L1, L1+L2, L1+L2+L3
    Z, zx, zy, zxy, zd, zb = sums(len(verts), el, t, u, v, a, b)
    N = zx*zy - Z*zxy + Z*zd
    p = t/(1+t)
    pred = p**(L1+L3) * (1 - p**L2)**2 * Z**2   # N = Z^2 * p^(L1+L3) (1-p^L2)^2
    return N, pred

def main():
    bad = []
    cnt = 0
    for n in (4, 5):
        ap = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(ap)):
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            for (u, v, a, b) in itertools.permutations(range(n), 4):
                if tuple(sorted((a, b))) in el: continue
                for t in (F(1, 2), F(1), F(3)):
                    r = check_one(n, el, u, v, a, b, t)
                    cnt += 1
                    if not (r[0] and r[1] and r[2] and r[3]):
                        bad.append((n, el, u, v, a, b, str(t), r[:4]))
            if len(bad) > 3: break
        if len(bad) > 3: break
    print("identity checks:", cnt, "failures:", len(bad), flush=True)
    for x in bad[:3]: print("  ", x, flush=True)
    # path family
    ok = True
    for (L1, L2, L3) in [(1,1,1),(1,2,1),(2,1,3),(3,2,2),(1,1,4),(2,3,2)]:
        for t in (F(1,2), F(1), F(2), F(5)):
            N, pred = path_case(L1, L2, L3, t)
            if N != pred: ok = False; print("  path FAIL", L1, L2, L3, str(t), N, pred, flush=True)
    print("path-order formula N/Z^2 = p^(L1+L3)(1-p^L2)^2 :", "PASS" if ok else "FAIL", flush=True)

if __name__ == "__main__":
    main()
