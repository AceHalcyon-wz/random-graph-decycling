# -*- coding: utf-8 -*-
"""R1202-A  Tree theorem for the compensation inequality (exact rational verification).

Claim (tree H, product measure p = t/(1+t), P_uv / P_ab the UNIQUE terminal paths,
P = P_uv ∩ P_ab):
   (T1) Cov_mu(X,Y) = mu[D] * p^{|P|}                     <- mechanism identity
   (T2) mu[D] = p^{|P_uv|+|P_ab|-|P|} (1 - p^{|P|}) if |P| > 0,  and mu[D] = 0 if |P| = 0
   (T3) hence N >= 0, with N == 0 (identically) iff P_uv ∩ P_ab = 0
Also re-checks the line-family closed form N/Z^2 = p^{L1+L3}(1-p^{L2})^2.
"""
import itertools
from fractions import Fraction as F

def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]; x = p[x]
    return x

def comps_or_none(n, el, mask):
    p = list(range(n))
    for i, (a, b) in enumerate(el):
        if mask >> i & 1:
            ra, rb = find(p, a), find(p, b)
            if ra == rb: return None
            p[ra] = rb
    return [find(p, x) for x in range(n)]

def is_tree(n, el):
    if len(el) != n - 1: return False
    return comps_or_none(n, el, (1 << len(el)) - 1) is not None

def path(el, s, t):
    adj = {}
    for (a, b) in el:
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    prev = {s: None}; st = [s]
    while st:
        x = st.pop()
        for y in adj.get(x, []):
            if y not in prev:
                prev[y] = x; st.append(y)
    out = []; cur = t
    while cur is not None:
        out.append(cur); cur = prev[cur]
    return out

def pset(el, s, t):
    v = path(el, s, t)
    return {tuple(sorted((v[i], v[i+1]))) for i in range(len(v)-1)}

def stats(n, el, t, u, v, a, b):
    Z = F(0); zx = F(0); zy = F(0); zxy = F(0); zd = F(0)
    for mask in range(1 << len(el)):
        c = comps_or_none(n, el, mask)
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
    return Z, zx, zy, zxy, zd

def main():
    bad = []; cnt = 0; eq_cases = 0
    for n in (5, 6, 7):
        ap = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(ap)):
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            if not is_tree(n, el): continue
            for (u, v, a, b) in itertools.permutations(range(n), 4):
                Pu = pset(el, u, v); Qb = pset(el, a, b); P = Pu & Qb
                for t in (F(1, 2), F(1), F(2)):
                    p = t/(1+t)
                    Z, zx, zy, zxy, zd = stats(n, el, t, u, v, a, b)
                    muD = zd/Z; cov = zxy/Z - (zx/Z)*(zy/Z)
                    N = zx*zy - Z*zxy + Z*zd
                    t1 = (cov == muD * p**len(P))
                    t2 = (muD == (p**(len(Pu)+len(Qb)-len(P)) * (1 - p**len(P)) if len(P) > 0 else F(0)))
                    t3 = (N >= 0)
                    t4 = ((N == 0) == (len(P) == 0))
                    cnt += 1
                    if N == 0: eq_cases += 1
                    if not (t1 and t2 and t3 and t4):
                        bad.append((n, el, (u, v, a, b), str(t), len(P), t1, t2, t3, t4, str(N)))
                        if len(bad) > 3: break
                if len(bad) > 3: break
            if len(bad) > 3: break
        if len(bad) > 3: break
    print("tree checks:", cnt, "| N==0 cases:", eq_cases, "| failures:", len(bad), flush=True)
    for x in bad[:3]: print("  FAIL", x, flush=True)
    # recheck line family closed form on top of the general tree machinery
    def line(L1, L2, L3, t):
        verts = L1 + L2 + L3 + 1
        el = [(i, i+1) for i in range(verts-1)]
        u, a, v, b = 0, L1, L1+L2, L1+L2+L3
        Z, zx, zy, zxy, zd = stats(verts, el, t, u, v, a, b)
        N = zx*zy - Z*zxy + Z*zd
        p = t/(1+t)
        return N == Z**2 * p**(L1+L3) * (1 - p**L2)**2
    ok = all(line(L1, L2, L3, t) for (L1, L2, L3) in [(1,1,1),(1,2,1),(2,1,3),(3,2,2),(1,1,4),(2,3,2),(1,1,1)]
             for t in (F(1,2), F(1), F(2), F(5)))
    print("line family closed form:", "PASS" if ok else "FAIL", flush=True)

if __name__ == "__main__":
    main()
