# -*- coding: utf-8 -*-
"""R1196  compensation inequality: region decomposition of the injection (fast)."""
import itertools, random, sys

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

def forest_list(n, el):
    out = []
    for mask in range(1 << len(el)):
        c = comps(n, el, mask)
        if c is not None: out.append((mask, bin(mask).count("1"), c))
    return out

def padd(p, q, s=1):
    if len(p) < len(q): p = p + [0]*(len(q)-len(p))
    for i, v in enumerate(q): p[i] += s*v
    return p

def pmul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b: r[i+j] += a*b
    return r

def path_edges(n, el, mask, s, t):
    adj = {}
    for i, (a, b) in enumerate(el):
        if mask >> i & 1:
            adj.setdefault(a, []).append((b, i)); adj.setdefault(b, []).append((a, i))
    prev = {s: (None, None)}; stack = [s]
    while stack:
        x = stack.pop()
        for y, i in adj.get(x, []):
            if y not in prev:
                prev[y] = (x, i); stack.append(y)
    if t not in prev: return None
    out = []; cur = t
    while prev[cur][1] is not None:
        out.append(prev[cur][1]); cur = prev[cur][0]
    return sorted(out)

def cls(X, Y, cross):
    if X and Y: return "XY"
    if X: return "Xo"
    if Y: return "Yo"
    if cross: return "D"
    return "BAD"

def one_case(n, el, u, v, a, b):
    fs = forest_list(n, el)
    Z = [0]*(n+2); cz = {k: [0]*(n+2) for k in ("XY","Xo","Yo","D","BAD")}
    Xs = {}; Ys = {}; cl = {}; cp = {}
    for mask, k, c in fs:
        X = c[u] == c[v]; Y = c[a] == c[b]
        cross = (c[u] == c[a] and c[v] == c[b]) or (c[u] == c[b] and c[v] == c[a])
        cc = cls(X, Y, cross)
        Z[k] += 1; cz[cc][k] += 1
        Xs[mask] = X; Ys[mask] = Y; cl[mask] = cc; cp[mask] = c
    XY, Xo, Yo, D, BAD = (cz[k] for k in ("XY","Xo","Yo","D","BAD"))
    ZX = padd(XY[:], Xo[:]); ZY = padd(XY[:], Yo[:])
    N1 = padd(pmul(Xo[:], Yo[:]), pmul(D[:], padd(Z[:], XY[:], -1)))
    N1 = padd(N1, pmul(XY[:], BAD[:]), -1)
    N2 = pmul(ZX[:], ZY[:]); N2 = padd(N2, pmul(Z[:], XY[:]), -1); N2 = padd(N2, pmul(Z[:], D[:]))
    res = {"ident": N1 == N2, "neg": sum(1 for c in N1 if c < 0),
           "nAll": len(fs), "nBAD": sum(1 for m in cl if cl[m] == "BAD"),
           "nXY": sum(1 for m in cl if cl[m] == "XY")}
    # ---------------- injection test ----------------
    masks = [m for m, k, c in fs]
    bad = [m for m in masks if cl[m] == "BAD"]
    img = {}; collide = 0; invalid = 0; sfail = 0; mapped = 0
    surg_cache = {}
    for fm in bad:
        for gm in masks:
            if not Xs[gm]: A, B = gm, fm
            elif not Ys[gm]: A, B = fm, gm
            else:
                kk0 = (fm, gm)
                if kk0 not in surg_cache:
                    got = None
                    P = path_edges(n, el, gm, u, v) or []
                    Q = path_edges(n, el, gm, a, b) or []
                    for r in P:
                        if fm >> r & 1: continue
                        c2 = comps(n, el, fm | (1 << r))
                        if c2 is None: continue
                        if c2[a] != c2[b]:
                            got = (gm & ~(1 << r), fm | (1 << r)); break
                    if got is None:
                        for r in Q:
                            if fm >> r & 1: continue
                            c2 = comps(n, el, fm | (1 << r))
                            if c2 is None: continue
                            if c2[u] != c2[v]:
                                got = (fm | (1 << r), gm & ~(1 << r)); break
                    surg_cache[kk0] = got
                got = surg_cache[kk0]
                if got is None: sfail += 1; continue
                A, B = got
            if (not Xs[A]) and (not Ys[B]):
                mapped += 1
                if (A, B) in img: collide += 1
                else: img[(A, B)] = (fm, gm)
            else:
                invalid += 1
    res.update({"collide": collide, "invalid": invalid, "sfail": sfail, "mapped": mapped})
    return res

def main():
    random.seed(11)
    agg = dict(cases=0, ident_bad=0, neg_cases=0, collide=0, invalid=0,
               sfail=0, cases_with_sfail=0)
    for n, ngraph, nperm in ((4, None, None), (5, 90, 8), (6, 60, 4), (7, 30, 2)):
        allpairs = list(itertools.combinations(range(n), 2))
        gmasks = list(range(1 << len(allpairs)))
        if ngraph: gmasks = random.sample(gmasks, ngraph)
        for mi, mask in enumerate(gmasks):
            el = [allpairs[i] for i in range(len(allpairs)) if mask >> i & 1]
            perms = list(itertools.permutations(range(n), 4))
            if nperm: perms = random.sample(perms, nperm)
            for (u, v, a, b) in perms:
                if tuple(sorted((a, b))) in el: continue
                r = one_case(n, el, u, v, a, b)
                agg["cases"] += 1
                if not r["ident"]: agg["ident_bad"] += 1
                if r["neg"]: agg["neg_cases"] += 1
                for k in ("collide", "invalid", "sfail"): agg[k] += r[k]
                if r["sfail"]: agg["cases_with_sfail"] += 1
            if mi % 20 == 0:
                print("n=%d graph %d/%d  agg=%s" % (n, mi, len(gmasks), agg), flush=True)
        print("=== n=%d done  agg=%s" % (n, agg), flush=True)

if __name__ == "__main__":
    main()
