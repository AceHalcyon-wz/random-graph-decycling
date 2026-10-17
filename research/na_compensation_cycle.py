# -*- coding: utf-8 -*-
"""R1205  Cycle family H = C_l in closed form (first infinite family with NON-UNIQUE witnesses).

Forests of C_l = all proper edge subsets.  Exact integer-coefficient polynomials.
Reported: N = Z_X Z_Y - Z Z_XY + Z Z_D  (>= 0 is the target; = Z^2 (mu[D] - Cov)).
"""
import itertools
from fractions import Fraction as F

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

def conn(mask, l, x, y):
    if x == y: return True
    seen = {x}; st = [x]
    while st:
        z = st.pop()
        for w, bit in (((z-1) % l, (z-1) % l), ((z+1) % l, z)):
            if (mask >> bit & 1) and w not in seen:
                seen.add(w); st.append(w)
    return y in seen

def brute(l, pos):
    u, v, a, b = pos
    Z = [0]*(l+1); zX = [0]*(l+1); zY = [0]*(l+1); zXY = [0]*(l+1); zD = [0]*(l+1); zB = [0]*(l+1)
    for mask in range(1 << l):
        if mask == (1 << l) - 1: continue
        k = bin(mask).count("1"); Z[k] += 1
        X = conn(mask, l, u, v); Y = conn(mask, l, a, b)
        c1 = conn(mask, l, u, a) and conn(mask, l, v, b)
        c2 = conn(mask, l, u, b) and conn(mask, l, v, a)
        if X: zX[k] += 1
        if Y: zY[k] += 1
        if X and Y: zXY[k] += 1
        if (not X) and (not Y) and (c1 or c2): zD[k] += 1
        if (not X) and (not Y) and not (c1 or c2): zB[k] += 1
    N = padd(pmul(zX, zY), pmul(Z, zXY), -1); N = padd(N, pmul(Z, zD))
    return N, Z, zX, zY, zXY, zD, zB

def val(p, t):
    s = F(0)
    for c in reversed(p): s = s*t + c
    return s

def main():
    rows = []
    for l in range(4, 11):
        for pos in itertools.combinations(range(l), 4):
            p0, p1, p2, p3 = pos
            for tag, (u, v, a, b) in (("par", (p0, p1, p2, p3)), ("cross", (p0, p2, p1, p3))):
                N, Z, zX, zY, zXY, zD, zB = brute(l, (u, v, a, b))
                neg = sum(1 for c in N if c < 0)
                ok = all(val(N, F(x, y)) >= 0 for x, y in
                         [(1,8),(1,4),(1,2),(1,1),(2,1),(4,1),(10,1),(100,1)])
                # discount ratio Cov/mu[D] = 1 - N/(Z^2 mu[D]) ; also check tightness N == Z^2(mu[D]-Cov)
                rows.append((l, tag, pos, N, neg, ok))
    print("cases:", len(rows), flush=True)
    print("negative-coefficient cases:", sum(1 for r in rows if r[4] > 0), flush=True)
    print("value-violations:", sum(1 for r in rows if not r[5]), flush=True)
    print("--- samples (first 12) ---", flush=True)
    for r in rows[:12]:
        print("  l=%d %-5s pos=%s  N=%s  neg=%d ok=%s" % (r[0], r[1], r[2], r[3][:10], r[4], r[5]), flush=True)
    shapes = {}
    for r in rows:
        shapes.setdefault(tuple(r[3]), []).append((r[0], r[1], r[2]))
    print("distinct N-polynomials:", len(shapes), flush=True)
    for k, v in sorted(shapes.items(), key=lambda kv: (len(kv[0]), kv[0]))[:10]:
        print("   N=%s  cases=%d  e.g. l=%d %s pos=%s" % (list(k), len(v), v[0][0], v[0][1], v[0][2]), flush=True)

if __name__ == "__main__":
    main()
