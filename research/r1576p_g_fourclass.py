# -*- coding: utf-8 -*-
"""R1576p-g: (1) 4-class structure of the reduced kernel and its coefficient tables;
(2) strong check: for EVERY m, [z^{2n-m}] sum_{rho,sigma} K W_{z,z} == signed count of DOUBLE FORESTS;
(3) the m=2n-4 vanishing and the order (lowest degree) profile.
Self-contained: partition lattice + Mobius as in research/r1576a_graded.py (conventions reused);
K table, Lemma-G closed form, type reduction are the new results.
"""
import json, random
import sympy as sp
Z = sp.Symbol('z')

def partitions_of(n):
    res = []
    def rec(i, cur, mx):
        if i == n: res.append(tuple(cur)); return
        for b in range(mx + 2):
            cur.append(b); rec(i + 1, cur, max(mx, b)); cur.pop()
    rec(0, [], -1); return res
def nblocks(pi): return len(set(pi))
def mobius(pi, tau):
    if any(pi[i] == pi[j] and tau[i] != tau[j] for i in range(len(pi)) for j in range(len(pi))): return 0
    bs = {}
    for i, b in enumerate(tau): bs.setdefault(b, []).append(i)
    val = 1
    for vs in bs.values():
        k = len({pi[v] for v in vs}); f = 1
        for t in range(2, k): f *= t
        val *= ((-1) ** (k - 1)) * f
    return val
def join3(a, b):
    p = list(range(3))
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for P in (a, b):
        for i in range(3):
            for j in range(3):
                if P[i] == P[j]:
                    x, y = f(i), f(j)
                    if x != y: p[x] = y
    m = {}; out = []
    for i in range(3):
        r = f(i)
        if r not in m: m[r] = len(m)
        out.append(m[r])
    return tuple(out)
def coarsens_t(rho, tau):
    return all(not (rho[x] == rho[y]) or tau[x] == tau[y] for x in range(3) for y in range(3))
TP = [(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAMES = ['I','T1','T2','P','S']
SGN = {(4,0): 1, (3,1): -1, (3,2): -1, (1,2): -1}
terms = (0,1,2)
K = [[sum(s * mobius(TP[a], TP[r]) * mobius(TP[b], TP[c]) for (a,b),s in SGN.items()) for c in range(5)] for r in range(5)]
Kt = [[sp.Rational(K[r][c] + K[c][r], 2) for c in range(5)] for r in range(5)]

def slev(a, rho):
    j = join3(TP[a], TP[rho]); return len(set(TP[a])) - len(set(j)) + 1
def hs(s, k):
    v = ((-1) ** (s - 1)) * sp.factorial(s - 1) * Z
    for m in range(s, k): v *= (Z - m)
    return sp.expand(v)
def falling(k):
    v = sp.Integer(1)
    for m in range(k): v *= (Z - m)
    return sp.expand(v)
def wvec(a): return [sp.cancel(hs(slev(a, r), 9) / hs(1, 9)) for r in range(5)]
Gt = [[sp.cancel(sum(wvec(a)[r] * Kt[r][c] * wvec(b)[c] for r in range(5) for c in range(5))) for b in range(5)] for a in range(5)]

# ---- 4-class structure ----
def lvl(a): return len(set(TP[a]))
CLASS = {}
for a in range(5):
    for b in range(5):
        if sp.simplify(Gt[a][b]) != 0:
            key = (min(lvl(a), lvl(b)), max(lvl(a), lvl(b)), a == b)
            CLASS.setdefault(key, []).append((a, b))
print("nonzero G classes (levels, same?):")
for key, lst in sorted(CLASS.items()):
    a, b = lst[0]
    print("  class %-14s G = %-32s types: %s" % (key, sp.simplify(Gt[a][b]), [(NAMES[x], NAMES[y]) for x, y in lst]))
print()

POLY = {}
def Ppoly(a, k, b, k2):
    key = (a, k, b, k2)
    if key not in POLY:
        P = sp.cancel(sp.expand(falling(k) * falling(k2) * Gt[a][b]))
        num, den = sp.fraction(sp.together(P))
        assert den.is_number, (a, k, b, k2, den)
        Pn = sp.Poly(sp.expand(num), Z)
        if den != 1:
            Pn = sp.Poly(sp.expand(num / den), Z)
        POLY[key] = {int(mon[0]): int(c) for mon, c in Pn.terms()}
    return POLY[key]

def class_coef_table(maxk, deg):
    out = {}
    for key, lst in CLASS.items():
        tab = {}
        for k in range(1, maxk + 1):
            for k2 in range(1, maxk + 1):
                c = sum(Ppoly(a, k, b, k2).get(deg, 0) for a, b in lst if k >= lvl(a) and k2 >= lvl(b))
                if c: tab[(k, k2)] = c
        out[key] = tab
    return out

DEG = 4
TAB = class_coef_table(7, DEG)
print("class coefficient tables C_X(k,k') = [z^4] sum_{pairs in class} P   (max k = 7, only nonzero):")
for key, tab in sorted(TAB.items()):
    print("  class %-14s: %s" % (key, dict(sorted(tab.items()))))
print()

# scaled integer coefficient arrays for fast summation
SCALE = 1
for p in POLY.values():
    for c in p.values(): pass
def arr(a, k, b, k2, maxd):
    p = Ppoly(a, k, b, k2)
    return [p.get(d, 0) for d in range(maxd + 1)]

def ptype(pi):
    t = [pi[q] for q in terms]; m = {}; out = []
    for a in t:
        if a not in m: m[a] = len(m)
        out.append(m[a])
    return tuple(out)

def acyc(n, edges, mask):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = f(u), f(v)
            if a == b: return False
            par[a] = b
    return True
def lab_of(n, edges, mask):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = f(u), f(v)
            if a != b: par[a] = b
    lab = {}; out = []
    for v in range(n):
        r = f(v)
        if r not in lab: lab[r] = len(lab)
        out.append(lab[r])
    return out

def analyse(n, edges):
    """returns (coeff array of sum K W, double-forest signed count, class contributions at d=2n-m)"""
    m = len(edges); full = (1 << m) - 1
    P_ = partitions_of(n)
    sig = []
    for pi in P_:
        fi = 0
        for t, (u, v) in enumerate(edges):
            if pi[u] == pi[v]: fi |= 1 << t
        sig.append((TP.index(ptype(pi)), nblocks(pi), fi))
    maxd = 2 * n
    coef = [0] * (maxd + 1)
    clsc = {}
    for (a1, k1, f1) in sig:
        for (a2, k2, f2) in sig:
            if f1 | f2 != full: continue
            w = 1 << bin(f1 & f2).count("1")
            pa = arr(a1, k1, a2, k2, maxd)
            for d, c in enumerate(pa):
                if c: coef[d] += w * c
            key = (min(lvl(a1), lvl(a2)), max(lvl(a1), lvl(a2)), a1 == a2)
            clsc[key] = clsc.get(key, 0) + w * pa[2 * n - m]
    df = 0
    for mask in range(1 << m):
        if not acyc(n, edges, mask) or not acyc(n, edges, full ^ mask): continue
        key = (TP.index(ptype(lab_of(n, edges, mask))), TP.index(ptype(lab_of(n, edges, full ^ mask))))
        if key in SGN: df += SGN[key]
    return coef, df, clsc

# common denominator check
gcds = set()
for p in POLY.values():
    for c in p.values(): gcds.add(c.denominator)
print("coefficient denominators seen:", sorted(gcds))

random.seed(424242)
print()
print("(2)+(3) for every m: [z^{2n-m}] sum K W  vs  signed double-forest count; order of the polynomial")
bad = []
for n in (5, 6, 7):
    for m in range(n, 2 * n - 2):
        edges = []
        tries = 0
        while len(edges) < m and tries < 10000:
            tries += 1
            u = random.randrange(n); v = random.randrange(n)
            if u != v and tuple(sorted((u, v))) not in [tuple(sorted(e)) for e in edges]: edges.append((u, v))
        if len(edges) < m: continue
        coef, df, clsc = analyse(n, edges)
        d0 = 2 * n - m
        ok = coef[d0] == df
        if not ok: bad.append((n, m, edges, coef[d0], df))
        order = min([d for d in range(len(coef)) if coef[d]] or [-1])
        print("  n=%d m=%d (2n-m=%d)  [z^%d]=%3d  Delta_DF=%3d  match=%-5s  order=%d  gap=%s" % (n, m, d0, d0, coef[d0], df, ok, order, order - d0))
print()
print("MISMATCHES:", bad if bad else "none")
