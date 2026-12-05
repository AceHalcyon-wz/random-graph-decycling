# -*- coding: utf-8 -*-
"""R1576p-i: exact class coefficient tables C_X(k,k') = [z^4] sum_{pairs in class X} P(a,k;a',k'),
plus the minimal-order (vanishing order) check: every reduced kernel has z-order >= 4."""
import json
import sympy as sp
Z = sp.Symbol('z')
TP = [(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAMES = ['I','T1','T2','P','S']
SGN0 = {(4,0): 1, (3,1): -1, (3,2): -1, (1,2): -1}
def mobius3(pi, tau):
    if any(pi[i] == pi[j] and tau[i] != tau[j] for i in range(3) for j in range(3)): return 0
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
K = [[sum(s * mobius3(TP[a], TP[r]) * mobius3(TP[b], TP[c]) for (a,b),s in SGN0.items()) for c in range(5)] for r in range(5)]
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
def lvl(a): return len(set(TP[a]))
CLASS = {}
for a in range(5):
    for b in range(5):
        if sp.simplify(Gt[a][b]) != 0:
            CLASS.setdefault((min(lvl(a), lvl(b)), max(lvl(a), lvl(b)), a == b), []).append((a, b))
def Ppoly(a, k, b, k2):
    P = sp.cancel(sp.expand(falling(k) * falling(k2) * Gt[a][b]))
    num, den = sp.fraction(sp.together(P))
    assert den.is_number, ((a,k,b,k2), den)
    return sp.Poly(sp.expand(sp.cancel(num / den)), Z)
MAXX = 8
print("class : [z^4] coefficient table  (k,k') -> value, exact rationals")
out = {"classes": {}}
minord = {}
for key, lst in sorted(CLASS.items()):
    tab = {}
    for k in range(1, MAXX + 1):
        for k2 in range(1, MAXX + 1):
            tot = sp.Integer(0); mo = 10**6
            for a, b in lst:
                if k < lvl(a) or k2 < lvl(b): continue
                P = Ppoly(a, k, b, k2)
                d = P.degree()
                if P != 0:
                    mo = min(mo, min(int(mon[0]) for mon, c in P.terms() if c != 0))
                else: mo = min(mo, 10**6)
                c = P.coeff_monomial(Z**4) if d >= 4 else 0
                tot += sp.Rational(c)
            minord[key] = min(minord.get(key, 10**6), mo)
            if tot != 0: tab["%d,%d" % (k, k2)] = str(tot)
    out["classes"]["%s" % (key,)] = tab
    print("  class %-12s  order>=%d  nonzero [z^4] entries: %d" % (key, minord[key], len(tab)))
    print("      ", tab)
# global minimal order of any reduced kernel
gmin = 10**6
for a in range(5):
    for b in range(5):
        for k in range(max(1, lvl(a)), MAXX + 1):
            for k2 in range(max(1, lvl(b)), MAXX + 1):
                P = Ppoly(a, k, b, k2)
                if P != 0: gmin = min(gmin, min(int(mon[0]) for mon, c in P.terms() if c != 0))
print("minimal z-order over ALL reduced kernels P(a,k;a',k'), 1<=k,k'<=%d :" % MAXX, gmin)
out["min_order"] = gmin
json.dump(out, open("research/r1576p_class_tables.json", "w"), indent=1)
print("written research/r1576p_class_tables.json")
