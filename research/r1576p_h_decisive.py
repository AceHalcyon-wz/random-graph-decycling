# -*- coding: utf-8 -*-
"""R1576p-h: decisive comparison of four quantities on small graphs.
 (a) A1 = sum_{masks} sgn x^{cA}y^{cB} evaluated at x=y=1  ( = sum_{alpha,beta} sgn V(alpha,beta;1,1) )
 (b) coeff = [z^{2n-m}] sum_{rho,sigma} K(rho,sigma) W_{z,z}(rho,sigma)
 (c) DF = signed count of double forests (both A and complement acyclic), symmetric sign
 (d) red = type-reduced sum at degree 2n-m   (independent implementation, Lemma G closed form)
The decisive comparison is (c) vs (b) and (c) vs (d); (a) is the definitional Delta of R1576-B.
"""
import itertools, random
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
SGN0 = {(4,0): 1, (3,1): -1, (3,2): -1, (1,2): -1}
def sgn(ta, tb): return SGN0.get((ta, tb), 0) + SGN0.get((tb, ta), 0)
terms = (0,1,2)
K = [[sum(sgn(*p) * mobius(TP[p[0]], TP[r]) * mobius(TP[p[1]], TP[c]) for p in [(4,0),(3,1),(3,2),(1,2)]) for c in range(5)] for r in range(5)]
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
def ptype(pi):
    t = [pi[q] for q in terms]; m = {}; out = []
    for a in t:
        if a not in m: m[a] = len(m)
        out.append(m[a])
    return tuple(out)
def tpidx(pi): return TP.index(ptype(pi))
_POLY = {}
def pcoefpoly(a, k, b, k2):
    key = (a, k, b, k2)
    if key not in _POLY:
        P = sp.cancel(sp.expand(falling(k) * falling(k2) * Gt[a][b]))
        num, den = sp.fraction(sp.together(P))
        assert den.is_number, (key, den)
        Pn = sp.Poly(sp.expand(sp.cancel(num / den)), Z)
        _POLY[key] = {int(mon[0]): sp.Rational(c) for mon, c in Pn.terms()}
    return _POLY[key]
def comps(n, edges, mask):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    acyc = True
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = f(u), f(v)
            if a == b: acyc = False
            else: par[a] = b
    lab = {}; out = []
    for v in range(n):
        r = f(v)
        if r not in lab: lab[r] = len(lab)
        out.append(lab[r])
    return out, acyc

def quantities(n, edges):
    m = len(edges); full = (1 << m) - 1; d0 = 2 * n - m
    a1 = 0; coeff = 0; df = 0
    # (a),(b),(c) by direct mask enumeration; (b) needs c_A+c_B
    for mask in range(1 << m):
        la, okA = comps(n, edges, mask)
        lb, okB = comps(n, edges, full ^ mask)
        ta, tb = tpidx(la), tpidx(lb)
        s = sgn(ta, tb)
        if s == 0: continue
        a1 += s
        if okA and okB: df += s
    # (b) via raw Mobius g (independent of Lemma G)
    P_ = partitions_of(n)
    g = [[None] * len(P_) for _ in range(5)]
    for ri in range(5):
        for i, pi in enumerate(P_):
            g[ri][i] = sp.expand(sum(mobius(pi, tau) * Z ** nblocks(tau) for tau in P_ if coarsens_t(TP[ri], tau)))
    tot = sp.Integer(0)
    for i, pi in enumerate(P_):
        fi = 0
        for t, (u, v) in enumerate(edges):
            if pi[u] == pi[v]: fi |= 1 << t
        for j, sg in enumerate(P_):
            fj = 0
            for t, (u, v) in enumerate(edges):
                if sg[u] == sg[v]: fj |= 1 << t
            if fi | fj != full: continue
            tot += (1 << bin(fi & fj).count("1")) * sum(K[r][s] * g[r][i] * g[s][j] for r in range(5) for s in range(5))
    tot = sp.expand(tot)
    Pt = sp.Poly(sp.expand(sp.cancel(tot)) if tot != 0 else sp.Integer(0), Z) if tot != 0 else None
    coeff = int(Pt.coeff_monomial(Z**d0)) if (Pt is not None and Pt.degree() >= d0) else 0
    a1z1 = int(sp.expand(tot).subs(Z, 1)) if tot != 0 else 0
    # (d) reduced
    sig = []
    for pi in P_:
        fi = 0
        for t, (u, v) in enumerate(edges):
            if pi[u] == pi[v]: fi |= 1 << t
        sig.append((tpidx(pi), nblocks(pi), fi))
    red = sp.Integer(0)
    for (b1, k1, f1) in sig:
        for (b2, k2, f2) in sig:
            if f1 | f2 != full: continue
            red += (1 << bin(f1 & f2).count("1")) * pcoefpoly(b1, k1, b2, k2).get(d0, sp.Integer(0))
    return dict(n=n, m=m, edges=edges, A1=a1, A1_at_z1=a1z1, coeff=coeff, DF=df, red=red,
                poly=(str(sp.factor(tot)) if tot != 0 else "0"), match_cd=(coeff == df), match_cr=(coeff == red))

random.seed(11)
rows = []
for n in (5, 6):
    for m in (n - 1, n, n + 1, 2 * n - 4, 2 * n - 2):
        if m > n * (n - 1) // 2: continue
        edges = []
        while len(edges) < m:
            u = random.randrange(n); v = random.randrange(n)
            if u != v and tuple(sorted((u, v))) not in [tuple(sorted(e)) for e in edges]: edges.append((u, v))
        rows.append(quantities(n, edges))
for r in rows:
    print("n=%d m=%d edges=%-58s d0=%d" % (r['n'], r['m'], str(r['edges'])[:56], 2*r['n']-r['m']))
    print("    poly(K.W) = %-22s  A1=%3d  [z^d0]=%4d  DF=%4d  red=%4d   c==d:%s c==r:%s" % (r['poly'], r['A1'], r['coeff'], r['DF'], r['red'], r['match_cd'], r['match_cr']))
print()
print("SUMMARY: A1 vs [z^d0]:", [(r['n'], r['m'], r['A1'], r['coeff']) for r in rows])
