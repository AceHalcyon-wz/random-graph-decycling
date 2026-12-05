# -*- coding: utf-8 -*-
"""R1576p-f: end-to-end verification of the K-collapse / type-class reduction of GAP-60 (Delta=0 at m=2n-4).

Reused conventions (NOT re-derived here): partition lattice + Mobius from research/r1576a_graded.py.
Everything else (K table, Lemma G closed form, type reduction, double-forest enumeration) is independent.
Checks:
  (A) K table, M=K+K^T, rank.
  (B) type-level kernel G(a,a') from u_rho vectors; Lemma G closed form vs brute Mobius (raw_W).
  (C) POLYNOMIAL identity:  sum_{rho,sigma} K W_{z,z}  ==  sum_{pi,pi'} w(pi,pi') * P(type,type;z)
      with P = (z)_k (z)_k' * G   (no 1/2 !).
  (D) END-TO-END: Delta := [z^{2n-m}] sum K W  ==  signed count of DOUBLE FORESTS (both A, complement
      acyclic)  ==  4-class type-reduced sum, for n=5,6,7 (m=2n-4), 4 random graphs each, seed 20251023.
  (E) writes research/r1576p_c_Ctable.json with the corrected (x2) coefficients.
"""
import json, random, sys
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
    for b, vs in bs.items():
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

# ---------- (A) K table ----------
K = [[sum(s * mobius(TP[a], TP[r]) * mobius(TP[b], TP[c]) for (a,b),s in SGN.items()) for c in range(5)] for r in range(5)]
M = [[K[r][c] + K[c][r] for c in range(5)] for r in range(5)]
print("K table (rows rho, cols sigma = I,T1,T2,P,S):")
for r in range(5): print("  %-3s %s" % (NAMES[r], K[r]))
print("M = K+K^T:")
for r in range(5): print("  %-3s %s" % (NAMES[r], M[r]))
print("rank(K) =", sp.Matrix(K).rank(), " rank(M) =", sp.Matrix(M).rank())
print("column sums K:", [sum(K[r][c] for r in range(5)) for c in range(5)])
terms8 = ["%s*W(%s,%s)" % (sp.Rational(M[r][c], 2), NAMES[r], NAMES[c]) for r in range(5) for c in range(5) if M[r][c] and r <= c]
print("8-term collapse  T(z) = " + " + ".join(terms8))
print()
Kt = [[sp.Rational(M[r][c], 2) for c in range(5)] for r in range(5)]

def coef(E, d):
    E = sp.expand(sp.cancel(E))
    num, den = sp.fraction(sp.together(E))
    assert den.is_number, den
    Pn = sp.Poly(sp.expand(num), Z)
    return sp.Rational(int(Pn.coeff_monomial(Z**d)) if Pn.degree() >= d else 0, int(den))

# ---------- (B) Lemma G ----------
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

# type vectors u_rho(a) = g_rho(pi)/h_1(k) ; computed with k=9 for genericity, then verified per (a,k)
def wvec(a): return [sp.cancel(hs(slev(a, r), 9) / hs(1, 9)) for r in range(5)]
Gt = [[sp.cancel(sum(wvec(a)[r] * Kt[r][c] * wvec(b)[c] for r in range(5) for c in range(5))) for b in range(5)] for a in range(5)]
print("G(a,a') table:")
for a in range(5): print("  %-3s %s" % (NAMES[a], [sp.simplify(Gt[a][b]) for b in range(5)]))
print()

def pnum_den(P):
    P = sp.cancel(sp.expand(P))
    num, den = sp.fraction(sp.together(P))
    assert den.is_number, den
    return sp.Poly(sp.expand(num), Z), sp.Integer(den)

def Ppoly(a, k, b, k2):  # = sum_{rho,sigma} Ks(rho,sigma) u_rho(a,k) u_sigma(b,k2) = (z)_k (z)_k' G(a,b)
    return sp.expand(falling(k) * falling(k2) * Gt[a][b])

_pcache = {}
def pcoeff(a, k, b, k2, deg=4):
    key = (a, k, b, k2, deg)
    if key not in _pcache: _pcache[key] = coef(Ppoly(a, k, b, k2), deg)
    return _pcache[key]

# brute Mobius g for the polynomial identity check
def raw_W(n, edges):
    P_ = partitions_of(n)
    g = [[None] * len(P_) for _ in TP]
    for ri in range(5):
        for i, pi in enumerate(P_):
            tot = sp.Integer(0)
            for tau in P_:
                mu = mobius(pi, tau)
                if mu == 0 or not coarsens_t(TP[ri], tau): continue
                tot += mu * Z ** nblocks(tau)
            g[ri][i] = sp.expand(tot)
    T = sp.Integer(0)
    for i, pi in enumerate(P_):
        for j, sg in enumerate(P_):
            f = 1; ok = True
            for (u, v) in edges:
                a = (pi[u] == pi[v]); b = (sg[u] == sg[v])
                if a and b: f *= 2
                elif a or b: pass
                else: ok = False; break
            if not ok: continue
            T += f * sum(K[r][s] * g[r][i] * g[s][j] for r in range(5) for s in range(5))
    return sp.expand(T)

def slev_from_tp(ri): return 1

def ptype(pi):
    t = [pi[q] for q in terms]; m = {}; out = []
    for a in t:
        if a not in m: m[a] = len(m)
        out.append(m[a])
    return tuple(out)

def redpoly(n, edges):
    P_ = partitions_of(n)
    ty = [TP.index(ptype(pi)) for pi in P_]; kk = [nblocks(pi) for pi in P_]
    tot = sp.Integer(0)
    for i, pi in enumerate(P_):
        fi = 0
        for t, (u, v) in enumerate(edges):
            if pi[u] == pi[v]: fi |= 1 << t
        for j, sg in enumerate(P_):
            fj = 0
            for t, (u, v) in enumerate(edges):
                if sg[u] == sg[v]: fj |= 1 << t
            if fi | fj != (1 << len(edges)) - 1: continue
            tot += (1 << bin(fi & fj).count("1")) * Ppoly(ty[i], kk[i], ty[j], kk[j])
    return sp.expand(tot)

# verify Lemma G itself against brute g (all pi, all rho)
print("Lemma G brute check:")
cnt = 0; bad = 0
for n in (5, 6):
    ed = [(u, v) for u in range(n) for v in range(u + 1, n)]
    P_ = partitions_of(n)
    for pi in P_:
        k = nblocks(pi); a = TP.index(ptype(pi))
        for r in range(5):
            brute = sum(mobius(pi, tau) * Z ** nblocks(tau) for tau in P_ if coarsens_t(TP[r], tau))
            cf = hs(slev(a, r), k)
            cnt += 1
            if sp.expand(brute - cf) != 0: bad += 1; print("   MISMATCH n=%d pi=%s r=%s" % (n, pi, NAMES[r]))
print("   checked %d, mismatches %d" % (cnt, bad))
print()

random.seed(7)
print("(C) polynomial identity sum_rho,sigma K W  ==  sum_pi,pi' w P :")
for n, m in ((5, 6), (6, 8)):
    edges = []
    while len(edges) < m:
        u = random.randrange(n); v = random.randrange(n)
        if u != v and tuple(sorted((u, v))) not in [tuple(sorted(e)) for e in edges]: edges.append((u, v))
    A = raw_W(n, edges); B = redpoly(n, edges)
    print("   n=%d edges=%s" % (n, edges))
    print("     raw   ", sp.factor(A))
    print("     reduced", sp.factor(B))
    print("     EQUAL:", sp.expand(A - B) == 0, "   [z^%d] both: %s / %s" % (2 * n - m, coef(A, 2*n-m), coef(B, 2*n-m)))
print()

# ---------- (D) end-to-end ----------
def acyclic_masks(n, edges, mask):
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

random.seed(20251023)
allok = True
gfail = []
for n in (5, 6, 7):
    m = 2 * n - 4
    P_ = partitions_of(n)
    ty = [TP.index(ptype(pi)) for pi in P_]; kk = [nblocks(pi) for pi in P_]
    for trial in range(4):
        edges = []
        while len(edges) < m:
            u = random.randrange(n); v = random.randrange(n)
            if u != v and tuple(sorted((u, v))) not in [tuple(sorted(e)) for e in edges]: edges.append((u, v))
        full = (1 << m) - 1
        sig = []
        for i, pi in enumerate(P_):
            fi = 0
            for t, (u, v) in enumerate(edges):
                if pi[u] == pi[v]: fi |= 1 << t
            sig.append((ty[i], kk[i], fi))
        red = sp.Integer(0)
        cls = {}
        for (a1, k1, f1) in sig:
            for (a2, k2, f2) in sig:
                if f1 | f2 != full: continue
                c = pcoeff(a1, k1, a2, k2, 2 * n - m)
                if c == 0: continue
                red += (1 << bin(f1 & f2).count("1")) * c
                key = (min(a1, a2), max(a1, a2), a1 == a2)
                cls[key] = cls.get(key, 0) + (1 << bin(f1 & f2).count("1")) * c
        df = 0
        for mask in range(1 << m):
            if not acyclic_masks(n, edges, mask): continue
            if not acyclic_masks(n, edges, full ^ mask): continue
            key = (TP.index(ptype(lab_of(n, edges, mask))), TP.index(ptype(lab_of(n, edges, full ^ mask))))
            if key in SGN: df += SGN[key]
        ok = sp.simplify(red - df) == 0
        allok = allok and ok
        if not ok: gfail.append((n, edges, df, red))
        nz = {NAMES[k[0]] + "-" + NAMES[k[1]] + ("" if k[0] != k[1] else "="): v for k, v in cls.items() if v != 0}
        print("  n=%d m=%d edges=%s  Delta_DF=%d  reduced=%s  match=%s  classes=%s" % (n, m, edges, df, sp.simplify(red), ok, nz))
print("ALL END-TO-END MATCH:", allok)
if gfail: print("FAILURES:", gfail)
