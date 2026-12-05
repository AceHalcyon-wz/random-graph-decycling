"""R1944 gates: VC-3 multigraphs (parallel edges allowed).
(1) symbolic: vertex/edge difference formulas with multiplicities m>=1 (m=1+s);
(2) engine: Delta coefficient-wise >=0 and (BL) Phi >=0 on random VC-3 multigraphs;
(3) base: terminal triples with multiplicities a,b,c <= 3."""
import sys, itertools, random
import numpy as np
import sympy as sp
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

t = sp.symbols('t')

def dp(n, edges):
    return [int(x) for x in delta_poly(n, edges, 0, 1, 2)[0]]

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def shift(a, k): return [0] * k + a

def nonneg(a): return all(c >= 0 for c in a)

def contract(n, edges, gi):
    a, b = edges[gi]
    mp = {x: x for x in range(n)}; mp[b] = a
    order = [x for x in range(n) if x != b]; idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == gi: continue
        x2, y2 = mp[x], mp[y]
        if x2 == y2: continue
        e2.append((idx[x2], idx[y2]))
    return len(order), e2

def symbolic():
    su, sv, sw = sp.symbols('s_u s_v s_w', nonnegative=True)
    mu, mv, mw = 1 + su, 1 + sv, 1 + sw
    A, B, Bp, E, D = sp.symbols('A B Bp E D')
    PARTS = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
    IDX = {p:i for i,p in enumerate(PARTS)}
    def canon(p):
        m = {}; o = []
        for x in p:
            if x not in m: m[x] = len(m)
            o.append(m[x])
        return tuple(o)
    def join(part, T):
        if len(T) <= 1: return tuple(part)
        labs = {part[s] for s in T}; lab = part[min(T)]
        return canon(tuple(lab if part[i] in labs else part[i] for i in range(3)))
    def indep(part, T): return len({part[s] for s in T}) == len(T)
    def J(T):
        M = sp.zeros(5,5)
        for pi, p in enumerate(PARTS):
            if indep(p, T): M[IDX[join(p,T)], pi] += 1
        return M
    def Mw(S, mp):
        M = sp.zeros(5,5)
        for k in range(len(S)+1):
            for T in itertools.combinations(sorted(S), k):
                w = sp.Integer(1)
                for s in T: w *= mp[s] * t
                M = M + w * J(T)
        return M
    def Q(c):
        a, b, bp, e, d = c
        return sp.expand((b + e) * (bp + e) - a * (d - e))
    vec = sp.Matrix(5,1,[A,B,Bp,E,D])
    Qc = Q(list(vec))
    mp = {0: mu, 1: mv, 2: mw}
    def slots_neg(expr):
        P = sp.Poly(sp.expand(expr), t); bad = []
        for mon, co in zip(P.monoms(), P.coeffs()):
            pl = sp.Poly(sp.expand(co), A, B, Bp, E, D, su, sv, sw)
            if any(cf < 0 for cf in pl.coeffs()): bad.append(mon)
        return bad
    ok = 0; tot = 0
    for S, K in [((0,), mu), ((0,1), mu+mv), ((0,2), mu+mw), ((0,1,2), mu+mv+mw)]:
        Dq = sp.expand(Q(list(Mw(S, mp) * vec)) - Qc)
        R = sp.expand(Dq - t * K * (2 + K * t) * Qc)
        tot += 1
        if not slots_neg(R): ok += 1
    print('vertex-difference decompositions:', ok, '/', tot)
    ok2 = 0; tot2 = 0
    for S in [(0,), (0,1), (0,2), (0,1,2)]:
        for rem in S:
            mp2 = dict(mp); mp2[rem] = mp[rem] - 1
            Dq = sp.expand(Q(list(Mw(S, mp) * vec)) - Q(list(Mw(S, mp2) * vec)))
            K = sum(mp[s] for s in S)
            R = sp.expand(Dq - t * ((2 * K - 1) * t + 2) * Qc)
            tot2 += 1
            if not slots_neg(R): ok2 += 1
    print('edge-difference decompositions:', ok2, '/', tot2)

def gates(trials=250, seed=23):
    rng = random.Random(seed)
    bad = tot = bad2 = tot2 = 0
    for _ in range(trials):
        k = rng.randint(1, 3); n = 3 + k
        subs = [(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
        edges = []
        for z in range(3, n):
            S = rng.choice(subs)
            for s in S:
                for _ in range(rng.choice([1,1,1,2,3])):
                    edges.append((s, z))
        for a, b in [(0,1),(1,2),(0,2)]:
            if rng.random() < 0.3:
                for _ in range(rng.choice([1,1,2])): edges.append((a, b))
        if not edges or len(edges) > 11: continue
        d = dp(n, edges); tot += 1
        if not nonneg(d): bad += 1
        cand = [i for i, (a, b) in enumerate(edges) if (a < 3) != (b < 3)]
        if not cand: continue
        gi = rng.choice(cand); a, b = edges[gi]
        n2, e2 = contract(n, edges, gi)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        dH = dp(n, edges); dHg = dp(n, e3); dHq = dp(n2, e2)
        S = psub(padd(dH, shift(dHq, 2)), dHg)
        if S[0] != 0: continue
        tot2 += 1
        if not nonneg(S[1:]): bad2 += 1
    print('multigraph Delta>=0:', tot - bad, '/', tot)
    print('multigraph (BL):', tot2 - bad2, '/', tot2)

def base():
    bad = 0; tot = 0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                edges = [(0,1)]*a + [(1,2)]*b + [(0,2)]*c
                if not edges: continue
                d = dp(3, edges); tot += 1
                if not nonneg(d): bad += 1; print('BASE NEG', a, b, c, d)
    print('terminal-triple multigraph base:', tot - bad, '/', tot)

if __name__ == '__main__':
    symbolic()
    gates()
    base()
