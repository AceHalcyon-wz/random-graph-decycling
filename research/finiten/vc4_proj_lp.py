"""R1946: VC-4 four-projection observation + decomposition no-go.
(1) On random VC-4 graphs (cover {0,1,2,3}), all four 3-terminal projections satisfy Delta >= 0.
(2) LP: for the addition of a vertex attached to S subset of the 4-cover, the difference
    Q(pi_012 M_S v) - Q(pi_012 v) is NOT representable as sum_a alpha_a(t) Q(pi_a v) + orthant-nonneg
    for any multi-attachment S (only single attachments are feasible, already covered by R1938-A).
"""
import sys, itertools, random
import numpy as np
import sympy as sp
from scipy.optimize import linprog
sys.path.insert(0, 'research/finiten')
from type_engine import delta_poly

t = sp.symbols('t')

def dp(n, edges, terms):
    return [int(x) for x in delta_poly(n, edges, *terms)[0]]

def nonneg(a): return all(c >= 0 for c in a)

def observation(trials=300, seed=41):
    rng = random.Random(seed)
    bad = [0, 0, 0, 0]; tot = 0
    for _ in range(trials):
        k = rng.randint(0, 3); n = 4 + k
        edges = []
        subs = [(0,), (1,), (2,), (3,), (0,1), (0,2), (0,3), (1,2), (1,3), (2,3),
                (0,1,2), (0,1,3), (0,2,3), (1,2,3), (0,1,2,3)]
        for z in range(4, n):
            for s in rng.choice(subs): edges.append((s, z))
        for a, b in itertools.combinations(range(4), 2):
            if rng.random() < 0.5: edges.append((a, b))
        if not edges or len(edges) > 11: continue
        tot += 1
        for i, T in enumerate([(0,1,2), (0,1,3), (0,2,3), (1,2,3)]):
            if not nonneg(dp(n, edges, T)): bad[i] += 1
    print('VC-4 graphs', tot, 'projection failures', bad)

def parts_of(k):
    out = []
    def rec(i, b):
        if i == k: out.append(tuple(b)); return
        for x in range(max(b) + 2 if b else 1): rec(i + 1, b + [x])
    rec(0, []); return out

P4 = parts_of(4); IDX4 = {p: i for i, p in enumerate(P4)}
P3 = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]; IDX3 = {p: i for i, p in enumerate(P3)}

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def indep(part, T): return len({part[s] for s in T}) == len(T)

def joinp(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(len(part))))

def J4(T):
    M = sp.zeros(15, 15)
    for pj, p in enumerate(P4):
        if indep(p, T): M[IDX4[joinp(p, T)], pj] += 1
    return M

def M4(S):
    M = sp.zeros(15, 15)
    for k in range(len(S) + 1):
        for T in itertools.combinations(sorted(S), k):
            M = M + t ** k * J4(T)
    return M

def proj_map(triple):
    Pm = sp.zeros(5, 15)
    for i, p in enumerate(P4):
        sub = tuple(p[j] for j in triple)
        Pm[IDX3[canon(sub)], i] += 1
    return Pm

def lp_no_go():
    TRIS = [(0,1,2), (0,1,3), (0,2,3), (1,2,3)]
    PM = [proj_map(T) for T in TRIS]
    vs = sp.symbols('v0:15')
    v = sp.Matrix(15, 1, list(vs))
    def Q(c):
        a, b, bp, e, d = c
        return sp.expand((b + e) * (bp + e) - a * (d - e))
    Qs = [Q(list(Pm * v)) for Pm in PM]
    def coeff_slices(expr):
        Pq = sp.Poly(sp.expand(expr), t); out = {}
        for mon, co in zip(Pq.monoms(), Pq.coeffs()):
            d = mon[0]
            pl = sp.Poly(sp.expand(co), *vs)
            for mm, cc in zip(pl.monoms(), pl.coeffs()):
                out.setdefault(d, {})[mm] = out.setdefault(d, {}).get(mm, 0) + int(cc)
            out.setdefault(d, {})
        return out
    for S in [(0,), (3,), (0,3), (2,3), (0,1,3), (0,2,3), (0,1,2,3), (1,2,3)]:
        M = M4(S)
        Dq = sp.expand(Q(list(PM[0] * M * v)) - Qs[0])
        maxdeg = sp.Poly(Dq, t).degree()
        nalpha = 4 * (maxdeg + 1)
        rows = []; rhs = []
        sd = coeff_slices(Dq)
        sq = [coeff_slices(q) for q in Qs]
        for d in range(maxdeg + 1):
            keys = set(sd.get(d, {}))
            for q_ in sq: keys |= set(q_.get(d, {}))
            for m in keys:
                row = np.zeros(nalpha); r = sd.get(d, {}).get(m, 0)
                for ai in range(4):
                    for kk in range(maxdeg + 1):
                        if d - kk >= 0:
                            row[ai * (maxdeg + 1) + kk] = -sq[ai].get(d - kk, {}).get(m, 0)
                rows.append(row); rhs.append(-r)
        res = linprog(c=np.zeros(nalpha), A_ub=np.array(rows), b_ub=np.array(rhs, dtype=float),
                      bounds=[(None, None)] * nalpha, method='highs')
        print('S=%s four-projection LP feasible=%s' % (S, res.status == 0))

if __name__ == '__main__':
    observation()
    lp_no_go()
