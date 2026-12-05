"""R1946 supplementary LP: generators = 4 projections + 3 merge-maps (z into u/v/w),
alpha >= 0. Only empty and single attachments are simultaneously feasible for all four projections.
Rebuilds the state maps (see vc4_proj_lp.py for the projection-only case)."""
import itertools
import numpy as np, sympy as sp
from scipy.optimize import linprog

t = sp.symbols('t')

def parts_of(k):
    out = []
    def rec(i, b):
        if i == k: out.append(tuple(b)); return
        for x in range(max(b)+2 if b else 1): rec(i+1, b+[x])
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
    M = sp.zeros(15,15)
    for pj, p in enumerate(P4):
        if indep(p, T): M[IDX4[joinp(p,T)], pj] += 1
    return M

def M4(S):
    M = sp.zeros(15,15)
    for k in range(len(S)+1):
        for T in itertools.combinations(sorted(S), k):
            M = M + t**k * J4(T)
    return M

def proj_map(triple):
    Pm = sp.zeros(5,15)
    for i, p in enumerate(P4):
        sub = tuple(p[j] for j in triple)
        Pm[IDX3[canon(sub)], i] += 1
    return Pm

def merge_map(keep, gone):
    labels = [x for x in range(4) if x != gone]
    Pm = sp.zeros(5,15)
    for i, p in enumerate(P4):
        par = list(range(4))
        def find(a):
            while par[a] != a: par[a] = par[par[a]]; a = par[a]
            return a
        ra, rb = find(keep), find(gone)
        if ra != rb: par[rb] = ra
        blocks = {}; sub = []
        for lab in labels:
            r = find(lab)
            if r not in blocks: blocks[r] = len(blocks)
            sub.append(blocks[r])
        Pm[IDX3[canon(tuple(sub))], i] += 1
    return Pm

TRIS = [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]
PM = [proj_map(T) for T in TRIS]
MERGES = [merge_map(keep, gone) for (keep, gone) in [(2,3),(0,3),(1,3)]]
vs = sp.symbols('v0:15')
v = sp.Matrix(15,1,list(vs))

def Q(c):
    a, b, bp, e, d = c
    return sp.expand((b+e)*(bp+e) - a*(d-e))

Qproj = [Q(list(Pm*v)) for Pm in PM]
Qmer = [Q(list(Mm*v)) for Mm in MERGES]
GEN = Qproj + Qmer

def coeff_slices(expr):
    Pq = sp.Poly(sp.expand(expr), t); out = {}
    for mon, co in zip(Pq.monoms(), Pq.coeffs()):
        d = mon[0]
        pl = sp.Poly(sp.expand(co), *vs)
        for mm, cc in zip(pl.monoms(), pl.coeffs()):
            out.setdefault(d, {})[mm] = out.setdefault(d, {}).get(mm, 0) + int(cc)
        out.setdefault(d, {})
    return out

def feasible(S, a):
    Dq = sp.expand(Q(list(PM[a]*M4(S)*v)) - Qproj[a])
    if Dq == 0: return True
    deg = sp.Poly(Dq, t).degree()
    maxdeg = int(deg) if deg != sp.S.NegativeInfinity else 0
    ng = len(GEN); nalpha = ng*(maxdeg+1)
    sd = coeff_slices(Dq); sg = [coeff_slices(g) for g in GEN]
    rows = []; rhs = []
    for d in range(maxdeg+1):
        keys = set(sd.get(d, {}))
        for g_ in sg: keys |= set(g_.get(d, {}))
        for m in keys:
            row = np.zeros(nalpha); r = sd.get(d, {}).get(m, 0)
            for gi in range(ng):
                for kk in range(maxdeg+1):
                    if d-kk >= 0:
                        row[gi*(maxdeg+1)+kk] = -sg[gi].get(d-kk, {}).get(m, 0)
            rows.append(row); rhs.append(-r)
    res = linprog(c=np.zeros(nalpha), A_ub=np.array(rows), b_ub=np.array(rhs, dtype=float),
                  bounds=[(0, None)]*nalpha, method='highs')
    return res.status == 0

if __name__ == '__main__':
    ALL = [(), (0,), (1,), (2,), (3,), (0,1), (0,2), (0,3), (1,2), (1,3), (2,3),
           (0,1,2), (0,1,3), (0,2,3), (1,2,3), (0,1,2,3)]
    for S in ALL:
        print('S', S, 'feasible per projection:', [feasible(S, a) for a in range(4)])
