import sympy as sp
import numpy as np, json
from scipy.optimize import linprog

A, B, Bp, E, D, t = sp.symbols('A B Bp E D t')
vars_ = [A, B, Bp, E, D]

PARTS = [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]
IDX = {p:i for i,p in enumerate(PARTS)}
def canon(p):
    d={}; out=[]
    for x in p:
        if x not in d: d[x]=len(d)
        out.append(d[x])
    return tuple(out)
def mat_for(S):
    M=[[sp.Integer(0)]*5 for _ in range(5)]
    M=[[sp.Integer(0) for _ in range(5)] for _ in range(5)]
    for pi,part in enumerate(PARTS):
        for Tmask in range(8):
            T=[k for k in range(3) if (Tmask>>k)&1]
            if any(k not in S for k in T): continue
            blocks=[part[k] for k in T]
            if len(blocks)!=len(set(blocks)): continue
            rep=part[T[0]] if T else None
            newp=list(part)
            for k in T: newp=[rep if x==part[k] else x for x in newp]
            q=IDX[canon(tuple(newp))]
            M[pi][q]+=t**len(T)
    return sp.Matrix(M)

def Q(v):
    return sp.expand(v[1]*v[2] + v[1]*v[3] + v[2]*v[3] + v[3]**2 + v[0]*v[3] - v[0]*v[4])

c = sp.Matrix(vars_)
Delta = Q(list(c))

def poly_dict(p, nmax=None):
    p = sp.expand(p)
    P = sp.Poly(p, *vars_, t)
    d = {}
    for mono, coef in P.terms():
        mono_v = mono[:5]; kt = mono[5]
        d[(mono_v, kt)] = int(coef)
    return d

def L_state(S):
    """Delta_S(c) = Q(c M_S) - Q(c), as quadratic form in c"""
    M = mat_for(S)
    v = (c.T * M).T
    return sp.expand(Q(list(v)) - Delta)

dD = poly_dict(Delta)
print('Delta dict size', len(dD), flush=True)

deg_grid = 6
res = {}
for S in [(0,1),(1,2),(0,2),(0,1,2)]:
    dS = poly_dict(L_state(S))
    monos = set()
    for (m, k) in dS: monos.add(m)
    for (m, k) in dD: monos.add(m)
    monos = sorted(monos)
    # LP: lambda_k >= 0 for k=0..deg_grid; constraints for each (mono, j) up to maxdeg
    maxdeg = max([k for (_, k) in dS] + [k for (_, k) in dD] + [0]) + deg_grid
    # objective: minimize sum of slacks? use feasibility with small objective
    nlam = deg_grid + 1
    A_ub = []; b_ub = []
    rows = 0
    for m in monos:
        for j in range(maxdeg + 1):
            # - sum_k lam_k * dD[(m, j-k)] <= dS[(m,j)]
            row = [0.0] * nlam
            found = False
            for k in range(nlam):
                key = (m, j - k)
                if key in dD:
                    row[k] = -dD[key]
                    found = True
            if not found:
                # no lambda contribution: require dS[(m,j)] >= 0
                if dS.get((m, j), 0) < 0:
                    row = None
                else:
                    continue
            if row is None:
                A_ub.append([0.0]*nlam); b_ub.append(float(dS.get((m,j),0)))
            else:
                A_ub.append(row); b_ub.append(float(dS.get((m, j), 0)))
            rows += 1
    cobj = [1.0] * nlam
    r = linprog(cobj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                bounds=[(0, None)] * nlam, method='highs')
    res[str(S)] = {'status': r.status, 'success': bool(r.success), 'rows': rows,
                   'lam': None if not r.success else [round(x, 6) for x in r.x]}
    print(S, res[str(S)]['success'], res[str(S)]['lam'], flush=True)
json.dump(res, open('decycling_results/twin_lemma_lp.json','w'), indent=0)
