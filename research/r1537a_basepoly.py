# -*- coding: utf-8 -*-
"""Base-family R(s) as a polynomial in the six pair-weights s_p (4 terminals).
Forest on 4 vertices: at most one edge per pair-type; weight s_p per chosen edge.
Z_pi = sum over simple forests S with terminal partition pi."""
import itertools, sympy as sp

TERMS = (0,1,2,3)
PAIRS = list(itertools.combinations(TERMS,2))  # 6 pairs, index 0..5
S = sp.symbols('s0:6')

def forests():
    """all subsets of pairs that are acyclic; returns list of (set of pair idx, partition tuple)."""
    out = []
    for mask in range(1<<6):
        idxs = [i for i in range(6) if mask>>i & 1]
        # union-find
        p = {v:v for v in TERMS}
        def find(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        ok = True
        for i in idxs:
            a,b = PAIRS[i]
            ra,rb = find(a),find(b)
            if ra==rb: ok=False; break
            p[ra]=rb
        if not ok: continue
        comp = {v:find(v) for v in TERMS}
        mp={}; part=[]
        for v in TERMS:
            c=comp[v]
            if c not in mp: mp[c]=len(mp)
            part.append(mp[c])
        out.append((idxs, tuple(part)))
    return out

F = forests()
print('num acyclic pair-sets', len(F))
Zpi = {}
for idxs, part in F:
    w = sp.prod([S[i] for i in idxs]) if idxs else sp.Integer(1)
    Zpi[part] = Zpi.get(part, 0) + w

print('partitions found:', len(Zpi))
for k,v in sorted(Zpi.items(), key=lambda x: (len(str(x[0])), x[0])):
    print('  ', k, '=', sp.expand(v))

Z = sp.expand(sum(Zpi.values()))
ZnotX = sp.expand(sum(v for k,v in Zpi.items() if k[0]!=k[1]))
ZnotY = sp.expand(sum(v for k,v in Zpi.items() if k[2]!=k[3]))
ZBAD  = sp.expand(sum(v for k,v in Zpi.items() if k[0]!=k[1] and k[2]!=k[3]
                      and not (k[0]==k[2] and k[1]==k[3]) and not (k[0]==k[3] and k[1]==k[2])))
ZD1 = sp.expand(sum(v for k,v in Zpi.items() if k[0]==k[2] and k[1]==k[3] and k[0]!=k[1]))
ZD2 = sp.expand(sum(v for k,v in Zpi.items() if k[0]==k[3] and k[1]==k[2] and k[0]!=k[1]))
X = sp.expand(ZD1-ZD2)
N = sp.expand(ZnotX*ZnotY - Z*ZBAD)
R = sp.expand(N - X*X)
print()
print('X =', X)
print('N =', N)
print('R =', sp.factor(R))
print('R expanded =', R)
poly = sp.Poly(R, *S)
coeffs = poly.terms()
print('num monomials', len(coeffs), 'all coefficients positive:', all(c>0 for (m,),c in [((m,),c) for m,c in poly.terms()]))
neg = [(m,c) for m,c in poly.terms() if c<0]
print('negative coeffs', neg)
print('support degrees per var:', [max([m[i] for (m,),c in [((m,),c) for m,c in poly.terms()]]) for i in range(6)])
