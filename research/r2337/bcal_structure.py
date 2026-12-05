# -*- coding: utf-8 -*-
"""R2340 note: sign structure of the Bcal determinant pieces on P2 with
independent multiplicities."""
import json, os, sys
import sympy as sp
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE,'..','r2331'))
from base_edge_verify import t as tv
from A_sum_general import fam_data, is_forest
z=sp.symbols('z0 z1 z2')

def forests(U,n):
    return [frozenset(i for i in range(len(U)) if (m>>i)&1) for m in range(1<<len(U))
            if is_forest(frozenset(i for i in range(len(U)) if (m>>i)&1),U,n)]

def build(U,n,M):
    FS=forests(U,n); G=[sp.Integer(0)]*6
    for F in FS:
        w=sp.Integer(1)
        for i in F: w*=z[i]
        d=fam_data(F,U,n,M); vals=[d[1],d[2],d[3],d[0],d[4],d[5]]
        for j in range(6): G[j]+=w*vals[j]
    return [sp.expand(g) for g in G]

U=[(0,1),(1,2)]; n=3
M=[sp.symbols('m%d_0 m%d_1 m%d_2'%(v,v,v)) for v in range(n)]
Z=[s for tup in M for s in tup]+[tv]
A,B,Gg,C,E,D=build(U,n,M)
def stats(poly):
    py=sp.Poly(poly,*Z); cf=[int(x) for x in py.coeffs()]
    return {'n':len(cf),'min':min(cf),'max':max(cf),
            'nneg':sum(1 for x in cf if x<0),'npos':sum(1 for x in cf if x>0)}
out={'E_plus_D_minus_G':stats(sp.expand(E+D-Gg)),
     'C':stats(C), 'A_plus_G':stats(sp.expand(A+Gg)),
     'C_minus_A_plus_G':stats(sp.expand(C-(A+Gg))),
     'Bcal':stats(sp.expand((A+Gg)*(B+Gg)-C*(E+D-Gg)))}
json.dump(out,open(os.path.join(HERE,'bcal_structure.json'),'w'),ensure_ascii=False,indent=1)
for k,v in out.items(): print(k,v,flush=True)
