# -*- coding: utf-8 -*-
"""R2340 probe: generating-function certificate Bcal(z) with INDEPENDENT
star multiplicities for U = single edge and path P2 (all alpha at once)."""
import json, os, sys, time
import sympy as sp
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE,'..','r2331'))
from base_edge_verify import star as star_poly, t as tv
from A_sum_general import fam_data, is_forest
z=sp.symbols('z0 z1 z2')

def all_forests(U,n):
    return [frozenset(i for i in range(len(U)) if (mask>>i)&1)
            for mask in range(1<<len(U))
            if is_forest(frozenset(i for i in range(len(U)) if (mask>>i)&1),U,n)]

def zmon(F):
    p=sp.Integer(1)
    for i in F: p*=z[i]
    return p

def build(U,n,MULTS):
    FS=all_forests(U,n); gens=[sp.Integer(0)]*6
    for F in FS:
        d=fam_data(F,U,n,MULTS)
        vals=[d[1],d[2],d[3],d[0],d[4],d[5]]
        for j in range(6): gens[j]+=zmon(F)*vals[j]
    return [sp.expand(g) for g in gens]

def run(name,U,n):
    MULTS=[sp.symbols('m%d_0 m%d_1 m%d_2'%(v,v,v)) for v in range(n)]
    syms=[s for tup in MULTS for s in tup]+[tv]
    t0=time.time()
    A,B,G,C,E,D=build(U,n,MULTS)
    Bc=sp.expand(A*B+A*G+B*G+G**2+C*G-C*E-C*D)
    py=sp.Poly(Bc,*(z[:len(U)]))
    bad=0; total=0; worst=None
    for mon,coeff in py.terms():
        coeff=sp.expand(coeff)
        if coeff==0: continue
        total+=1
        vals=[int(x) for x in sp.Poly(coeff,*syms).coeffs()]
        mn=min(vals)
        if mn<0:
            bad+=1
            if worst is None or mn<worst[1]: worst=(mon,mn)
    rep={'n_terms':total,'negative':bad,'worst':str(worst),'seconds':time.time()-t0}
    print(name,rep,flush=True)
    return rep

def main():
    out={'sympy':sp.__version__}
    out['P1']=run('P1',[(0,1)],2)
    out['P2']=run('P2',[(0,1),(1,2)],3)
    json.dump(out,open(os.path.join(HERE,'genfunc_indep.json'),'w'),ensure_ascii=False,indent=1)
if __name__=='__main__': main()
