# -*- coding: utf-8 -*-
"""R2339: independent brute-force check of mixed-alpha coefficients
(path1 a2, path2 a21/a12/a22, triangle a211; zeros a221/a222)."""
import json, os, random, sys
import sympy as sp
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE,'..','r2331'))
import A_sum_general as AG
import pure_star_mtp as PS
tv=sp.symbols('t')

def bf(pure, U, alpha):
    n=len(pure); ne=len(U); edges=PS.build(pure,U,n)
    n_,a,b,c,e=PS.classes(edges,ne)
    Z=PS.add(n_,a,b,c,e); ZA=PS.add(n_,b,c); ZB=PS.add(n_,a,c)
    Tc=PS.sub(PS.mul(ZA,ZB),PS.mul(n_,Z))
    xm=sum(al*3**i for i,al in enumerate(alpha))
    out=sp.Integer(0)
    for (te,xmv),val in Tc.items():
        if xmv==xm: out+=int(val)*tv**te
    return sp.expand(out)

def check(name,n,U,alpha,seed,trials=4):
    rng=random.Random(seed)
    M=AG.build_mults(n,shared=False); val=AG.coefficient(alpha,U,n,M)
    ms=sp.symbols(' '.join('m%d_%d'%(v,i) for v in range(n) for i in range(3)))
    bad=0
    for tr in range(trials):
        vals=[rng.randint(0,2) for _ in range(3*n)]
        pure=[tuple(vals[3*v:3*v+3]) for v in range(n)]
        lhs=sp.expand(val.subs(dict(zip(ms,vals)))) if val!=0 else 0
        rhs=bf(pure,U,alpha)
        if sp.expand(lhs-2*rhs)!=0:
            bad+=1; print('MISMATCH',name,pure,sp.expand(lhs-2*rhs),flush=True)
    print(name,'trials',trials,'mismatches',bad,flush=True)
    return bad

def main():
    out={}
    out['path1_a2']=check('path1_a2',2,[(0,1)],(2,),101)
    out['path2_a21']=check('path2_a21',3,[(0,1),(1,2)],(2,1),102)
    out['path2_a12']=check('path2_a12',3,[(0,1),(1,2)],(1,2),103)
    out['path2_a22']=check('path2_a22',3,[(0,1),(1,2)],(2,2),104)
    out['tri_a211']=check('tri_a211',3,[(0,1),(1,2),(0,2)],(2,1,1),105)
    out['tri_a221']=check('tri_a221',3,[(0,1),(1,2),(0,2)],(2,2,1),106)
    out['tri_a222']=check('tri_a222',3,[(0,1),(1,2),(0,2)],(2,2,2),107)
    json.dump(out,open(os.path.join(HERE,'verify_mixed.json'),'w'),ensure_ascii=False,indent=1)
if __name__=='__main__': main()
