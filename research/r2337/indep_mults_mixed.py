# -*- coding: utf-8 -*-
"""R2339 probe: mixed alpha slices with independent multiplicities, |U|=2,3."""
import json, os, sys, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import A_sum_general as AG
OUT = os.path.join(HERE, 'indep_mults_mixed.json')

def run(name, n, U, alpha, d):
    t0=time.time(); MULTS=AG.build_mults(n, shared=False)
    val=AG.coefficient(alpha,U,n,MULTS); dt=time.time()-t0
    syms=[]
    for v in range(n):
        syms += list(sp.symbols('m%d_0 m%d_1 m%d_2'%(v,v,v)))
    syms += [AG.tv]
    rep={'n_vertices':n,'U':list(U),'alpha':list(alpha),'seconds':dt}
    if val==0:
        rep['zero']=True
    else:
        cf=[int(x) for x in sp.Poly(val,*syms).coeffs()]
        rep.update({'n_terms':len(cf),'min':min(cf),
                    'n_neg':sum(1 for x in cf if x<0)})
        rep['poly']=str(val)
    d[name]=rep
    with open(OUT,'w',encoding='utf-8') as f: json.dump(d,f,ensure_ascii=False,indent=1)
    print(name,{k:v for k,v in rep.items() if k!='poly'},flush=True)

d=json.load(open(OUT,encoding='utf-8')) if os.path.exists(OUT) else {'sympy':sp.__version__}
which=sys.argv[1] if len(sys.argv)>1 else 'all'
if which in ('all','p2'):
    run('path2_a21',3,[(0,1),(1,2)],(2,1),d)
    run('path2_a12',3,[(0,1),(1,2)],(1,2),d)
    run('path2_a22',3,[(0,1),(1,2)],(2,2),d)
if which in ('all','tri'):
    run('tri_a211',3,[(0,1),(1,2),(0,2)],(2,1,1),d)
    run('tri_a221',3,[(0,1),(1,2),(0,2)],(2,2,1),d)
    run('tri_a222',3,[(0,1),(1,2),(0,2)],(2,2,2),d)
