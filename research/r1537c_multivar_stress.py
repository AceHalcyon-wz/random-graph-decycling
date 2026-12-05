# -*- coding: utf-8 -*-
"""R1537-C: multivariate coefficient positivity stress test on larger random graphs."""
import itertools, sympy as sp, random, json, os

TERMS=(0,1,2,3)

def canon(comp, terms):
    mp={}; out=[]
    for t in terms:
        c=comp[t]
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)

def R_multivar(n, E):
    m=len(E); W=sp.symbols('w0:%d'%m)
    Zpi={}
    for mask in range(1<<m):
        p=list(range(n))
        def find(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        ok=True; w=sp.Integer(1)
        for i in range(m):
            if mask>>i&1:
                a,b=E[i]; ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                p[ra]=rb; w*=W[i]
        if not ok: continue
        comp=[find(x) for x in range(n)]
        part=canon(comp,TERMS)
        Zpi[part]=Zpi.get(part,0)+w
    def S(pred): return sp.expand(sum(v for k,v in Zpi.items() if pred(k)))
    Z=S(lambda k: True)
    ZnotX=S(lambda k: k[0]!=k[1]); ZnotY=S(lambda k: k[2]!=k[3])
    ZBAD=S(lambda k: k[0]!=k[1] and k[2]!=k[3] and not(k[0]==k[2] and k[1]==k[3]) and not(k[0]==k[3] and k[1]==k[2]))
    ZD1=S(lambda k: k[0]==k[2] and k[1]==k[3] and k[0]!=k[1])
    ZD2=S(lambda k: k[0]==k[3] and k[1]==k[2] and k[0]!=k[1])
    X=sp.expand(ZD1-ZD2); N=sp.expand(ZnotX*ZnotY-Z*ZBAD); R=sp.expand(N-X*X)
    if R==0: return R, 0, []
    poly=sp.Poly(R,*W)
    neg=[(dict(zip([str(x) for x in W],[int(x) for x in mon])),c) for mon,c in poly.terms() if c<0]
    return R, len(poly.terms()), neg

rng=random.Random(777)
res=[]
cases=[]
# handpicked + random
cases.append(('K5',5,[e for e in itertools.combinations(range(5),2)]))
cases.append(('K_4+pt',6,[(a,b) for a,b in itertools.combinations(range(4),2)]+[(0,4),(1,4),(2,4),(3,4),(4,5)] ))
for trial in range(6):
    n=rng.choice([6,7])
    m=rng.randint(7,10)
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    cases.append(('rand%d'%trial,n,[tuple(sorted(e)) for e in allp[:m]]))
for name,n,E in cases:
    R,nt,neg=R_multivar(n,E)
    print('%-8s n=%d m=%d monomials=%d neg=%d' % (name,n,len(E),nt,len(neg)))
    if neg:
        print('  NEGEX', neg[:5])
    res.append({'name':name,'n':n,'m':len(E),'monomials':nt,'neg':len(neg)})
json.dump(res, open('research/r1537c_multivar.json','w',encoding='utf-8'), ensure_ascii=False, indent=1)
print('DONE')
