# -*- coding: utf-8 -*-
# corrected weighted test: compare 4-terminal RESTRICTED partitions
import os, random, json
from fractions import Fraction
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
def forests(n,E):
    m=len(E); out=[]
    for mask in range(1<<m):
        par=list(range(n)); ok=True
        for k in range(m):
            if mask>>k&1:
                a,b=E[k]
                def f(x):
                    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
                    return x
                ra,rb=f(a),f(b)
                if ra==rb: ok=False; break
                par[ra]=rb
        if ok: out.append(mask)
    return out
def part4(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; term=[]
    for i in range(4):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        term.append(lab[r])
    return tuple(term)
D1=(0,1,0,1); D2=(0,1,1,0)
def wtest(n,E,w):
    F=forests(n,E); m=len(E)
    p=Fraction(0); q=Fraction(0); x=Fraction(0); b=Fraction(0); tau=Fraction(0)
    for mask in F:
        deg=bin(mask).count('1'); wt=Fraction(1)
        for k in range(m):
            if mask>>k&1: wt*=w[k]
        pi=part4(n,E,mask)
        if deg==n-1: tau+=wt
        if deg==n-2:
            if pi[0]!=pi[1]: p+=wt
            if pi[2]!=pi[3]: q+=wt
            if pi[0]!=pi[1] and pi[2]!=pi[3]:
                if pi==D1: x+=wt
                elif pi==D2: x-=wt
        if deg==n-3:
            if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: b+=wt
    return p,q,x,tau,b
# check against engine on the debug graph
import importlib.util
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
E=[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]
p,q,x,tau,b=wtest(6,E,[Fraction(1)]*6)
print('debug graph counts p q x tau b',p,q,x,tau,b,'pq-x2',p*q-x*x,'taub',tau*b)
random.seed(17)
tests=[(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
       (5,[(0,1),(0,2),(0,3),(0,4),(1,2)]),(6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]),
       (6,[(0,2),(0,3),(0,4),(1,3),(1,4),(3,4),(3,5),(4,5)])]
out={'cases':0,'fails':0,'rows':[]}
for n,E in tests:
    for c in (1,2,3):
        w=[Fraction(c)]*len(E); p,q,x,tau,b=wtest(n,E,w)
        ok=(p*q-x*x==tau*b); out['cases']+=1
        if not ok: out['fails']+=1
        out['rows'].append(dict(kind='equal',c=c,n=n,ok=ok,p=str(p),q=str(q),x=str(x),tau=str(tau),b=str(b)))
    for trial in range(4):
        w=[Fraction(random.randint(1,7),random.randint(1,5)) for _ in E]
        p,q,x,tau,b=wtest(n,E,w)
        ok=(p*q-x*x==tau*b); out['cases']+=1
        if not ok: out['fails']+=1
        out['rows'].append(dict(kind='unequal',n=n,ok=ok,p=str(p),q=str(q),x=str(x),tau=str(tau),b=str(b)))
print('cases',out['cases'],'fails',out['fails'])
for rr_ in out['rows'][:3]+out['rows'][-3:]: print(rr_)
json.dump(out,open(os.path.join(BASE,'r1554b_weighted.json'),'w'),indent=1)

