# -*- coding: utf-8 -*-
# sanity: equal-weight specialization must pass; plus extra weighted variants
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
def part_of(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; out=[]
    for i in range(n):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
def wtest(n,E,w):
    F=forests(n,E); m=len(E); D1=(0,1,0,1); D2=(0,1,1,0)
    p=Fraction(0); q=Fraction(0); x=Fraction(0); b=Fraction(0); tau=Fraction(0)
    for mask in F:
        deg=bin(mask).count('1'); wt=Fraction(1)
        for k in range(m):
            if mask>>k&1: wt*=w[k]
        pi=part_of(n,E,mask)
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
random.seed(9)
graphs=[(6,[(0,1),(0,2),(1,3),(2,3),(3,4),(4,5)]),(6,[(0,2),(0,3),(0,4),(1,3),(1,4),(3,4),(3,5),(4,5)]),(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)])]
out={'rows':[],'eq_fails':0,'uneq_fails':0,'cases':0}
for n,E in graphs:
    for c in (1,2,3,5):
        w=[Fraction(c)]*len(E)
        p,q,x,tau,b=wtest(n,E,w)
        ok=(p*q-x*x==tau*b)
        out['eq_fails']+=0 if ok else 1
        out['rows'].append(dict(kind='equal',c=c,n=n,ok=ok))
    for trial in range(3):
        w=[Fraction(random.randint(1,7),random.randint(1,5)) for _ in E]
        p,q,x,tau,b=wtest(n,E,w)
        ok=(p*q-x*x==tau*b); out['cases']+=1
        if not ok: out['uneq_fails']+=1
        out['rows'].append(dict(kind='unequal',n=n,ok=ok))
print('equal-weight fails',out['eq_fails'],'unequal fails',out['uneq_fails'],'/',out['cases'])
json.dump(out,open(os.path.join(BASE,'r1554c_sanity.json'),'w'),indent=1)

