# -*- coding: utf-8 -*-
import os, random, importlib.util, json
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E: par[f(a)]=f(b)
    return len({f(0),f(1),f(2),f(3)})==1
def deg(p):
    p=rr.trim(p); return len(p)-1 if len(p)>0 else -1
rows=[]; n=5
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
for mask in range(1,1<<len(pairs)):
    E=[pairs[k] for k in range(len(pairs)) if mask>>k&1]
    if not conn(n,E) or len(E)>12: continue
    N,X,R=rr.N_X_R(n,E,T4)
    rows.append(dict(E=E,m=len(E),degR=deg(R),top5=rr.trim(R)[5] if len(rr.trim(R))>5 else 0,R=[int(x) for x in rr.trim(R)]))
print('n5 graphs',len(rows))
from collections import Counter
print('degR hist',sorted(Counter(r['degR'] for r in rows).items()))
print('top5 hist',sorted(Counter(r['top5'] for r in rows).items())[:10])
print('top5<0 count',sum(1 for r in rows if r['top5']<0))
print('top5==0 count',sum(1 for r in rows if r['top5']==0))
ex=[r for r in rows if r['top5']==0][:5]
for r in ex: print('zero-top5',r)
# random n=6,7
random.seed(11)
for n in (6,7):
    pr=[(i,j) for i in range(n) for j in range(i+1,n)]
    cnt=0; hist=Counter(); tz=0; tn=0
    while cnt<120:
        E=sorted(random.sample(pr,random.randint(n,min(len(pr),n+2))))
        if not conn(n,E): continue
        N,X,R=rr.N_X_R(n,E,T4); d=deg(R); hist[d]+=1
        t=rr.trim(R)[2*n-5] if len(rr.trim(R))>2*n-5 else 0
        if t<0: tn+=1
        if t==0: tz+=1
        cnt+=1
    print('n%d degR hist'%n,sorted(hist.items()),'top(2n-5)<0',tn,'==0',tz)
json.dump(dict(n5=rows),open(os.path.join(BASE,'r1553a_top1.json'),'w'),indent=1)

