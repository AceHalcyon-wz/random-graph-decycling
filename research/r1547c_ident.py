# -*- coding: utf-8 -*-
import sys, os, json, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding='utf-8')
import r1531a_Rrec as rr
def paddv(ps):
    r=[]
    for p in ps: r=rr.padd(r,p)
    return r
def eqp(p,q):
    d=rr.trim(rr.psub(p,q)); return all(c==0 for c in d)
def pieces(n,E):
    Z=rr.partition_polys(n,E,(0,1,2,3)); keys=list(Z.keys())
    def s(p,i,j): return p[i]==p[j]
    def sel(f): return [Z[k] for k in keys if f(k)]
    ALL=paddv(sel(lambda p: s(p,0,1) and s(p,2,3)))
    A=paddv(sel(lambda p: (not s(p,0,1)) and (not s(p,2,3))))
    Pv=paddv(sel(lambda p: (not s(p,0,1)) and s(p,2,3)))
    Qv=paddv(sel(lambda p: s(p,0,1) and (not s(p,2,3))))
    d1=paddv(sel(lambda p: s(p,0,2) and s(p,1,3) and not s(p,0,1)))
    d2=paddv(sel(lambda p: s(p,0,3) and s(p,1,2) and not s(p,0,1)))
    b=rr.psub(A, rr.padd(d1,d2))
    Zt=paddv([Z[k] for k in keys])
    return dict(Z=Zt,A=A,P=Pv,Q=Qv,d1=d1,d2=d2,b=b,Z4=ALL)
random.seed(3)
graphs=[]
allE=[(i,j) for i in range(5) for j in range(i+1,5)]
for m in range(4,11):
    for c in itertools.combinations(allE,m): graphs.append((5,list(c)))
for n in (6,7):
    for _ in range(80):
        m=random.randint(4,9); allE=[(i,j) for i in range(n) for j in range(i+1,n)]
        graphs.append((n,list(random.sample(allE,m))))
ok1=ok2=ok3=0; tot=0; ex=[]
for (n,E) in graphs:
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (u,v) in E: par[f(u)]=f(v)
    if len({f(t) for t in (0,1,2,3)})>1: continue
    pc=pieces(n,E); Z,A,P,Q,d1,d2,b,Z4=[pc[k] for k in ('Z','A','P','Q','d1','d2','b','Z4')]
    ds=rr.padd(d1,d2); d12=[4*x for x in rr.pmul(d1,d2)]
    f1=rr.padd(rr.psub(rr.pmul(P,Q), rr.pmul(A,Z4)), rr.padd(rr.psub(rr.pmul(ds,Z), rr.pmul(ds,ds)), d12))
    f2=rr.padd(rr.psub(rr.pmul(P,Q), rr.pmul(b,Z4)), rr.padd(rr.pmul(ds,rr.padd(b,rr.padd(P,Q))), d12))
    f3=rr.padd(rr.psub(rr.pmul(P,Q), rr.pmul(A,Z4)), rr.padd(rr.pmul(ds,Z), rr.trim([0])))
    R=rr.N_X_R(n,E)[2]; tot+=1
    ok1+=eqp(R,f1); ok2+=eqp(R,f2); ok3+=eqp(rr.padd(rr.psub(R,rr.pmul(ds,Z)),rr.psub(rr.pmul(A,Z4),rr.pmul(P,Q))), rr.psub(rr.trim([0]),rr.pmul(rr.psub(d1,d2),rr.psub(d1,d2))))
    if not (eqp(R,f1) and eqp(R,f2)):
        if len(ex)<3: ex.append((n,E,rr.trim(rr.psub(R,f1))[:8],rr.trim(rr.psub(R,f2))[:8]))
print('tot',tot,'f1',ok1,'f2',ok2,'ex',ex)
