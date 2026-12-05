# -*- coding: utf-8 -*-
"""R1661b: fixed-overlap profile V(t)/U_n^2 in the two-copy CM conditional measure.
For fixed t: sample pairs (B,B') with |B & B'|=t, both independent (exact conditional law),
then measure P(both A-graphs all-unicyclic) = V(t).
Tests whether the pf filter decouples from the overlap (V(t)/U^2 ~ 1) or has tau structure.
"""
import sys, math, random, time, json
from math import factorial, comb
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, log, loggamma, binomial, exp as mexp
mp.dps=60

def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m): return odddfact(m-1) if m>0 else 1

def comps_ok(edges, verts, n):
    par=list(range(n))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for u,v in edges:
        if verts[u] and verts[v]:
            a,b=find(u),find(v)
            if a!=b: par[a]=b
    vc={}; ec={}
    for v in range(n):
        if verts[v]:
            r=find(v); vc[r]=vc.get(r,0)+1
    for u,v in edges:
        if verts[u] and verts[v]:
            r=find(u); ec[r]=ec.get(r,0)+1
    for r,c in vc.items():
        if ec.get(r,0)!=c: return False
    return True

def two_counts(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
    out=[]
    for j in range(0,min(s1,s3)+1):
        Rj=s1+s2+s3-2*j
        if Rj>s0 or (s0-Rj)%2: continue
        c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
        c*= factorial(s0)//factorial(s0-Rj)
        c*= dfact(s0-Rj)
        out.append((j,Rj,c))
    return out

def sample_fixed(n,d,m,t,rng,cn):
    R=n-2*m+t
    bl=[list(range(0,R)),list(range(R,R+m-t)),list(range(R+m-t,R+m-t+t)),list(range(R+m-t+t,n))]
    st0=bl[0]*d; st1=bl[1]*d; st2=bl[2]*d; st3=bl[3]*d
    s=sum(c for (j,Rj,c) in cn); y=rng.random()*s; acc=0; j=0
    for (jj,Rj,c) in cn:
        acc+=c
        if y<=acc: j=jj; break
    rng.shuffle(st1); rng.shuffle(st3)
    a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
    edges=list(zip(a1,a3))
    bad=st1[j:]+st2+st3[j:]
    rng.shuffle(bad)
    b0=st0[:]; rng.shuffle(b0)
    for i in range(len(bad)): edges.append((bad[i],b0[i]))
    left=b0[len(bad):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    set0=set(bl[0]); set3=set(bl[3]); set1=set(bl[1])
    mA=[v in set0 or v in set3 for v in range(n)]
    mAp=[v in set0 or v in set1 for v in range(n)]
    return comps_ok(edges,mA,n) and comps_ok(edges,mAp,n)

def series_F(d,K):
    b=[mpf(0)]*(K+1); q=mpf(d)/2**d
    for k in range(1,K+1): b[k]=binomial(k*(d-1),k-1)*q**k/k
    A=[mpf(0)]*(K+1); C=[mpf(0)]*(K+1); A[0]=C[0]=mpf(1)
    for k in range(1,K+1): A[k]=b[k]; C[k]=b[k]*(2-d)
    H=[mpf(0)]*(K+1); H[0]=A[0]/C[0]
    for k in range(1,K+1): H[k]=(A[k]-sum(C[i]*H[k-i] for i in range(1,k+1)))/C[0]
    F=[mpf(0)]*(K+1); F[0]=mp.sqrt(H[0])
    for k in range(1,K+1): F[k]=(H[k]-sum(F[i]*F[k-i] for i in range(1,k)))/(2*F[0])
    return F

def logU(n,d,F):
    al=Fraction(d,2*d-2)
    if (al*n).denominator!=1: return None
    k=int(al*n)
    c=log(abs(F[k]))+loggamma(k+1); dk=d*k
    logC=loggamma(dk+1)-loggamma(2*k+1)-loggamma(dk-2*k+1)
    logdf2=loggamma(2*k+1)-k*log(2)-loggamma(k+1)
    return d*k*log(2)+c-logC-logdf2

out=open('logs/r1821_profile.jsonl','w',encoding='utf-8')
d=4; F=series_F(d,400)
t0=time.time()
plan=[(30,[2,3,4,5,6],300000),(36,[2,3,4,5,6,7],300000),(45,[3,4,5,6,7,8],400000)]
for (n,ts,Geach) in plan:
    m=n//3
    lU=logU(n,d,F); U=float(mexp(lU)); U2=U*U
    rng=random.Random(7*10**6+n)
    for t in ts:
        if t>m: continue
        cn=two_counts(n,d,m,t)
        G=Geach; V=0; tstart=time.time()
        for _ in range(G):
            V+=sample_fixed(n,d,m,t,rng,cn)
        Vb=V/G; se=math.sqrt(max(Vb*(1-Vb),1e-12)/G)
        rec=dict(n=n,t=t,tn=t/n,m=m,G=G,U=U,V=Vb,seV=se,Cn=Vb/U2,seC=se/U2,
                 lnV_over_n=(math.log(Vb)/n if Vb>0 else None),two_lU_over_n=2*float(lU)/n,
                 dt=time.time()-tstart)
        print(json.dumps(rec,ensure_ascii=False),flush=True)
        out.write(json.dumps(rec)+'\n'); out.flush()
out.close()
print('DONE',time.time()-t0)
