# -*- coding: utf-8 -*-
"""R1661: two-copy overlap decoupling test.
Measures Vbar_n = P(both A-graphs pf | both B,B' independent) in the CM measure,
the overlap distribution of t=|B & B'| under the pf filter, and
C_n = Vbar_n / U_n^2  (prediction: -> 1, so ratio_pf^CM -> K_d).
"""
import sys, math, random, time, json
from math import factorial, comb
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
from mpmath import mp, mpf, log, sqrt, loggamma, binomial, exp as mexp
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

def is_simple(edges):
    seen=set()
    for u,v in edges:
        if u==v: return False
        k=(u,v) if u<v else (v,u)
        if k in seen: return False
        seen.add(k)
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

def prep(n,d,m):
    rows=[]; cum=[]; a=0
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        cn=two_counts(n,d,m,t)
        Qn=sum(c for (j,Rj,c) in cn)
        rows.append((t,cn)); a+=Nt*Qn; cum.append(a)
    return rows,cum,a

def sample(n,d,m,rng,rows,cum,tot):
    x=rng.random()*tot
    lo,hi=0,len(cum)-1
    while lo<hi:
        mid=(lo+hi)//2
        if cum[mid]<x: lo=mid+1
        else: hi=mid
    t,cn=rows[lo]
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
    pf=comps_ok(edges,mA,n); pfp=comps_ok(edges,mAp,n)
    smp=is_simple(edges)
    return t,pf,pfp,smp

def exacts_raw(n,d):
    k=2*n//3; m=n-k; N=d*n; D=dfact(N)
    EX2=0
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        s1=d*(m-t); s2=d*t; s3=d*(m-t); s0=d*R
        Q=0
        for j in range(0,min(s1,s3)+1):
            Rj=s1+s2+s3-2*j
            if Rj>s0 or (s0-Rj)%2: continue
            c=factorial(s1)*factorial(s3)//(factorial(j)*factorial(s1-j)*factorial(s3-j))
            c*= factorial(s0)//factorial(s0-Rj)
            c*= dfact(s0-Rj)
            Q+=c
        EX2+=Nt*Q
    EX2=EX2/D
    EX=comb(n,m)*(factorial(d*k)//factorial(d*k-d*m))*dfact(d*k-d*m)/D
    return EX,EX2,EX2/EX/EX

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

out=open('logs/r1820_decouple.jsonl','w',encoding='utf-8')
d=4
F=series_F(d,60)
t0=time.time()
plan=[(12,2.0e6),(15,2.0e6),(18,2.0e6),(21,2.0e6),(24,3.0e6),(27,3.0e6),(30,4.0e6),(36,4.0e6),(42,4.0e6),(48,4.0e6)]
for (n,Gmax) in plan:
    m=n//3
    rows,cum,tot=prep(n,d,m)
    EX,EX2,rr=exacts_raw(n,d)
    lU=logU(n,d,F); U=float(mexp(lU))
    rng=random.Random(10**6+n)
    V=0; A=0; Bp=0; Smp=0; Sboth=0; tsum=0.0; tsum_pf=0.0; npf=0
    G=0; tstart=time.time()
    # adaptive target: rel error on V ~ 2% after pilot
    pilot=min(Gmax,40000)
    for i in range(pilot):
        t,pf,pfp,smp=sample(n,d,m,rng,rows,cum,tot)
        V+=(pf and pfp); A+=pf; Bp+=pfp; Smp+=smp; Sboth+=(pf and pfp and smp)
        tsum+=t; G+=1
        if pf and pfp: tsum_pf+=t; npf+=1
    Vest=V/G
    if Vest>0:
        need=int(1.0/(Vest*0.000625))
        Gtarget=min(Gmax,max(pilot,need))
    else:
        Gtarget=Gmax
    while G<Gtarget and time.time()-tstart<420:
        t,pf,pfp,smp=sample(n,d,m,rng,rows,cum,tot)
        V+=(pf and pfp); A+=pf; Bp+=pfp; Smp+=smp; Sboth+=(pf and pfp and smp)
        tsum+=t; G+=1
        if pf and pfp: tsum_pf+=t; npf+=1
    Vbar=V/G; pfa=A/G; pfb=Bp/G; psmp=Smp/G; S_pf=Sboth/G
    seV=math.sqrt(max(Vbar*(1-Vbar),1e-12)/G)
    C=Vbar/(U*U); seC=seV/(U*U)
    ratio_cm_meas=rr*C
    rec=dict(n=n,d=d,m=m,G=G,U=U,logU=float(lU),Vbar=Vbar,seV=seV,Cn=C,seC=seC,
             ratio_raw_cm=rr,ratio_pf_cm=ratio_cm_meas,pfA=pfa,pfAp=pfb,
             P_simple=psmp,P_simple_pf=S_pf,
             tmean=tsum/G/n,tmean_pf=(tsum_pf/npf/n if npf>0 else None),npf=npf,
             dt=time.time()-tstart)
    print(json.dumps(rec,ensure_ascii=False),flush=True)
    out.write(json.dumps(rec)+'\n'); out.flush()
out.close()
print('DONE',time.time()-t0)
