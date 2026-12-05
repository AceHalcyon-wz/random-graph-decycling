
import sys, math, random, time
from math import factorial, comb
from itertools import combinations
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m): return odddfact(m-1) if m>0 else 1
# ---------- fast structure checks ----------
def uniq_comp_ok(edges, verts, n):
    """all components have e==v; verts = boolean mask list"""
    par=list(range(n))
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            b=v
            while par[b]!=b: par[b]=par[par[b]]; b=par[b]
            if a!=b: par[a]=b
    vc={}; ec={}
    for v in range(n):
        if verts[v]:
            a=v
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            vc[a]=vc.get(a,0)+1
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            ec[a]=ec.get(a,0)+1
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
# ---------- conditional samplers ----------
def sample_single(n,d,rng):
    k=2*n//3; m=n-k
    A=list(range(k))*d; B=list(range(k,n))*d
    rng.shuffle(A)
    edges=list(zip(B,A[:len(B)]))
    left=A[len(B):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    return uniq_comp_ok(edges,mask,n), is_simple(edges)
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
def prep_two(n,d,m):
    rows=[]
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        cn=two_counts(n,d,m,t)
        Qn=sum(c for (j,Rj,c) in cn)
        bl=[list(range(0,R)),list(range(R,R+m-t)),list(range(R+m-t,R+m-t+t)),list(range(R+m-t+t,n))]
        mA=[v in bl[0] or v in bl[3] for v in range(n)]
        mAp=[v in bl[0] or v in bl[1] for v in range(n)]
        rows.append((t,bl,cn,Nt,Qn,mA,mAp))
    tot=sum(Nt*Qn for t,bl,cn,Nt,Qn,mA,mAp in rows)
    cum=[]; a=0
    for r in rows:
        a+=r[3]*r[4]; cum.append(a)
    return rows,cum,tot
def sample_two(n,d,m,rng,rows,cum,tot):
    x=rng.random()*tot
    lo,hi=0,len(cum)-1
    while lo<hi:
        mid=(lo+hi)//2
        if cum[mid]<x: lo=mid+1
        else: hi=mid
    idx=lo
    t,bl,cn,Nt,Qn,mA,mAp=rows[idx]
    st0=bl[0]*d; st1=bl[1]*d; st2=bl[2]*d; st3=bl[3]*d
    s=sum(c for (j,Rj,c) in cn); y=rng.random()*s; acc=0
    for (j,Rj,c) in cn:
        acc+=c
        if y<=acc: break
    rng.shuffle(st1); rng.shuffle(st3)
    a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
    edges=list(zip(a1,a3))
    bad=st1[j:]+st2+st3[j:]
    rng.shuffle(bad)
    b0=st0[:]; rng.shuffle(b0)
    for i in range(len(bad)): edges.append((bad[i],b0[i]))
    left=b0[len(bad):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    return uniq_comp_ok(edges,mA,n), uniq_comp_ok(edges,mAp,n), is_simple(edges)
# ---------- high precision at n=12 ----------
t0=time.time(); d=4
for n in (12,15):
    m=n//3
    G1=1500000 if n==12 else 600000
    U=J=0
    rng=random.Random(4242+n)
    for _ in range(G1):
        pf,smp=sample_single(n,d,rng); U+=pf; J+=(pf and smp)
    U/=G1; J/=G1
    seU=math.sqrt(U*(1-U)/G1); seJ=math.sqrt(J*(1-J)/G1)
    print('n=%d single G=%d U=%.5f+-%.5f J=%.6f+-%.6f  J/U=%.5f  (t=%.0fs)'%(n,G1,U,seU,J,seJ,J/U,time.time()-t0)); sys.stdout.flush()
    rows,cum,tot=prep_two(n,d,m)
    G2=800000 if n==12 else 300000
    rng=random.Random(777+n)
    vb=0; sj=0
    for _ in range(G2):
        pf,pfp,smp=sample_two(n,d,m,rng,rows,cum,tot)
        if pf and pfp:
            vb+=1
            if smp: sj+=1
    vb/=G2; sj/=G2
    print('   two G=%d Vbar=%.5f S_pf=%.6f (S/Vbar=%.4f)  (t=%.0fs)'%(G2,vb,sj, sj/vb if vb else 0,time.time()-t0)); sys.stdout.flush()
