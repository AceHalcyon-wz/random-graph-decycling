
import sys, math, random, time
from math import factorial, comb
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m):
    return odddfact(m-1) if m>0 else 1
def all_uni(edges, mask, n):
    par=list(range(n))
    for u,v in edges:
        if mask[u] and mask[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            b=v
            while par[b]!=b: par[b]=par[par[b]]; b=par[b]
            if a!=b: par[a]=b
    vc={}; ec={}
    for v in range(n):
        if mask[v]:
            a=v
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            vc[a]=vc.get(a,0)+1
    for u,v in edges:
        if mask[u] and mask[v]:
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
def sample_single(n,d,rng):
    k=2*n//3; m=n-k
    A=list(range(k))*d; B=list(range(k,n))*d
    rng.shuffle(A)
    edges=list(zip(B,A[:len(B)]))
    left=A[len(B):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    return all_uni(edges,mask,n), is_simple(edges)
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
def sample_two(n,d,m,t,rng,cn,bl):
    st0=bl[0]*d; st1=bl[1]*d; st2=bl[2]*d; st3=bl[3]*d
    tot=0; x=rng.random()
    wts=[]
    for (j,Rj,c) in cn: wts.append(c)
    s=sum(wts); x=x*s; acc=0
    for idx,(j,Rj,c) in enumerate(cn):
        acc+=c
        if x<=acc: break
    j,Rj=cn[idx][0],cn[idx][1]
    rng.shuffle(st1); rng.shuffle(st3)
    a1=st1[:j]; a3=st3[:j]; rng.shuffle(a3)
    edges=list(zip(a1,a3))
    bad=st1[j:]+st2+st3[j:]
    rng.shuffle(bad)
    b0=st0[:]; rng.shuffle(b0)
    for i in range(len(bad)): edges.append((bad[i],b0[i]))
    left=b0[len(bad):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mA=[v in bl[0] or v in bl[3] for v in range(n)]
    mAp=[v in bl[0] or v in bl[1] for v in range(n)]
    return all_uni(edges,mA,n), all_uni(edges,mAp,n), is_simple(edges), len(edges)
def run_two(n,d,G,seed):
    rng=random.Random(seed); m=n//3
    rows=[]
    for t in range(0,m+1):
        R=n-2*m+t
        if R<0: continue
        Nt=comb(n,m)*comb(m,t)*comb(n-m,m-t)
        cn=two_counts(n,d,m,t)
        Qn=sum(c for (j,Rj,c) in cn)
        bl=[list(range(0,R))]
        bl.append(list(range(R,R+m-t))); bl.append(list(range(R+m-t,R+m-t+t))); bl.append(list(range(R+m-t+t,R+m-t+t+m-t)))
        rows.append((t,bl,cn,Nt,Qn))
    tot=sum(Nt*Qn for t,bl,cn,Nt,Qn in rows)
    acc=0; accS=0; accA=0; accAp=0
    for _ in range(G):
        x=rng.random()*tot; a=0
        for (t,bl,cn,Nt,Qn) in rows:
            a+=Nt*Qn
            if x<=a: break
        pf,pfp,smp,ne=sample_two(n,d,m,t,rng,cn,bl)
        if pf and pfp:
            acc+=1
            if smp: accS+=1
        accA+=pf; accAp+=pfp
    return acc/G, accS/G, accA/G, accAp/G
t0=time.time()
print('=== CM two-copy ratios (validated vs exact ratio_raw) ===')
for n,G in ((12,300000),(15,200000),(18,150000)):
    vb,sj,pa,pap=run_two(n,4,G,700+n)
    print('n=%d G=%d Vbar=%.5f  S_pf=%.6f  pfA=%.5f pfAp=%.5f  (t=%.0fs)'%(n,G,vb,sj,pa,pap,time.time()-t0)); sys.stdout.flush()
print('=== U_n and J_n large n ===')
for n in (12,15,18,21,24,27,30,36,42,48,60):
    rng=random.Random(31+n); G=40000 if n<=24 else 20000
    U=0;J=0
    for _ in range(G):
        pf,smp=sample_single(n,4,rng); U+=pf; J+=(pf and smp)
    print('n=%d G=%d U_n=%.4f  J_n=%.5f  lnU/n=%.4f (t=%.0fs)'%(n,G,U/G,J/G,math.log(U/G)/n,time.time()-t0)); sys.stdout.flush()
