
import sys, math, random, time
from math import factorial, comb
sys.stdout.reconfigure(encoding='utf-8')
def odddfact(m):
    r=1
    for x in range(m,1,-2): r*=x
    return r
def dfact(m): return odddfact(m-1) if m>0 else 1
def comps_ok(edges, verts, n):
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
def cm_pairing(n,d,rng):
    stubs=list(range(n))*d; rng.shuffle(stubs)
    return [(stubs[i],stubs[i+1]) for i in range(0,len(stubs),2)]
# ---------- exact ----------
def exacts(n,d):
    k=2*n//3; m=n-k; N=d*n
    D=dfact(N)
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
    return EX, EX2, EX2/EX/EX
# ---------- conditional single ----------
def sample_single(n,d,rng):
    k=2*n//3
    A=list(range(k))*d; B=list(range(k,n))*d
    rng.shuffle(A)
    edges=list(zip(B,A[:len(B)]))
    left=A[len(B):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    smp=is_simple(edges)
    return comps_ok(edges,mask,n), smp
# ---------- direct CM MC for X_pf and X_pf^2 ----------
def direct_CM(n,d,G,seed):
    rng=random.Random(seed); k=2*n//3; m=n-k
    masks=[]
    from itertools import combinations
    for A in combinations(range(n),k):
        mask=[False]*n
        for v in A: mask[v]=True
        masks.append(mask)
    s1=0; s2=0; ss=0; ssp=0
    for _ in range(G):
        edges=cm_pairing(n,d,rng)
        smp=is_simple(edges)
        c=0
        for mask in masks:
            if comps_ok(edges,mask,n): c+=1
        s1+=c; s2+=c*c; ss+=smp; ssp+= (smp*c)
    return s1/G, s2/G, ss/G, ssp/G, math.sqrt(max(s2/G-(s1/G)**2,0)/G)
t0=time.time()
print('--- exact vs direct CM MC (n=12,15) ---')
for n in (12,15):
    EX,EX2,r=exacts(n,4)
    G=2500 if n==12 else 600
    m1,m2,pi,piX,sd=direct_CM(n,4,G,5150+n)
    print('n=%d exact EX=%.4f EX2=%.4f ratio=%.4f | MC G=%d EX=%.3f EX2=%.2f ratio=%.4f pi=%.5f E[X1simp]=%.3f (sdEX=%.3f, t=%.0fs)'
          %(n,EX,EX2,r,G,m1,m2,m2/m1/m1,pi,piX,sd,time.time()-t0)); sys.stdout.flush()
