# -*- coding: utf-8 -*-
# Laplace expansion of bordered det -> explicit 4-minor formula for b; and all-minors forest counts
import os, random, itertools
from fractions import Fraction as Q
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
def detQ(M):
    A=[[Q(x) for x in row] for row in M]; n=len(A); s=Q(1)
    if n==0: return Q(1)
    for i in range(n):
        p=None
        for r in range(i,n):
            if A[r][i]!=0: p=r; break
        if p is None: return Q(0)
        if p!=i: A[i],A[p]=A[p],A[i]; s=-s
        s*=A[i][i]; inv=Q(1)/A[i][i]
        for r in range(i+1,n):
            f=A[r][i]*inv
            if f!=0:
                for c in range(i,n): A[r][c]-=f*A[i][c]
    return s
def forests(n,E,w):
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
        if ok:
            wt=Q(1)
            for k in range(m):
                if mask>>k&1: wt*=w[k]
            out.append((mask,wt))
    return out
D1=(0,1,0,1); D2=(0,1,1,0)
def part4(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    lab={}; out=[]
    for i in range(4):
        r=f(i)
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
def parts(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    return tuple(f(i) for i in range(n))
def quants(n,E,w):
    F=forests(n,E,w); p=q=x=b=tau=Q(0)
    for mask,wt in F:
        deg=bin(mask).count('1'); pi=part4(n,E,mask)
        if deg==n-1: tau+=wt
        if deg==n-2:
            if pi[0]!=pi[1]: p+=wt
            if pi[2]!=pi[3]: q+=wt
            if pi[0]!=pi[1] and pi[2]!=pi[3]:
                if pi==D1: x+=wt
                elif pi==D2: x-=wt
        if deg==n-3:
            if pi[0]!=pi[1] and pi[2]!=pi[3] and pi!=D1 and pi!=D2: b+=wt
    return p,q,x,b,tau
random.seed(5)
res=[]
for trial in range(6):
    n=6
    E=[(0,1),(0,2),(0,4),(1,3),(2,3),(3,4),(4,5)]
    w=[Q(1)]*len(E) if trial==0 else [Q(random.randint(1,5),random.randint(1,3)) for _ in E]
    p,q,x,b,tau=quants(n,E,w)
    L=[[Q(0)]*n for _ in range(n)]
    for (i,j),ww in zip(E,w):
        L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
    u,v,a,bb=0,1,2,3
    Vh=[i for i in range(n) if i!=bb]
    Lh=[[L[i][j] for j in Vh] for i in Vh]
    idx={vv:k for k,vv in enumerate(Vh)}
    # minors M[S][T] = det Lh[complement of S, complement of T] for S,T in {ua,va}
    Ss={'ua':{u,a},'va':{v,a}}
    M={}
    for sn,S in Ss.items():
        for tn,T in Ss.items():
            rows=[idx[i] for i in Vh if i not in S]
            cols=[idx[j] for j in Vh if j not in T]
            M[(sn,tn)]=detQ([[Lh[i][j] for j in cols] for i in rows])
    # bordered det
    m=len(Vh)
    B=[[Q(0)]*(m+2) for _ in range(m+2)]
    F1=[Q(0)]*m; F2=[Q(0)]*m
    F1[idx[u]]+=1; F1[idx[v]]-=1; F2[idx[a]]+=1
    for i in range(m):
        for j in range(m): B[i][j]=Lh[i][j]
        B[i][m]=F1[i]; B[i][m+1]=F2[i]; B[m][i]=F1[i]; B[m+1][i]=F2[i]
    bd=detQ(B)
    res.append((trial,b,bd,{k:str(v) for k,v in M.items()}))
    # check combos: signs for pairs
    # det of border rows x S: 2x2 det of F[S]^T ; F[u]=(1,0),F[v]=(-1,0),F[a]=(0,1)
    print('trial',trial,'b',b,'bordered',bd,'M',{k:str(v) for k,v in M.items()})
    # explicit candidate: combos of M with signs from minors
    # sign convention: for S ordered as sorted tuple
    def fij(i): 
        return (1,0) if i==u else ((-1,0) if i==v else (0,1))
    print('   F rows:',{i:fij(i) for i in (u,v,a)})
print()
print('sum check: b - bordered all zero?', all(r[1]==r[2] for r in res))

