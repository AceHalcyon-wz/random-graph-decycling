# -*- coding: utf-8 -*-
# Verify (i) b = sum of four double-deletion minors; (ii) tau*H_ij = 2-forest weight "i,j together away from root"
import os, random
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
def invQ(M):
    n=len(M); A=[[Q(M[i][j]) for j in range(n)]+[Q(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for i in range(n):
        p=None
        for r in range(i,n):
            if A[r][i]!=0: p=r; break
        if p is None: return None
        A[i],A[p]=A[p],A[i]
        piv=A[i][i]; A[i]=[x/piv for x in A[i]]
        for r in range(n):
            if r!=i and A[r][i]!=0:
                f=A[r][i]; A[r]=[a-f*b for a,b in zip(A[r],A[i])]
    return [row[n:] for row in A]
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
def comps(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            a,b=E[k]; par[f(a)]=f(b)
    return [f(i) for i in range(n)]
def part4(n,E,mask):
    c=comps(n,E,mask); lab={}; out=[]
    for i in range(4):
        r=c[i]
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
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
random.seed(111)
bad1=bad2=bad3=0; tot=0
for trial in range(40):
    n=random.choice([5,6,7])
    # random connected-ish graph
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allpairs)
    m=random.randint(n, min(len(allpairs), n+4))
    E=sorted(allpairs[:m])
    if trial%4==0 and len(E)>3: E=sorted(E+[E[0]])  # add parallel copy
    w=[Q(random.randint(1,6),random.randint(1,3)) for _ in E]
    p,q,x,b,tau=quants(n,E,w)
    if tau==0: continue
    L=[[Q(0)]*n for _ in range(n)]
    for (i,j),ww in zip(E,w):
        L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
    u,v,a,bb=0,1,2,3
    Vh=[i for i in range(n) if i!=bb]; idx={vv:k for k,vv in enumerate(Vh)}
    Lh=[[L[i][j] for j in Vh] for i in Vh]
    H=invQ(Lh)
    Ss={'ua':{u,a},'va':{v,a}}
    s=Q(0)
    for sn,S in Ss.items():
        for tn,T in Ss.items():
            rows=[idx[i] for i in Vh if i not in S]; cols=[idx[j] for j in Vh if j not in T]
            s+=detQ([[Lh[i][j] for j in cols] for i in rows])
    tot+=1
    if s!=b: bad1+=1; print('FAIL4',trial,n,E,s,b)
    # (ii) tau*H_ij vs K_ij
    F=forests(n,E,w)
    for i1 in Vh:
        for i2 in Vh:
            K=Q(0)
            for mask,wt in F:
                if bin(mask).count('1')!=n-2: continue
                c=comps(n,E,mask)
                if c[i1]==c[i2] and c[i1]!=c[bb]: K+=wt
            if tau*H[idx[i1]][idx[i2]]!=K:
                bad2+=1
                if bad2<=3: print('FAILK',trial,i1,i2,tau*H[idx[i1]][idx[i2]],K)
print('graphs',tot,'fail4sum',bad1,'failK',bad2)

