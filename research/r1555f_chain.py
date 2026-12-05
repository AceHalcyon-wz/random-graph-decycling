# -*- coding: utf-8 -*-
# r1555f: consolidated verification of the pq-x^2=tau*b chain (exact rationals)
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
        A[i],A[p]=A[p],A[i]; piv=A[i][i]; A[i]=[x/piv for x in A[i]]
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
                x,y=E[k]
                def f(z):
                    while par[z]!=z: par[z]=par[par[z]]; z=par[z]
                    return z
                rx,ry=f(x),f(y)
                if rx==ry: ok=False; break
                par[rx]=ry
        if ok:
            wt=Q(1)
            for k in range(m):
                if mask>>k&1: wt*=w[k]
            out.append((mask,wt))
    return out
def comps(n,E,mask):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for k in range(len(E)):
        if mask>>k&1:
            x,y=E[k]; par[f(x)]=f(y)
    return [f(i) for i in range(n)]
def part4(n,E,mask):
    c=comps(n,E,mask); lab={}; out=[]
    for i in range(4):
        r=c[i]
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)
D1=(0,1,0,1); D2=(0,1,1,0)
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
random.seed(2026)
f_p=f_q=f_x=f_b=f_id=f_4sum=f_K=f_m=""; fails={'p':0,'q':0,'x':0,'b':0,'identity':0,'fourmin':0,'K':0}
tot=0; Kpairs=0
for trial in range(45):
    n=random.choice([5,6,7]); u,v,a,bb=0,1,2,3
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allpairs)
    m=random.randint(n-1, min(len(allpairs),n+4))
    E=sorted(allpairs[:m])
    if trial%5==0 and E: E=sorted(E+[E[0]])
    w=[Q(random.randint(1,6),random.randint(1,3)) for _ in E]
    p,q,x,b,tau=quants(n,E,w)
    if tau==0: continue
    L=[[Q(0)]*n for _ in range(n)]
    for (i,j),ww in zip(E,w):
        L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
    Vh=[i for i in range(n) if i!=bb]; idx={vv:k for k,vv in enumerate(Vh)}
    Lh=[[L[i][j] for j in Vh] for i in Vh]; H=invQ(Lh)
    m_=len(Vh)
    F1=[Q(0)]*m_; F2=[Q(0)]*m_
    F1[idx[u]]+=1; F1[idx[v]]-=1; F2[idx[a]]+=1
    # resistance from H (root bb): R_ij = H_ii + H_jj - 2H_ij for i,j != root
    def R(i,j):
        if i==bb: return H[idx[j]][idx[j]]
        if j==bb: return H[idx[i]][idx[i]]
        return H[idx[i]][idx[i]]+H[idx[j]][idx[j]]-2*H[idx[i]][idx[j]]
    if p!=tau*R(u,v): fails['p']+=1
    if q!=tau*R(a,bb): fails['q']+=1
    if x!=tau*(H[idx[a]][idx[u]]-H[idx[a]][idx[v]]): fails['x']+=1
    # b via bordered det and via tau*det(F^T H F)
    B=[[Q(0)]*(m_+2) for _ in range(m_+2)]
    for i in range(m_):
        for j in range(m_): B[i][j]=Lh[i][j]
        B[i][m_]=F1[i]; B[i][m_+1]=F2[i]; B[m_][i]=F1[i]; B[m_+1][i]=F2[i]
    bd=detQ(B)
    Gram=[[sum(F1[i]*sum(H[i][j]*F1[j] for j in range(m_)) for i in range(m_)), sum(F1[i]*sum(H[i][j]*F2[j] for j in range(m_)) for i in range(m_))],
          [sum(F2[i]*sum(H[i][j]*F1[j] for j in range(m_)) for i in range(m_)), sum(F2[i]*sum(H[i][j]*F2[j] for j in range(m_)) for i in range(m_))]]
    if b!=tau*detQ(Gram) or bd!=b: fails['b']+=1
    if p*q-x*x!=tau*b: fails['identity']+=1
    # four-minor sum
    Ss=[{u,a},{v,a}]; s4=Q(0)
    for S in Ss:
        for T in Ss:
            rows=[idx[i] for i in Vh if i not in S]; cols=[idx[j] for j in Vh if j not in T]
            s4+=detQ([[Lh[i][j] for j in cols] for i in rows])
    if s4!=b: fails['fourmin']+=1
    # K identity
    F=forests(n,E,w)
    for i1 in Vh:
        for i2 in Vh:
            K=Q(0)
            for mask,wt in F:
                if bin(mask).count('1')!=n-2: continue
                c=comps(n,E,mask)
                if c[i1]==c[i2] and c[i1]!=c[bb]: K+=wt
            Kpairs+=1
            if tau*H[idx[i1]][idx[i2]]!=K: fails['K']+=1
    tot+=1
print('GRAPHS',tot,'KPAIRS',Kpairs)
print('FAILS',fails)
# pure Jacobi-type identity on random symmetric matrices
bad=0
for trial in range(30):
    n=random.randint(5,8); u,v,a,bb=0,1,2,3
    Vh=[i for i in range(n) if i!=bb]; m_=len(Vh); idx={vv:k for k,vv in enumerate(Vh)}
    A=[[Q(0)]*m_ for _ in range(m_)]
    for i in range(m_):
        for j in range(i,m_):
            val=Q(random.randint(-5,5)); A[i][j]=val; A[j][i]=val
    F1=[Q(0)]*m_; F2=[Q(0)]*m_
    F1[idx[u]]+=1; F1[idx[v]]-=1; F2[idx[a]]+=1
    B=[[Q(0)]*(m_+2) for _ in range(m_+2)]
    for i in range(m_):
        for j in range(m_): B[i][j]=A[i][j]
        B[i][m_]=F1[i]; B[i][m_+1]=F2[i]; B[m_][i]=F1[i]; B[m_+1][i]=F2[i]
    bd=detQ(B); s4=Q(0)
    for S in [{u,a},{v,a}]:
        for T in [{u,a},{v,a}]:
            rows=[idx[i] for i in Vh if i not in S]; cols=[idx[j] for j in Vh if j not in T]
            s4+=detQ([[A[i][j] for j in cols] for i in rows])
    if bd!=s4: bad+=1
print('JACOBI-IDENTITY fails',bad,'of 30')

