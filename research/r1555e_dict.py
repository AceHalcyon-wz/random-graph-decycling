# -*- coding: utf-8 -*-
# (A) pure determinant identity: bordered det == sum of four double-deletion minors (arbitrary symmetric matrix)
# (B) dictionary: each double-deletion minor = signed 3-forest count (coefficients vs terminal partitions)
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
random.seed(77)
badA=0
for trial in range(30):
    n=random.randint(5,8); u,v,a,b=0,1,2,3
    Vh=[i for i in range(n) if i!=b]; m=len(Vh); idx={vv:k for k,vv in enumerate(Vh)}
    A=[[Q(0)]*m for _ in range(m)]
    for i in range(m):
        for j in range(i,m):
            val=Q(random.randint(-5,5)); A[i][j]=val; A[j][i]=val
    F1=[Q(0)]*m; F2=[Q(0)]*m
    F1[idx[u]]+=1; F1[idx[v]]-=1; F2[idx[a]]+=1
    B=[[Q(0)]*(m+2) for _ in range(m+2)]
    for i in range(m):
        for j in range(m): B[i][j]=A[i][j]
        B[i][m]=F1[i]; B[i][m+1]=F2[i]; B[m][i]=F1[i]; B[m+1][i]=F2[i]
    bd=detQ(B)
    Ss=[{u,a},{v,a}]; s=Q(0)
    for S in Ss:
        for T in Ss:
            rows=[idx[i] for i in Vh if i not in S]; cols=[idx[j] for j in Vh if j not in T]
            s+=detQ([[A[i][j] for j in cols] for i in rows])
    if bd!=s:
        badA+=1; print('FAILA',trial,n,bd,s)
print('pure-identity fails',badA,'of 30')
# (B) dictionary on random graphs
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
badB=0; shown=0
for trial in range(14):
    n=random.choice([5,6]); u,v,a,b=0,1,2,3
    allpairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    random.shuffle(allpairs)
    m=random.randint(n, min(len(allpairs),n+3))
    E=sorted(allpairs[:m]); w=[Q(random.randint(1,5),random.randint(1,3)) for _ in E]
    L=[[Q(0)]*n for _ in range(n)]
    for (i,j),ww in zip(E,w):
        L[i][i]+=ww; L[j][j]+=ww; L[i][j]-=ww; L[j][i]-=ww
    Vh=[i for i in range(n) if i!=b]; idx={vv:k for k,vv in enumerate(Vh)}
    Lh=[[L[i][j] for j in Vh] for i in Vh]
    F=forests(n,E,w)
    # sign dictionary: for each double-deletion minor, find coefficient representation over terminal 3-forests
    Ss={'ua':{u,a},'va':{v,a}}
    got={}
    for sn,S in Ss.items():
        for tn,T in Ss.items():
            rows=[idx[i] for i in Vh if i not in S]; cols=[idx[j] for j in Vh if j not in T]
            val=detQ([[Lh[i][j] for j in cols] for i in rows])
            # representation: group 3-forests by (terminal partition, which vertex in comp of u?) -- try simple: value vs count of 3-forests by part4
            cnt={}
            for mask,wt in F:
                if bin(mask).count('1')!=n-3: continue
                pi=part4(n,E,mask); cnt[pi]=cnt.get(pi,Q(0))+wt
            got[(sn,tn)]=(val,cnt)
            # check: is val equal to sum over some subset with signs? try: val == cnt[(0,1,2,3)] - cnt[D1] - cnt[D2] style
    # print one trial detail
    if shown<3:
        shown+=1
        print('--- trial',trial,'n',n,'m',m)
        for sn in Ss:
            for tn in Ss:
                val,cnt=got[(sn,tn)]
                print('  M',sn,tn,'=',val)
        allpi=set()
        for sn in Ss:
            for tn in Ss: allpi|=set(got[(sn,tn)][1].keys())
        for pi in sorted(allpi):
            row=[str(got[(sn,tn)][1].get(pi,0)) for sn in Ss for tn in Ss]
            print('   cnt',pi,row)

