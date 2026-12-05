# -*- coding: utf-8 -*-
import os, random, importlib.util, json, sys
BASE=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.dirname(BASE))
spec=importlib.util.spec_from_file_location('rr',os.path.join(BASE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
T4=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
D1=(0,1,0,1); D2=(0,1,1,0)
def c(p,k):
    p=rr.trim(p); return p[k] if k<len(p) else 0
def detI(M):
    m=len(M)
    if m==0: return 1
    A=[[int(x) for x in row] for row in M]
    sign=1; prev=1
    for i in range(m-1):
        if A[i][i]==0:
            piv=None
            for r in range(i+1,m):
                if A[r][i]!=0: piv=r; break
            if piv is None: return 0
            A[i],A[piv]=A[piv],A[i]; sign=-sign
        for r in range(i+1,m):
            for cc in range(i+1,m):
                A[r][cc]=(A[r][cc]*A[i][i]-A[r][i]*A[i][cc])//prev
            A[r][i]=0
        prev=A[i][i]
    return sign*A[m-1][m-1]
def check(n,E):
    P=rr.partition_polys(n,E,T4)
    ZnotX=[]; ZnotY=[]; ZB=[]; ZD1=[]; ZD2=[]; Zs=[]
    for pi in PARTS:
        v=P.get(pi,[0]); Zs=rr.padd(Zs,v)
        if pi[0]!=pi[1]: ZnotX=rr.padd(ZnotX,v)
        if pi[2]!=pi[3]: ZnotY=rr.padd(ZnotY,v)
        if pi[0]!=pi[1] and pi[2]!=pi[3]:
            if pi==D1: ZD1=rr.padd(ZD1,v)
            elif pi==D2: ZD2=rr.padd(ZD2,v)
            else: ZB=rr.padd(ZB,v)
    N=rr.psub(rr.pmul(ZnotX,ZnotY),rr.pmul(Zs,ZB)); X=rr.psub(ZD1,ZD2)
    R=rr.psub(N,rr.pmul(X,X))
    L=[[0]*n for _ in range(n)]
    for a,b in E:
        L[a][a]+=1; L[b][b]+=1; L[a][b]-=1; L[b][a]-=1
    V=list(range(n))
    tau=detI([[L[i][j] for j in range(n-1)] for i in range(n-1)])
    I=[i for i in V if i not in (0,1)]; J=[i for i in V if i not in (2,3)]
    p=detI([[L[i][j] for j in I] for i in I]); q=detI([[L[i][j] for j in J] for i in J])
    x=detI([[L[i][j] for j in J] for i in I])
    b=c(ZB,n-3); xc=c(X,n-2); Rtop=c(R,2*n-4); Ntop=c(N,2*n-4)
    return dict(p=p,q=q,tau=tau,x=x,b=b,surp=p*q-x*x,defc=tau*b,Ntop=Ntop,Rtop=Rtop,xc=xc)
def conn(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b_ in E: par[f(a)]=f(b_)
    return len({f(0),f(1),f(2),f(3)})==1
tot=0; idc=0; fails=[]; rtopnz=0; xtop=0; ntop=0
pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
for mask in range(1,1<<len(pairs)):
    E=[pairs[k] for k in range(len(pairs)) if mask>>k&1]
    if not conn(5,E): continue
    s=check(5,E); tot+=1
    if s['surp']==s['defc']: idc+=1
    else: fails.append((E,s))
    if s['Rtop']!=0: rtopnz+=1
    if s['xc']!=s['x']: xtop+=1
    if s['Ntop']!=s['surp']-s['defc']: ntop+=1
print('n5 total',tot,'identity',idc,'fails',len(fails),'Rtop_nonzero',rtopnz,'xtop_fail',xtop,'Ntop_fail',ntop)
if fails: print(' ex',fails[0])
random.seed(61)
for n,nt in [(6,120),(7,80),(8,40)]:
    pr=[(i,j) for i in range(n) for j in range(i+1,n)]
    cnt=0; idcnt=0; fl=[]; rz=0
    while cnt<nt:
        m=random.randint(n,min(len(pr),n+3))
        E=sorted(random.sample(pr,m))
        if not conn(n,E): continue
        s=check(n,E); cnt+=1
        if s['surp']==s['defc']: idcnt+=1
        else: fl.append((E,s))
        if s['Rtop']!=0: rz+=1
    print('n%d tested %d identity %d fails %d Rtop_nonzero %d'%(n,cnt,idcnt,len(fl),rz))
    if fl: print('  ex',fl[0])
