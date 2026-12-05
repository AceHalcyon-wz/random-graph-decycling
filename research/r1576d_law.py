
# -*- coding: utf-8 -*-
# Delta = U(0) = signed count over colorings with BOTH A and Abar forests (equivalently cA+cB=2n-m)
import itertools
def lab_of(n,edges,mask):
    p=list(range(n))
    def f(a):
        while p[a]!=a: p[a]=p[p[a]]; a=p[a]
        return a
    for idx,(u,v) in enumerate(edges):
        if mask>>idx&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    roots={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in roots: roots[r]=len(roots)
        out.append(roots[r])
    return out,len(set(out))
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}
def term_of(lab,terms):
    t=[lab[q] for q in terms]
    if t[0]==t[1]==t[2]: return 0
    if t[0]==t[1]: return 1
    if t[0]==t[2]: return 2
    if t[1]==t[2]: return 3
    return 4
def stats(n,edges,terms):
    m=len(edges); full=(1<<m)-1; tot=0; allc=0
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,full^mask)
        if cA+cB != 2*n-m: continue      # both forests
        s=SGN.get((term_of(la,terms),term_of(lb,terms)),0)
        if s: tot+=s
    return tot
def run(n,mmax,limit=5000):
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    terms=(0,1,2); print('n',n)
    for m in range(3,min(mmax,len(allp))+1):
        nz=0; tot=0; mx=0; hist={}
        for comb in itertools.combinations(allp,m):
            d=stats(n,list(comb),terms); tot+=1
            if d: nz+=1; hist[d]=hist.get(d,0)+1
            mx=max(mx,abs(d))
            if tot>=limit: break
        print('  m=%2d 2n-m=%2d graphs=%5d nonzero=%4d maxabs=%3d hist=%s'%(m,2*n-m,tot,nz,mx,sorted(hist.items())[:6]))
run(5,10)
run(6,9)
