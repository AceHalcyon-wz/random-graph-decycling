
# -*- coding: utf-8 -*-
# R1575-A: double-partition identity, per-edge (coupled Potts) form, and [z^D] tight-count extraction
from fractions import Fraction as F
import random, itertools
def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res
def ccount_edges(n,edges,mask):
    p=list(range(n))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    return len({f(i) for i in range(n)})
def fall(x,k):
    r=F(1)
    for i in range(k): r*=(x-i)
    return r
def poly_mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        if ai==0: continue
        for j,bj in enumerate(b):
            if bj: c[i+j]+=ai*bj
    return c
def poly_add(a,b):
    n=max(len(a),len(b)); c=[F(0)]*n
    for i in range(n):
        c[i]=(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0))
    return c
def to_poly(vals):
    # vals: dict degree->coef
    if not vals: return [F(0)]
    n=max(vals)+1; return [vals.get(i,F(0)) for i in range(n)]
def run(n,edges):
    m=len(edges); full=(1<<m)-1
    P=partitions_of(n)
    Epi=[]
    for pi in P:
        s=0
        for k,(u,v) in enumerate(edges):
            if pi[u]==pi[v]: s|=1<<k
        Epi.append(s)
    # LHS: sum_A z^{cA+cB}
    lhs={}
    for mask in range(1<<m):
        d=ccount_edges(n,edges,mask)+ccount_edges(n,edges,full^mask)
        lhs[d]=lhs.get(d,F(0))+1
    lhsP=to_poly(lhs)
    # RHS per-edge form: sum_{pi,sig} (x)_|pi| (y)_|sig| prod_e w_e ; as polynomial in x,y with extra z?
    # do: RHS(z) = sum_{pi,sig} (z)_|pi| (z)_|sig| * prod_e w_e   with w_e from pi,sig
    rhs={}
    for i,pi in enumerate(P):
        for j,sg in enumerate(P):
            w=1
            ok=True
            for k,(u,v) in enumerate(edges):
                a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                if a and b: w*=2
                elif a or b: pass
                else: ok=False; break
            if not ok: continue
            d=len(set(pi))+len(set(sg))
            # add product (z)_|pi| (z)_|sg| * w  -> coefficient in z
            term={}
            for a1 in range(len(set(pi))+1):
                c1=None
            # compute (z)_p (z)_q explicitly
            pa=to_poly({0:F(1)})
            for t in range(len(set(pi))): pa=poly_mul(pa,[F(-t),F(1)])
            pb=to_poly({0:F(1)})
            for t in range(len(set(sg))): pb=poly_mul(pb,[F(-t),F(1)])
            pr=poly_mul(pa,pb)
            for dg,c in enumerate(pr):
                if c: rhs[dg]=rhs.get(dg,F(0))+w*c
    rhsP=to_poly(rhs)
    D=2*n-m
    ok=(lhsP==rhsP)
    tight_l=(lhs.get(D,F(0)))
    tight_r=(rhs.get(D,F(0)))
    return ok,tight_l,tight_r,D,lhsP
random.seed(5)
allpairs=[(i,j) for i in range(5) for j in range(i+1,5)]
tests=0; fails=0; tightok=0
for _ in range(5):
    E=random.sample(allpairs,6)
    ok,tl,tr,D,lp=run(5,E); tests+=1
    if not ok: fails+=1; print('FAIL identity',E)
    if tl==tr: tightok+=1
    else: print('FAIL tight',E,tl,tr)
print('tests',tests,'identity fails',fails,'tight matches',tightok,'/',tests)
# show one example polynomial and tight count
E=[(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)]
ok,tl,tr,D,lp=run(5,E)
print('example',E,'poly(z)',lp,'D',D,'tight',tl,tr)
