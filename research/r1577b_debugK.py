
# -*- coding: utf-8 -*-
# r1577b_debugK.py : check T(z) = sum_{rho,sigma} K(rho,sigma) W(rho,sigma) and the K table
import itertools, sys
from functools import lru_cache

# ---------- partitions of a set ----------
def parts(n):
    res=[]
    def rec(i,cur,mx):
        if i==n:
            res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,mx if b<=mx else b); cur.pop()
    rec(0,[],-1)
    return res

def canon(p):
    mp={}; nxt=0; out=[]
    for x in p:
        if x not in mp: mp[x]=nxt; nxt+=1
        out.append(mp[x])
    return tuple(out)

def refine(p,q):  # p <= q  (p finer or equal)
    for i in range(len(p)):
        for j in range(len(p)):
            if p[i]==p[j] and q[i]!=q[j]: return False
    return True

def blocks(p):
    d={}
    for i,x in enumerate(p): d.setdefault(x,[]).append(i)
    return list(d.values())

@lru_cache(maxsize=None)
def mobius_V(p,q):
    # mu(p,q) for p<=q in partition lattice
    if p==q: return 1
    if not refine(p,q): return 0
    tot=1
    for B in blocks(q):
        k=len({p[i] for i in B})
        f=1
        for t in range(1,k): f*=(-1)*t
        tot*=f
    return tot

# ---------- graph helpers ----------
def labels(n,edges,mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return tuple(lab)

def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return (0,0,0)
    if a==b: return (0,0,1)
    if a==c: return (0,1,0)
    if b==c: return (0,1,1)
    return (0,1,2)

P3=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAME={(0,0,0):'I',(0,0,1):'T1',(0,1,0):'T2',(0,1,1):'P',(0,1,2):'S'}
SGN={((0,1,2),(0,0,0)):1, ((0,1,1),(0,0,1)):-1, ((0,1,1),(0,1,0)):-1, ((0,0,1),(0,1,0)):-1}

# K table on Pi_3
K={}
for rho in P3:
    for sig in P3:
        s=0
        for a in P3:
            for b in P3:
                s+=SGN.get((a,b),0)*mobius_V(a,rho)*mobius_V(b,sig)
        K[(rho,sig)]=s
print('K table (rows rho, cols sigma), order I,T1,T2,P,S')
for rho in P3:
    print(NAME[rho], [K[(rho,s)] for s in P3])
KS={}
for rho in P3:
    for sig in P3:
        KS[(rho,sig)]=(K[(rho,sig)]+K[(sig,rho)])/2
print('K_sym:')
for rho in P3:
    print(NAME[rho], [KS[(rho,s)] for s in P3])
print('2*K_sym nonzero:')
for rho in P3:
    for sig in P3:
        if 2*KS[(rho,sig)]!=0:
            print('  2K',NAME[rho],NAME[sig],2*KS[(rho,sig)])

# ---------- test on a graph ----------
n=6
edges=[(0,1),(0,3),(1,4),(2,3),(2,4),(3,4),(0,2),(1,2)]
m=len(edges)
PV=parts(n)
def g(rho, p, z):
    # g_rho(p; z) = sum_{tau>=p} mu(p,tau) z^{|tau|} [tau|_T >= rho]
    tot=0
    for tau in PV:
        if not refine(p,tau): continue
        mu=mobius_V(p,tau)
        if mu==0: continue
        tend=canon([tau[0],tau[1],tau[2]])
        if not refine(rho,tend): continue
        tot+=mu*(z**len(set(tau)))
    return tot

# W as polynomial in z (list of coeffs)
def polys_add(a,b,s=1):
    L=max(len(a),len(b)); out=[0]*L
    for i in range(L):
        x=a[i] if i<len(a) else 0
        y=b[i] if i<len(b) else 0
        out[i]=x+s*y
    return out
def polys_shift(a,s):
    return [0]*s+a

Eset=set(tuple(sorted(e)) for e in edges)
def Eblock(p):
    # edges whose endpoints in same block of p
    c=0
    for (u,v) in edges:
        if p[u]==p[v]: c+=1
    return c

W={}
for rho in P3:
    for sig in P3:
        acc=[0]
        for p in PV:
            gp=g(rho,p,1)  # placeholder; need polynomial
            if gp==0: continue
            for q in PV:
                gq=g(sig,q,1)
                if gq==0: continue
                # feasible: E subset E(p) u E(q)
                ok=all(p[u]==p[v] or q[u]==q[v] for (u,v) in edges)
                if not ok: continue
                inter=Eblock(p)+Eblock(q)-m
                if inter<0: inter=0
                acc=polys_add(acc, polys_shift([gp*gq],inter))
        W[(rho,sig)]=acc
print('W(I,I) first 8 coeffs', W[((0,0,0),(0,0,0))][:8])

# direct T(z)
T=[0]*(2*n+1)
for mask in range(1<<m):
    lab=labels(n,edges,mask)
    if lab is None: continue
    lab2=labels(n,edges,(1<<m)-1-mask)
    if lab2 is None: continue
    s=SGN.get((tpart(lab),tpart(lab2)),0)
    if s==0: continue
    cA=len(set(lab)); cB=len(set(lab2))
    T[cA+cB]+=s
print('direct T nonzero:',[(i,c) for i,c in enumerate(T) if c])
# via K
Tvia=[0]*(2*n+1)
for rho in P3:
    for sig in P3:
        w=W[(rho,sig)]
        ks=KS[(rho,sig)]
        for j,c in enumerate(w):
            if c and j<len(Tvia): Tvia[j]+=ks*c
print('via K W:',[(i,c) for i,c in enumerate(Tvia) if c])
