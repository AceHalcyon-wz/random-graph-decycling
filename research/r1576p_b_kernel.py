# -*- coding: utf-8 -*-
# R1576p-B: structure of the graded kernel g_rho(pi;z) and the W-layering (task-7, task 1b)
# Fresh engine; reuses only Mobius/labeller from research/r1576a_graded.py.
import itertools, random, json
from fractions import Fraction
import sympy as sp
Z=sp.Symbol('z')

def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res
def nblocks(pi): return len(set(pi))
def mobius(pi,tau):
    for i in range(len(pi)):
        for j in range(len(pi)):
            if pi[i]==pi[j] and tau[i]!=tau[j]: return 0
    bs={}
    for i,b in enumerate(tau): bs.setdefault(b,[]).append(i)
    val=1
    for b,vs in bs.items():
        k=len({pi[v] for v in vs}); f=1
        for t in range(2,k): f*=t
        val*=((-1)**(k-1))*f
    return val
def finer(a,b):
    for i in range(len(a)):
        for j in range(len(a)):
            if a[i]==a[j] and b[i]!=b[j]: return False
    return True
def tcoarser(rho,tau,terms):
    for i in range(len(rho)):
        for j in range(len(rho)):
            if rho[i]==rho[j] and tau[terms[i]]!=tau[terms[j]]: return False
    return True
def trad(lab,terms):
    t=[lab[q] for q in terms]
    m={}; out=[]
    for a in t:
        if a not in m: m[a]=len(m)
        out.append(m[a])
    return tuple(out)
def join3(a,b):  # join of two terminal partitions (as block-labelled tuples)
    # union-find over 0..2
    p=list(range(3))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    def u(x,y):
        x,y=f(x),f(y)
        if x!=y: p[x]=y
    for P in (a,b):
        for i in range(3):
            for j in range(3):
                if P[i]==P[j]: u(i,j)
    m={}; out=[]
    for i in range(3):
        r=f(i)
        if r not in m: m[r]=len(m)
        out.append(m[r])
    return tuple(out)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAMES=['I','T1','T2','P','S']
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}
K=[[0]*5 for _ in range(5)]
for rho in range(5):
    for sig in range(5):
        K[rho][sig]=sum(s*mobius(TP[a],TP[rho])*mobius(TP[b],TP[sig]) for (a,b),s in SGN.items())

# ---------- atom-Bell closed form for g ----------
def g_atoms(k, a, rho_idx):
    """g_rho(pi;z) with |pi|=k, pi|_T=a:  atoms = join(a,rho) groups (weight #pi-blocks merged)
       plus k-|a| singletons.  Sum over set partitions of atoms of z^#blocks prod (-1)^(S-1)(S-1)!"""
    aa=TP[a] if isinstance(a,int) else a
    rr=TP[rho_idx] if isinstance(rho_idx,int) else rho_idx
    j=join3(aa,rr)
    # group sizes: for each block of j, count blocks of a lying inside it
    sizes={}
    for i in range(3):
        b=j[i]
        sizes.setdefault(b,set()).add(aa[i])
    w=[len(v) for v in sizes.values()]        # terminal atoms by weight
    w+= [1]*(k-len(set(aa)))                  # non-terminal pi-blocks
    j_=len(w)
    # DP over subsets
    N=1<<j_
    blk=[0]*N
    for mask in range(1,N):
        S=sum(w[i] for i in range(j_) if mask>>i&1)
        f=1
        for t in range(2,S): f*=t
        blk[mask]=((-1)**(S-1))*f
    F=[0]*N; F[0]=1
    for mask in range(1,N):
        low=mask&-mask
        rest=mask^low
        sub=rest
        tot=0
        while True:
            B=sub|low
            tot+=blk[B]*F[mask^B]
            if sub==0: break
            sub=(sub-1)&rest
        F[mask]=tot
    # convert to poly in z: recursion above counted z per block -> redo with polynomial
    P=[None]*N; P[0]=sp.Integer(1)
    for mask in range(1,N):
        low=mask&-mask; rest=mask^low; sub=rest
        tot=sp.Integer(0)
        while True:
            B=sub|low
            tot+=blk[B]*Z*P[mask^B]
            if sub==0: break
            sub=(sub-1)&rest
        P[mask]=tot
    return sp.expand(P[N-1])

def g_brute(P_list,pi,rho_idx,terms):
    tot=sp.Integer(0)
    for tau in P_list:
        mu=mobius(pi,tau)
        if mu==0: continue
        if not tcoarser(TP[rho_idx],tau,terms): continue
        tot+=mu*Z**nblocks(tau)
    return sp.expand(tot)

# ================= verify (i): g closed form =================
print("=== (1b-i) g_rho(pi;z) depends only on (|pi|, pi|_T) :: closed form check ===")
allok=True; cnt=0
for n in (5,6):
    P=partitions_of(n); terms=(0,1,2)
    for pi in P:
        k=nblocks(pi); a=trad(pi,terms)
        for ri in range(5):
            gb=g_brute(P,pi,ri,terms)
            ga=g_atoms(k,a,ri)
            cnt+=1
            if sp.expand(gb-ga)!=0:
                allok=False; print("MISMATCH n=%d pi=%s a=%s rho=%s  brute=%s atoms=%s"%(n,pi,a,NAMES[ri],gb,ga))
print("checked",cnt,"(n in {5,6}, all pi, all rho): all match =",allok)
# show the closed forms for k=3 and k=4 by (a,rho)
print()
print("closed forms g_rho(pi;z) for k=3, k=4, by a and rho (weights via atom DP):")
for k in (3,4):
    for a in range(5):
        row=[]
        for ri in range(5):
            row.append("%s:%s"%(NAMES[ri], sp.factor(g_atoms(k,a,ri))))
        print("  k=%d a=%-2s "%(k,NAMES[ri*0+list(range(5))[0]] if False else NAMES[a])+" | ".join(row))
