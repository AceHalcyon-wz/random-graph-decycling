# -*- coding: utf-8 -*-
# R1576p-A: K-collapse of the graded double-partition identity (task-7, task 1a)
# Engine written fresh; ONLY the Mobius/labeller helpers are reused from research/r1576a_graded.py
# (Partition-lattice Mobius mu(pi,tau) = prod_{B in tau} (-1)^{b_B-1}(b_B-1)!).
import itertools, random, json, sys
from fractions import Fraction
import sympy as sp

Z = sp.Symbol('z')

def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res

def nblocks(pi): return len(set(pi))

def mobius(pi,tau):
    """mu_{Pi(n)}(pi,tau); 0 unless pi <= tau (pi finer)."""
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

# ---------- Pi_3 elements: order [I, T1, T2, P, S]  (as in r1576a_graded.py TP) ----------
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
NAMES=['I','T1','T2','P','S']
# sgn(alpha,beta): +[S,I] -[P,T1] -[P,T2] -[T1,T2]
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}

def mu3(a,b):  # a<=b
    return mobius(TP[a] if isinstance(a,int) else a, TP[b] if isinstance(b,int) else b)

# ---------- (1a) K table by brute force ----------
def K_table():
    K=[[0]*5 for _ in range(5)]
    for rho in range(5):
        for sig in range(5):
            tot=0
            for (a,b),s in SGN.items():
                tot+=s*mobius(TP[a],TP[rho])*mobius(TP[b],TP[sig])
            K[rho][sig]=tot
    return K

K=K_table()
print("=== (1a) K(rho,sigma) = sum_{alpha,beta} sgn(alpha,beta) mu_3(alpha,rho) mu_3(beta,sigma) ===")
print("rows=rho (I,T1,T2,P,S), cols=sigma (I,T1,T2,P,S)")
hdr="      "+"".join("%5s"%n for n in NAMES)
print(hdr)
for r in range(5):
    print("%5s "%NAMES[r]+"".join("%5d"%K[r][c] for c in range(5)))
nz=[(NAMES[r],NAMES[c],K[r][c]) for r in range(5) for c in range(5) if K[r][c]!=0]
print("support (%d entries):"%len(nz), nz)
M=sp.Matrix(K)
print("rank over Q =", M.rank())
print("rowspace basis relations:")
rows=[sp.Matrix([K[r]]) for r in range(5)]
for r in range(5):
    for s in range(5):
        pass
# explicit null relations among rows
ns=M.T.nullspace()  # rows of M are... rank of M; use column nullspace for left relations
print("left-nullspace (relations sum_r c_r row_r = 0):", M.T.nullspace())
print("column support: columns that are zero:", [NAMES[c] for c in range(5) if all(K[r][c]==0 for r in range(5))])

# symmetrized collapse using W(rho,sig)=W(sig,rho) at x=y=z
print()
print("=== symmetrized K (only pairs with W-symmetry): T(z) = sum_{rho<=sig} Ksym * W ===")
for r in range(5):
    for s in range(r,5):
        if K[r][s]==0 and K[s][r]==0: continue
        if r==s: coef=K[r][r]; print("   %+d * W(%s,%s)"%(coef,NAMES[r],NAMES[r]))
        else:
            coef=K[r][s]+K[s][r]; print("   %+d * W(%s,%s)"%(coef,NAMES[r],NAMES[s]))

json.dump({'K':K,'K_nz':nz,'rank':int(M.rank())}, open('research/r1576p_a_kernel.json','w'), indent=1)
print("saved research/r1576p_a_kernel.json")
