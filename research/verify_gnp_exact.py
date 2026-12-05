# -*- coding: utf-8 -*-
# verify_gnp_exact.py : brute-force check of the product-structure formula for
# ratio = E[X^2]/E[X]^2 with X = #{A : |A|=k, e(A)=k} in G(n,p).  Enumerates ALL
# 2^{C(n,2)} graphs for tiny n and compares with r1619d_gnp_exact.run(n,k,p).
import sys, itertools
from math import lgamma, log, log1p, exp, comb

def lcomb(N, x): return lgamma(N+1)-lgamma(x+1)-lgamma(N-x+1)
def lbin(N, x, logp, logq): return lcomb(N, x) + x*logp + (N-x)*logq
def lsum(ts):
    m = max(ts)
    return m + log(sum(exp(t-m) for t in ts))

def formula(n, k, p):
    logp, logq = log(p), log1p(-p); logCnk = lcomb(n, k)
    def S_log(jmax, a, b):
        out=[]
        for j in range(jmax+1):
            lo=max(0,j-b); hi=min(a,j)
            out.append(lsum([lbin(a,e,logp,logq)+lbin(b,j-e,logp,logq) for e in range(lo,hi+1)]) if lo<=hi else float('-inf'))
        return out
    logp0=None; LW=[]; LP=[]
    for r in range(max(0,2*k-n), k+1):
        n11=r*(r-1)//2; m=k-r; a=r*m; b=m*(m-1)//2
        S=S_log(k,a,b)
        n11c=min(n11,k)+1
        lp0=lsum([lbin(n11,e,logp,logq)+S[k-e] for e in range(n11c)])
        lp2=lsum([lbin(n11,e,logp,logq)+2*S[k-e] for e in range(n11c)])
        if logp0 is None: logp0=lp0
        LW.append(lcomb(k,r)+lcomb(n-k,k-r)); LP.append(lp2)
    ratio=exp(lsum([LW[i]+LP[i] for i in range(len(LW))]) - (logCnk+2*logp0))
    return ratio, exp(logp0)

def brute(n, k, p):
    edges=list(itertools.combinations(range(n),2)); E=len(edges)
    sets=[frozenset(c) for c in itertools.combinations(range(n),k)]
    idx={v:i for i,v in enumerate(range(n))}
    num_sets=sum(1 for c in sets for _ in [0])
    # per set: bitmask of its C(k,2) internal edges
    setmask=[]
    for s in sets:
        m=0
        for i,u in enumerate(sorted(s)):
            for j,v in enumerate(sorted(s)):
                if u<v:
                    m |= 1 << edges.index((u,v))
        setmask.append(m)
    tot=0.0; s1=0.0; s2=0.0; Z=0.0
    for g in range(1<<E):
        w = p**bin(g).count('1') * (1-p)**(E-bin(g).count('1'))
        if w==0: continue
        X=0
        for m in setmask:
            c=bin(g & m).count('1')
            if c==k: X+=1
        tot+=w; s1+=w*X; s2+=w*X*X; Z+=w
    EX=s1/tot; EX2=s2/tot
    return EX2/EX**2, EX/comb(n,k), EX

n=6; k=4
for p in (0.2, 0.3):
    fr, p0f = formula(n,k,p)
    br, p0b, EXb = brute(n,k,p)
    print('n=%d k=%d p=%.2f  formula ratio=%.6f p0=%.6f | brute ratio=%.6f p0=%.6f EX=%.4f'
          % (n,k,p,fr,p0f,br,p0b,EXb), flush=True)
