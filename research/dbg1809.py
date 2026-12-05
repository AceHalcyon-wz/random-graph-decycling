# -*- coding: utf-8 -*-
import sys
sys.path.insert(0,'research')
sys.stdout.reconfigure(encoding='utf-8')
import importlib.util, math
from math import lgamma, log, exp
spec=importlib.util.spec_from_file_location("r1803","research/r1803_exact_bign.py")
# avoid executing its job list: read source, strip after 'jobs='
src=open('research/r1803_exact_bign.py').read().split('jobs=')[0]
ns={}
exec(compile(src,'r1803','exec'),ns)
logQ=ns['logQ']; log_dfact=ns['log_dfact']; lse=ns['lse']
def logQ_term(n,d,m,t,j):
    s1=d*(m-t); s3=d*(m-t); s2=d*t; s0=d*(n-2*m+t)
    Rj=s1+s2+s3-2*j
    if Rj>s0 or (s0-Rj)%2 or Rj<0 or j<0 or j>s1 or j>s3: return None
    v = lgamma(s1+1)-lgamma(j+1)-lgamma(s1-j+1) + lgamma(s3+1)-lgamma(j+1)-lgamma(s3-j+1)
    v += lgamma(s0+1)-lgamma(s0-Rj+1) + log_dfact(s0-Rj)
    return v
n,d=300,4
k=(d*n)//(2*d-2); m=n-k
print('n,d,k,m',n,d,k,m)
# compare per (t,j)
bad=0
for t in [0,10,33,60,100]:
    js=[j for j in range(0,d*(m-1)+1) if logQ_term(n,d,m,t,j) is not None]
    if not js: print('t',t,'none'); continue
    vv=[logQ_term(n,d,m,t,j) for j in js]
    mine=lse(vv)-log_dfact(d*n)
    theirs=logQ(n,d,m,t)
    print('t=%3d  jrange %d..%d  mine=%.6f theirs=%.6f diff=%.3e'%(t,min(js),max(js),mine,theirs,mine-theirs))
# totals
def total(n,d,expand_j=None):
    k=(d*n)//(2*d-2); m=n-k
    terms=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        r=logQ(n,d,m,t)
        if r is None: continue
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        terms.append(lNt+r)
    lmax=max(terms); return lmax+log(sum(exp(x-lmax) for x in terms)), len(terms)
tot,nt=total(n,d)
print('theirs-style total',tot,'nt',nt,'per n',tot/n)
