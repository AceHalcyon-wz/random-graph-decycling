# -*- coding: utf-8 -*-
"""R1659 (1): subleading asymptotics of E X and E X^2 (CM model), d=3,4."""
import sys, math, json
from math import lgamma, log, exp
sys.stdout.reconfigure(encoding='utf-8')
LN2=log(2.0)
def log_dfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LN2-lgamma(mm//2+1)
def lse(vals):
    mx=max(vals); return mx+log(sum(exp(v-mx) for v in vals))
def alpha(d): return d/(2.0*d-2.0)
def rinf(d):
    a=alpha(d); b=1-a
    return -(d*b*LN2 + d*a*log(d*a) - d*a + 0.5*d*log(0.5*d) - 0.5*d - a*log(a) + a - d*log(d) + d)
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
def logQ(n,d,m,t):
    R=n-2*m+t; s1=d*(m-t); s2=d*t; s3=s1; s0=d*R
    if s1<0 or s0<0 or R<0: return None
    jlo=max(0,(s1+s2+s3-s0+1)//2); jhi=min(s1,s3)
    vals=[]
    for j in range(jlo,jhi+1):
        Rj=s1+s2+s3-2*j
        if (s0-Rj)%2: continue
        vals.append(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
                    +lgamma(s0+1)-lgamma(s0-Rj+1)+log_dfact(s0-Rj))
    if not vals: return None
    return lse(vals)-log_dfact(d*n)
def analyze(n,d):
    k=(d*n)//(2*d-2); m=n-k
    logEX=(lgamma(n+1)-lgamma(m+1)-lgamma(k+1))+(lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m))-log_dfact(d*n)
    terms=[]
    for t in range(0,m+1):
        if n-2*m+t<0: continue
        r=logQ(n,d,m,t)
        if r is None: continue
        lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
        terms.append((t,lNt+r))
    lm=max(x[1] for x in terms)
    logEX2=lm+log(sum(exp(x[1]-lm) for x in terms))
    return logEX,logEX2,len(terms)
from scipy.optimize import brentq
out={}
print('--- d=4 (H(b)-rinf=%.9f) ---'%(Hf(1/3)-rinf(4)))
rows4=[]
for n in [300,600,1200,2400,4800]:
    l1,l2,nt=analyze(n,4); Hr=Hf(1/3)-rinf(4)
    d1=(Hr-l1/n)*n; d2=(0.5753641526-l2/n)*n
    print('n=%5d nt=%4d  EX/n=%.9f dev1*n=%9.4f | EX2/n=%.9f dev2*n=%9.4f | ratio=%.6f'%(n,nt,l1/n,d1,l2/n,d2,exp(l2-2*l1)))
    rows4.append((n,d1,d2,exp(l2-2*l1)))
print()
print('--- d=3 (H(b)-rinf=%.9f, Psi_max=2(H-rinf)=%.9f) ---'%(Hf(1/4)-rinf(3),2*(Hf(1/4)-rinf(3))))
rows3=[]
for n in [200,400,800,1600]:
    if (3*n)%4: print('skip',n); continue
    l1,l2,nt=analyze(n,3); Hr=Hf(1/4)-rinf(3)
    d1=(Hr-l1/n)*n; d2=(2*Hr-l2/n)*n
    print('n=%5d nt=%4d  EX/n=%.9f dev1*n=%9.4f | EX2/n=%.9f dev2*n=%9.4f | ratio=%.6f'%(n,nt,l1/n,d1,l2/n,d2,exp(l2-2*l1)))
    rows3.append((n,d1,d2,exp(l2-2*l1)))
json.dump({'d4':rows4,'d3':rows3},open('logs/r1809_prefactor.json','w'),indent=1)
print('saved')
