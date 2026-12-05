# -*- coding: utf-8 -*-
"""piece-by-piece Stirling residual analysis at the (lattice) saddle: find the missing 1/sqrt(n)."""
import sys
from math import lgamma, log, exp
sys.stdout.reconfigure(encoding='utf-8')
LN2=log(2.0)
def logdfact(mm):
    if mm<=0: return 0.0
    return lgamma(mm+1)-0.5*mm*LN2-lgamma(mm//2+1)
def Hf(x): return 0.0 if x<=0 or x>=1 else -x*log(x)-(1-x)*log(1-x)
d=4; a=d/(2*d-2); b=1-a
print('d=%d b=%.6f'%(d,b))
for n in [300,600,1200,2400]:
    k=int(round(a*n)); m=n-k; N=d*n
    # lattice saddle by 2-D refine: t near b^2 n, j near (4/9)n
    best=None
    for t in range(int(b*b*n)-6, int(b*b*n)+7):
        for j in range(int(4*n/9)-8, int(4*n/9)+9):
            s1=d*(m-t); s2=d*t; s3=s1; R=n-2*m+t; s0=d*R; Rj=s1+s2+s3-2*j
            if s1<0 or s0<0 or R<0 or Rj>s0 or (s0-Rj)%2 or j>s1: continue
            v=(lgamma(s1+1)+lgamma(s3+1)-lgamma(j+1)-lgamma(s1-j+1)-lgamma(s3-j+1)
               +lgamma(s0+1)-lgamma(s0-Rj+1)+logdfact(s0-Rj))
            # N_t
            v+=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
            if best is None or v>best[0]: best=(v,t,j,s1,s3,s0,Rj,s2)
    lw,t,j,s1,s3,s0,Rj,s2=best
    lNt=(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1))+(lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1))+(lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1))
    tau=t/n; w=j/n; sig=d*(b-tau); rho=d*(1-2*b+tau); r=2*sig+d*tau-2*w; lam=rho-r
    print(' n=%4d t=%d j=%d  tau=%.6f w=%.6f sig=%.6f rho=%.6f r=%.6f lam=%.6f'%(n,t,j,tau,w,sig,rho,r,lam))
    pieces={
     'C(n,m)': (lgamma(n+1)-lgamma(m+1)-lgamma(k+1), n*Hf(b)-0.5*log(2*3.141592653589793*n*b*(1-b))),
     'C(m,t)': (lgamma(m+1)-lgamma(t+1)-lgamma(m-t+1), b*n*Hf(tau/b)-0.5*log(2*3.141592653589793*b*n*(tau/b)*(1-tau/b))),
     'C(n-m,m-t)': (lgamma(n-m+1)-lgamma(m-t+1)-lgamma(n-2*m+t+1), (1-b)*n*Hf((b-tau)/(1-b))-0.5*log(2*3.141592653589793*(1-b)*n*((b-tau)/(1-b))*(1-(b-tau)/(1-b)))),
     '(s1)_j': (lgamma(s1+1)-lgamma(s1-j+1), None),
     'C(s3,j)': (lgamma(s3+1)-lgamma(j+1)-lgamma(s3-j+1), sig*n*Hf(w/sig)-0.5*log(2*3.141592653589793*sig*n*(w/sig)*(1-w/sig))),
     '(s0)_Rj': (lgamma(s0+1)-lgamma(s0-Rj+1), None),
     'dfact(s0-Rj)': (logdfact(s0-Rj), None),
     '-dfact(dn)': (-logdfact(N), None),
    }
    for name,(got,pred) in pieces.items():
        if pred is None: continue
        print('   %-14s got=%14.6f pred=%14.6f  resid=%+.6f  (pred/n... )'%(name,got,pred,got-pred))
    # entropy parts for the None ones, computed as (n*ent + 1/2 ln n coeff + const)
    sig_n=sig*n; rho_n=rho*n; r_n=r*n; lam_n=lam*n; w_n=w*n
    g1=lgamma(s1+1)-lgamma(s1-j+1)
    p1 = w_n*log(sig_n) - (sig_n-w_n)*log((sig_n-w_n)/sig_n) - w_n   # entropy-ish: wn ln(sig n) - (sig-w)n ln(1-w/sig) - wn
    print('   %-14s got=%14.6f mod=%14.6f  resid=%+.6f   [half-log: %.6f]'%('(s1)_j',g1,p1,g1-p1,0.5*log(sig/(sig-w))))
    g2=lgamma(s0+1)-lgamma(s0-Rj+1)
    p2 = rho_n*log(rho_n) - lam_n*log(lam_n) - r_n
    print('   %-14s got=%14.6f mod=%14.6f  resid=%+.6f   [half-log: %.6f]'%('(s0)_Rj',g2,p2,g2-p2,0.5*log(rho/lam)))
    g3=logdfact(s0-Rj); p3=0.5*lam_n*log(lam_n)-0.5*lam_n
    print('   %-14s got=%14.6f mod=%14.6f  resid=%+.6f   [const: %.6f]'%('dfact(lam n)',g3,p3,g3-p3,0.5*LN2))
    g4=-logdfact(N); p4=-(0.5*N*log(N)-0.5*N)
    print('   %-14s got=%14.6f mod=%14.6f  resid=%+.6f   [const: %.6f]'%('-dfact(dn)',g4,p4,g4-p4,-0.5*LN2))
    # total residual after subtracting ln n terms: expected total = -2 ln n + c
    tot=lw-( n*(Hf(b)+b*Hf(tau/b)+(1-b)*Hf((b-tau)/(1-b))+2*sig*Hf(w/sig)+(w*log(w)-w)+rho*Hf(r/rho)+r*log(r)-r+0.5*lam*(log(lam)-1)-0.5*d*(log(d)-1)) )
    print('   TOTAL logW - n*Psi = %+.6f   vs -2ln n = %+.6f  ⟹ const=%.6f'%(tot,-2*log(n),tot+2*log(n)))
