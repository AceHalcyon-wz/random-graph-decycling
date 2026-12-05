
import sys,math,json
from math import lgamma,log,exp,comb
sys.stdout.reconfigure(encoding='utf-8')
def logZ(N,s):
    assert N%2==0 and 0<=s<=N//2, (N,s)
    lp = lgamma(N-s+1)-lgamma(N-2*s+1)
    q=(N-2*s)//2
    ldf = q*log(2)+lgamma(q+0.5)-0.5*log(math.pi) if q>0 else 0.0
    return lp+ldf
def pars(d,n):
    k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m
    assert d*n%(2*d-2)==0
    return k,m,N,s
def lam_cond(d,n):
    k,m,N,s=pars(d,n)
    C2=comb(d,2); A=2*C2*C2
    Zt=logZ(N,s)
    r_self=exp(logZ(N-2,s)-Zt); r_aa=exp(logZ(N-4,s)-Zt); r_ab=exp(logZ(N-4,s-2)-Zt)
    return k*C2*r_self, comb(k,2)*A*r_aa, k*m*A*r_ab, r_self,r_aa,r_ab
def lam_cm(d,n):
    N=d*n; C2=comb(d,2); A=2*C2*C2
    return n*C2/(N-1), comb(n,2)*A/((N-1)*(N-3))
out={}
for d,ns in ((4,[48,96,192,384,768,1536]),(3,[48,96,192,384,768,1536])):
    print('=== d=%d ==='%d); out[d]=[]
    for n in ns:
        l1,l2,l3,rs,raa,rab=lam_cond(d,n); lc=lam_cm(d,n); tot=sum(lc); lcond=l1+l2+l3
        Rp=exp(tot-lcond)
        out[d].append(dict(n=n,lamCM=tot,lamCond=lcond,R=Rp,parts=[l1,l2,l3],ratios=[rs,raa,rab]))
        print('n=%5d lam_CM=%.6f cond=%.6f (self %.4f + AA %.4f + AB %.4f)  R=%.6f  marg: self=%.7f AA=%.7f AB=%.7f'%(
          n,tot,lcond,l1,l2,l3,Rp,rs,raa,rab))
json.dump({str(k):v for k,v in out.items()},open('logs/r1720_Rinf.json','w'))
print()
print('=== consistency check: pair-probability sum vs direct count ===')
for d,n in ((4,384),(3,384)):
    k,m,N,s=pars(d,n); rs=exp(logZ(N-2,s)-logZ(N,s))
    print('d=%d n=%d  sum_AA=%.6f  direct=(N-2s)/2=%.6f  ratio=%.8f | sum_AB=%.6f direct=s=%.6f'%(
      d,n,comb(N-s,2)*rs,(N-2*s)/2, (comb(N-s,2)*rs)/((N-2*s)/2), comb(N-s,1)*s*rs, s))
