
import sys,math,json
from math import lgamma,log,exp,comb
sys.stdout.reconfigure(encoding='utf-8')
def logZ(N,s):
    assert N%2==0 and 0<=s<=N//2, (N,s)
    lp=lgamma(N-s+1)-lgamma(N-2*s+1); q=(N-2*s)//2
    ldf=q*log(2)+lgamma(q+0.5)-0.5*log(math.pi) if q>0 else 0.0
    return lp+ldf
def pars(d,n):
    assert d*n%(2*d-2)==0
    k=d*n//(2*d-2); return k,n-k,d*n,d*(n-k)
def lam_cond_exact(d,n):
    k,m,N,s=pars(d,n); C2=comb(d,2); A=2*C2*C2; Zt=logZ(N,s)
    return (k*C2*exp(logZ(N-2,s)-Zt), comb(k,2)*A*exp(logZ(N-4,s)-Zt), k*m*A*exp(logZ(N-4,s-2)-Zt))
def lam_cm_exact(d,n):
    N=d*n; C2=comb(d,2); A=2*C2*C2
    return n*C2/(N-1), comb(n,2)*A/((N-1)*(N-3))
def alpha(d): return d/(2*d-2)
def closed(d):
    a=alpha(d); b=1-a; C2=d*(d-1)/2
    self_=C2*(1-2*b)/(d*a); aa=C2*C2*(1-2*b)**2/(d*d*a*a); ab=2*C2*C2*b/(d*d*a)
    lcm=(d*d-1)/4
    return lcm,self_,aa,ab, exp(lcm-(self_+aa+ab))
print('=== closed-form asymptotics vs exact finite-n (Z ratios) ===')
for d in (3,4,5,6,7,8):
    lcm,s_,aa_,ab_,R=closed(d)
    n=768 if d==3 else (768 if d==4 else 240)
    if (d*n)%(2*d-2): continue
    l1,l2,l3=lam_cond_exact(d,n); lc=sum(lam_cm_exact(d,n))
    print('d=%d closed: lcm=%.6f cond=%.6f (%.6f+%.6f+%.6f) R=%.6f | exact n=%d: lcm=%.6f cond=%.6f R=%.6f'%(
      d,lcm,s_+aa_+ab_,s_,aa_,ab_,R,n,lc,l1+l2+l3,exp(lc-l1-l2-l3)))
print()
print('=== finite-n prediction vs measured R_n ===')
far={r['n']:r for r in json.load(open('logs/r1705_far_floor.json'))}
d3raw={12:74.4,16:366.9,20:1872.5,24:9746.7,28:51546.5,32:275427.4,36:1480345.5,40:7918798.0}
def stats_d4(n,EX):
    k=4*n//6; m=n-k; C=comb(n,m)
    rs=(log(C)-log(EX))/n
    lc=sum(lam_cm_exact(4,n)); l1,l2,l3=lam_cond_exact(4,n)
    lnRpred=(lc-(l1+l2+l3))
    # measured lnR = (rateCM - rateSimple)*n
    rcm=-log(exp(4*m*log(2)+lgamma(4*k+1)+lgamma(2*n+1)-lgamma(k+1)-lgamma(4*n+1)))/n
    lnRmeas=(rcm-rs)*n
    return lnRpred,lnRmeas,exp(lnRpred),exp(lnRmeas)
print(' d=4   n   lnRpred  lnRmeas  Rpred   Rmeas')
for n in sorted(far):
    EX=far[n]['EX_raw']
    a,b,pa,pb=stats_d4(n,EX)
    print('     %3d  %8.5f %8.5f  %7.4f %7.4f'%(n,a,b,pa,pb))
print()
print(' d=3   n   lnRpred  lnRmeas  Rpred   Rmeas')
for n in sorted(d3raw):
    k=3*n//4; m=n-k; C=comb(n,m)
    rs=(log(C)-log(d3raw[n]))/n
    lc=sum(lam_cm_exact(3,n)); l1,l2,l3=lam_cond_exact(3,n)
    rcm=-log(exp(3*m*log(2)+lgamma(3*k+1)+lgamma(1.5*n+1)-lgamma(k+1)-lgamma(3*n+1)))/n
    lnRpred=lc-(l1+l2+l3); lnRmeas=(rcm-rs)*n
    print('     %3d  %8.5f %8.5f  %7.4f %7.4f'%(n,lnRpred,lnRmeas,exp(lnRpred),exp(lnRmeas)))
