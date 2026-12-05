import sys, math, json
from math import lgamma, log, exp, comb
sys.stdout.reconfigure(encoding='utf-8')
def logZ(N,s):
    assert N%2==0 and 0<=s<=N//2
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
def H(x): return -x*math.log(x)-(1-x)*math.log(1-x)
def rho_d(d): return 0.25*(d/(d-1.0))**(d-1)
def a_d(d): return (d/(2*d-2))*math.log(2*rho_d(d))
def rinf(d):
    al=d/(2*d-2); be=1-al
    return -(d*be*math.log(2)+d*al*math.log(d*al)-d*al+(d/2.0)*math.log(d/2.0)-d/2.0-al*math.log(al)+al-d*math.log(d)+d)
def Bcoef(d,k):
    lg=lgamma(k*(d-1)+1)-lgamma(k)-lgamma(k*(d-1)-k+2)
    return exp(k*math.log(d/2.0)-k*(d-1)*math.log(2.0)+lg)/k
def smul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0.0: continue
        for j in range(N+1-i):
            bj=b[j]
            if bj: c[i+j]+=ai*bj
    return c
def sinv(a,N):
    inv=[0.0]*(N+1); inv[0]=1.0/a[0]
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n+1): s+=a[i]*inv[n-i]
        inv[n]=-s*inv[0]
    return inv
def ssqrt(a,N):
    r=[0.0]*(N+1); r[0]=math.sqrt(a[0])
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n): s+=r[i]*r[n-i]
        r[n]=(a[n]-s)/(2*r[0])
    return r
def U_exact(d,n):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    rho=rho_d(d); N=k+3
    B=[0.0]*(N+1); sc=1.0
    for i in range(1,N+1):
        sc*=rho; B[i]=Bcoef(d,i)*sc
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    F=ssqrt(smul(num,sinv(den,N),N),N)
    lnck=lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=lgamma(d*k+1)-lgamma(2*k+1)-lgamma(d*k-2*k+1)
    lndf=lgamma(2*k+1)-k*math.log(2.0)-lgamma(k+1)
    return exp(d*k*math.log(2.0)+lnck-lnC-lndf)
def log_dfact(m):
    # ln (m-1)!! for m>=1 even-or-odd stub count m (number of perfect matchings on m stubs)
    assert m%2==0 and m>=2
    return lgamma(m+1)-0.5*m*math.log(2.0)-lgamma(m//2+1)
def EX_CM(d,n):
    k,m,N,_=pars(d,n)
    # p = P(no B-internal pairing) = (dk)_{dm} (dk-dm-1)!! / (dn-1)!!
    dm=d*m; dk=d*k
    lnp=(lgamma(dk+1)-lgamma(dk-dm+1))+log_dfact(dk-dm)-log_dfact(d*n)
    return exp(lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1)+lnp)
print('=== theory at (d,n) of the enumeration jobs ===')
res={}
for (n,d) in [(16,5),(24,5),(15,6),(20,6)]:
    k,m,N,_=pars(d,n)
    lc=sum(lam_cm_exact(d,n)); l1,l2,l3=lam_cond_exact(d,n)
    lnR=lc-(l1+l2+l3)
    EXcm=EX_CM(d,n); U=U_exact(d,n)
    row=dict(n=n,d=d,k=k,m=m,lnRpred=lnR,Rpred=exp(lnR),EX_CM=EXcm,EX_simple_pred=exp(lnR)*EXcm,
             U=U,EX_pf_cm=EXcm*U)
    res[(d,n)]=row
    print('d=%d n=%2d k=%2d m=%2d Rpred=%.5f  E_CM[Xraw]=%.5g  E_simple[Xraw]pred=%.5g  U=%.5f  E_CM[Xpf]=%.4g'%(
        d,n,k,m,exp(lnR),EXcm,row['EX_simple_pred'],U,row['EX_pf_cm']))
print()
print('asymptotic: R_inf(5)=%.6f R_inf(6)=%.6f ; a_5=%.6f a_6=%.6f ; rinf5=%.6f rinf6=%.6f'%(
    exp(-0.24), 0.329193, a_d(5), a_d(6), rinf(5), rinf(6)))
for d in (5,6):
    print('d=%d  H(b)-r_inf=%.6f  EXPO=%.6f'%(d,H(1-d/(2*d-2))-rinf(d),H(1-d/(2*d-2))-rinf(d)-a_d(d)))
json.dump({('%d_%d'%(k[0],k[1])):v for k,v in res.items()}, open('logs/r1655_theory.json','w'), indent=1)
print('saved logs/r1655_theory.json')
