
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def Bcoef(d,k):
    if k==0: return 0.0
    lg=math.lgamma(k*(d-1)+1)-math.lgamma(k)-math.lgamma(k*(d-1)-k+2)
    return math.exp(k*math.log(d/2.0)-k*(d-1)*math.log(2.0)+lg)/k
def series_inv(a,N):
    inv=[0.0]*(N+1); inv[0]=1.0/a[0]
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n+1): s+=a[i]*inv[n-i]
        inv[n]=-s*inv[0]
    return inv
def series_mul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0.0: continue
        for j in range(N+1-i):
            bj=b[j]
            if bj: c[i+j]+=ai*bj
    return c
def series_sqrt(a,N):
    r=[0.0]*(N+1); r[0]=math.sqrt(a[0])
    for n in range(1,N+1):
        s=0.0
        for i in range(1,n): s+=r[i]*r[n-i]
        r[n]=(a[n]-s)/(2*r[0])
    return r
def Bscaled(d,N,rho):
    B=[0.0]*(N+1); sc=1.0
    for k in range(1,N+1):
        sc*=rho
        B[k]=Bcoef(d,k)*sc
    return B
def Fscaled(d,N,rho):
    B=Bscaled(d,N,rho)
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    G=series_mul(num,series_inv(den,N),N)
    return series_sqrt(G,N)
def rho_of(d): return 0.25*(d/(d-1))**(d-1)
def a_pred(d): return d/(2*d-2)*math.log(2*rho_of(d))
def lnU(d,n):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    rho=rho_of(d); N=k+4
    F=Fscaled(d,N,rho)
    lnck=math.lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=math.lgamma(d*k+1)-math.lgamma(2*k+1)-math.lgamma(d*k-2*k+1)
    lndf=math.lgamma(2*k+1)-k*math.log(2.0)-math.lgamma(k+1)
    return d*k*math.log(2.0)+lnck-lnC-lndf,k
print('--- convergence of lnU/n to -a_d ---')
out={}
for d,ns in ((3,(60,120,240,480,960)),(4,(60,120,240,480,960)),(5,(64,128,256,512,1024))):
    a=a_pred(d); out[str(d)]={'a':a,'rows':[]}
    print('d=%d  a_pred=%.6f  (rho=%.8f, 2rho=%.8f)'%(d,a,rho_of(d),2*rho_of(d)))
    for n in ns:
        l,k=lnU(d,n)
        out[str(d)]['rows'].append([n,k,l/n])
        print('   n=%4d k=%4d lnU/n=%.6f gap=%.6f'%(n,k,l/n,-l/n-a))
json.dump(out,open('logs/r1774_asym.json','w'),indent=1)
# ---- analytic tree-component rate lambda_d: unrooted tree EGF = B - B^2/2 (B = rooted tree EGF)
print()
print('--- analytic tree-vector rate lambda_d = E[#tree]/n (same conditional measure) ---')
lam={}
for d in (3,4,5,6):
    rho=rho_of(d); N=400
    B=Bscaled(d,N,rho)
    B2=series_mul(B,B,N)
    T=[B[i]-(B2[i]/2 if i>0 else 0.0) for i in range(N+1)]
    # #(k)= (2k-1)!! * k! [x^k] (T * F)  -> E[#tree] = that / U_count
    TF=series_mul(T,Fscaled(d,N,rho),N)
    k=200; nk=k*2*d//d if False else None
    # lambda_d = lim (1/n) * (E[#tree]) = alpha? use per-k: E[#tree]=(2k-1)!! k! [x^k](TF)/Z, Z=(2k-1)!!k![x^k]F
    # so E[#tree] = k![x^k](TF)/(k![x^k]F) = TF_k/F_k  ; n = k(2d-2)/d
    n_=k*(2*d-2)/d
    lam[d]=dict(lambda_per_n=TF[k]/Fscaled(d,N,rho)[k]/n_, lambda_per_k=TF[k]/Fscaled(d,N,rho)[k]/k, n=n_)
    print('  d=%d  E[#tree]/n -> %.6f   (per k: %.6f)  [measured R1653: 0.0458/0.0595/0.0646/0.0691]'%(d,lam[d]['lambda_per_n'],lam[d]['lambda_per_k']))
    print('       a_d/lambda_d = %.4f'%(a_pred(d)/lam[d]['lambda_per_n']))
json.dump(lam,open('logs/r1774_lambda_analytic.json','w'),indent=1)
# --- exact exponents table & sign flip crossing
print()
print('--- (A) exponent: H(b)-r_inf-a_d ; crossing d* ---')
def H(x): return -x*math.log(x)-(1-x)*math.log(1-x)
def rinf(d):
    al=d/(2*d-2)
    return -(d*(1-al)*math.log(2)+d*al*math.log(d*al)-d*al+(d/2)*math.log(d/2)-d/2-al*math.log(al)+al-d*math.log(d)+d)
def expo(d):
    al=d/(2*d-2); b=1-al
    return H(b)-rinf(d)-a_pred(d)
tab={}
for d in range(3,13):
    al=d/(2*d-2); tab[d]=dict(alpha=al,b=1-al,Hb=H(1-al),rinf=rinf(d),a=a_pred(d),expo=expo(d))
    print('d=%2d  H(b)=%.6f r_inf=%.6f a_d=%.6f  EXPO=%.6f'%(d,H(1-al),rinf(d),a_pred(d),expo(d)))
# real-d interpolation for crossing (use analytic continuation of binomial pgf: G(u)=((d-2+2u)/d)^d is fine for real d)
def expo_real(d):
    al=d/(2*d-2); b=1-al
    Hb=-b*math.log(b)-al*math.log(al)
    r=-(d*(1-al)*math.log(2)+d*al*math.log(d*al)-d*al+(d/2)*math.log(d/2)-d/2-al*math.log(al)+al-d*math.log(d)+d)
    rho=0.25*(d/(d-1))**(d-1); a=al*math.log(2*rho)
    return Hb-r-a
lo,hi=4.0,5.0
for _ in range(80):
    mid=(lo+hi)/2
    if expo_real(mid)>0: lo=mid
    else: hi=mid
print('crossing d* = %.6f  (expo(d*)=%.2e)'%(lo,expo_real(lo)))
tab['d_star']=lo
json.dump(tab,open('logs/r1774_expo.json','w'),indent=1)