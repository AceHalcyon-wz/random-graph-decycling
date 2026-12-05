
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
# F = (1-phi)^{-1/2}, phi = (d-1)B/(1+B)  (Bin(d,1/2) weights)  =>  F = sqrt((1+B)/(1+(2-d)B))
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
def Fscaled(d,N):
    # scaled by rho^k to avoid overflow: B~(x)=B(rho x)
    rho=0.25*(d/(d-1))**(d-1)
    B=[0.0]*(N+1); sc=1.0
    for k in range(1,N+1):
        sc*=rho
        B[k]=Bcoef(d,k)*sc
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    G=series_mul(num,series_inv(den,N),N)
    return series_sqrt(G,N),rho
def lnU(d,n):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    N=k+4
    F,rho=Fscaled(d,N)
    lnck=math.lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=math.lgamma(d*k+1)-math.lgamma(2*k+1)-math.lgamma(d*k-2*k+1)
    lndf=math.lgamma(2*k+1)-k*math.log(2.0)-math.lgamma(k+1)
    return d*k*math.log(2.0)+lnck-lnC-lndf,k
print('--- check vs r1773 exact-formula values ---')
for (d,n,ref) in ((3,36,-0.06530),(3,60,-0.07242),(4,60,-0.09585),(4,30,-0.08426)):
    l,k=lnU(d,n); print('  d=%d n=%d k=%d  lnU/n=%.6f  ref=%.6f'%(d,n,k,l/n,ref))
print()
print('--- convergence to analytic a_d ---')
out={}
for d in (3,4,5,6):
    alpha=d/(2*d-2); rho=0.25*(d/(d-1))**(d-1); a=alpha*math.log(2*rho)
    out[d]=dict(a=a,rho=rho,lns=[])
    print('d=%d  a_pred=%.6f'%(d,a))
    for n in (60,120,240,480,960,1920):
        if (2*d-2)*(d*n)//(2*d-2)!=d*n: continue
        try:
            l,k=lnU(d,n)
        except Exception as e:
            print('   n=%d failed %s'%(n,e)); continue
        out[d]['lns'].append([n,math.log(-1)*0+ l/n])
        print('   n=%4d k=%4d lnU/n=%.6f  gap=%.6f'%(n,k,l/n,-l/n-a))
json.dump(out,open('logs/r1774_asym.json','w'),indent=1)
