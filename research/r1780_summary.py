
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def H(x): return -x*math.log(x)-(1-x)*math.log(1-x)
def b_of(d): return 1.0-d/(2*d-2)
def rinf(d):
    al=d/(2*d-2); be=1-al
    return -(d*be*math.log(2)+d*al*math.log(d*al)-d*al+(d/2.0)*math.log(d/2.0)-d/2.0-al*math.log(al)+al-d*math.log(d)+d)
def rho_d(d): return 0.25*(d/(d-1.0))**(d-1)
def xstar(d):
    B=1.0/(d-2)
    Gp=(d/2.0)*((1+B)/2.0)**(d-1)
    return B/Gp
def a_route1(d): return (d/(2*d-2))*math.log(2*rho_d(d))
def a_route2(d): return (d/(2*d-2))*(d*H(2.0/d)+math.log(xstar(d))-(d-1)*math.log(2))
def a_closed(d): return d/2*math.log(d/(d-1.0))-d*math.log(2)/(2*(d-1))
print('=== a_d: three forms ===')
for d in range(3,13):
    print('  d=%2d  a=%.9f  route2=%.9f  closed=%.9f  maxdiff=%.2e  rho=%.9f  2rho=%.9f  x*=%.9f'%(
        d,a_route1(d),a_route2(d),a_closed(d),max(abs(a_route1(d)-a_route2(d)),abs(a_route1(d)-a_closed(d))),rho_d(d),2*rho_d(d),xstar(d)))
print('  a_inf=%.9f'%(0.5-math.log(2)/2))
print()
print('=== EXPO table (exact) ===')
expo={}
for d in range(3,13):
    e=H(b_of(d))-rinf(d)-a_route1(d); expo[d]=e
    print('  d=%2d H(b)=%.9f rinf=%.9f a=%.9f EXPO=%+.9f'%(d,H(b_of(d)),rinf(d),a_route1(d),e))
# root for real d
def expo_real(d):
    al=d/(2*d-2)
    Hd=-al*math.log(al)-(1-al)*math.log(1-al)
    # rinf generalized
    be=1-al
    r=-(d*be*math.log(2)+d*al*math.log(d*al)-d*al+(d/2.0)*math.log(d/2.0)-d/2.0-al*math.log(al)+al-d*math.log(d)+d)
    a=al*math.log(2*rho_d(d))
    return Hd-r-a
lo,hi=4.0,5.0
for _ in range(200):
    mid=(lo+hi)/2
    if expo_real(mid)>0: lo=mid
    else: hi=mid
print('  sign flip d*=%.9f  expo(d*)=%.3e  expo(4)=%+.6f expo(5)=%+.6f'%((lo+hi)/2,expo_real((lo+hi)/2),expo_real(4.0),expo_real(5.0)))
print()
print('=== convergence: lnU/n vs -a_d (exact series) ===')
def Bcoef(d,k):
    lg=math.lgamma(k*(d-1)+1)-math.lgamma(k)-math.lgamma(k*(d-1)-k+2)
    return math.exp(k*math.log(d/2.0)-k*(d-1)*math.log(2.0)+lg)/k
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
def lnUoverN(d,n):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    rho=rho_d(d); N=k+2
    B=[0.0]*(N+1); sc=1.0
    for i in range(1,N+1):
        sc*=rho; B[i]=Bcoef(d,i)*sc
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    F=ssqrt(smul(num,sinv(den,N),N),N)
    lnck=math.lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=math.lgamma(d*k+1)-math.lgamma(2*k+1)-math.lgamma(d*k-2*k+1)
    lndf=math.lgamma(2*k+1)-k*math.log(2.0)-math.lgamma(k+1)
    return (d*k*math.log(2.0)+lnck-lnC-lndf)/n
tab={}
for d,ns in ((3,[60,120,240,480,960]),(4,[60,120,240,480]),(5,[64,128,256,512,1024]),(6,[50,100,200,400])):
    row=[]
    for n in ns:
        v=lnUoverN(real_d:=d,n); gap=v+a_route1(d); row.append((n,v,gap))
        print('  d=%d n=%4d lnU/n=%.6f  gap=%.6f'%(d,n,v,gap))
    tab[d]=row
print()
print('=== finite-n U_n exact vs a few measured (r1763) ===')
def Uexact(d,n):
    k=(d*n)//(2*d-2)
    rho=rho_d(d); N=k+2
    B=[0.0]*(N+1); sc=1.0
    for i in range(1,N+1):
        sc*=rho; B[i]=Bcoef(d,i)*sc
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    F=ssqrt(smul(num,sinv(den,N),N),N)
    lnck=math.lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=math.lgamma(d*k+1)-math.lgamma(2*k+1)-math.lgamma(d*k-2*k+1)
    lndf=math.lgamma(2*k+1)-k*math.log(2.0)-math.lgamma(k+1)
    return math.exp(d*k*math.log(2.0)+lnck-lnC-lndf)
for d,ns in ((3,[20,28,36,44,52,60]),(4,[12,15,18,21,24,27,30,36,42,48,60]),(5,[16,24,32,40]),(6,[15,25,35,45])):
    print('  d=%d : '%d + '  '.join('n=%d U=%.6f'%(n,Uexact(d,n)) for n in ns))
json.dump({'expo':{str(k):v for k,v in expo.items()},'astar':{str(d):a_route1(d) for d in range(3,13)},
           'convergence':{str(d):tab[d] for d in tab},'dstar':(lo+hi)/2,
           'rho':{str(d):rho_d(d) for d in range(3,13)},'xstar':{str(d):xstar(d) for d in range(3,13)}},
          open('logs/r1780_exact_summary.json','w'),indent=1)
print('saved logs/r1780_exact_summary.json')
