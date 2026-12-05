
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
def Bcoef(d,k):
    lg=math.lgamma(k*(d-1)+1)-math.lgamma(k)-math.lgamma(k*(d-1)-k+2)
    return math.exp(k*math.log(d/2.0)-k*(d-1)*math.log(2.0)+lg)/k
def smul(a,b,N):
    c=[0.0]*(N+1)
    for i in range(N+1):
        ai=a[i]
        if ai==0: continue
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
def Fseries(d,N,rho):
    B=[0.0]*(N+1); sc=1.0
    for k in range(1,N+1):
        sc*=rho; B[k]=Bcoef(d,k)*sc
    num=[0.0]*(N+1); num[0]=1.0
    for i in range(1,N+1): num[i]=B[i]
    den=[0.0]*(N+1); den[0]=1.0
    for i in range(1,N+1): den[i]=(2-d)*B[i]
    return ssqrt(smul(num,sinv(den,N),N),N)
def rho_of(d): return 0.25*(d/(d-1))**(d-1)
def Uexact(d,n):
    k=(d*n)//(2*d-2); assert (2*d-2)*k==d*n
    rho=rho_of(d); F=Fseries(d,k+3,rho)
    lnck=math.lgamma(k+1)+math.log(abs(F[k]))-k*math.log(rho)
    lnC=math.lgamma(d*k+1)-math.lgamma(2*k+1)-math.lgamma(d*k-2*k+1)
    lndf=math.lgamma(2*k+1)-k*math.log(2.0)-math.lgamma(k+1)
    return math.exp(d*k*math.log(2.0)+lnck-lnC-lndf),k
# compare exact formula with r1763 measured U for d=5,6 (and d=4 big n)
meas=[]
try:
    for line in open('logs/r1763_upf_gen.jsonl',encoding='utf-8'):
        line=line.strip()
        if not line: continue
        try: meas.append(json.loads(line))
        except: pass
except FileNotFoundError:
    print('no r1763 file')
print('--- exact closed form vs measured U (r1763) ---')
for r in meas:
    d=r.get('d'); n=r.get('n'); U=r.get('U')
    if d is None or n is None: continue
    try:
        ex,k=Uexact(int(d),int(n))
    except AssertionError:
        print('  skip d=%s n=%s (not a valid point)'%(d,n)); continue
    print('  d=%s n=%3d U=%.6f  exact=%.6f  ratio=%.4f'%(d,n,U,ex,ex/U))
print()
print('--- two closed forms for a_d must agree ---')
def H(x): return -x*math.log(x)-(1-x)*math.log(1-x)
for d in range(3,13):
    al=d/(2*d-2)
    a1=al*math.log(2*rho_of(d))
    Pstar=1.0/(d-2)
    Gp=lambda u: (d/2.0)*((1+u)/2.0)**(d-1)
    rho_half=Pstar/Gp(Pstar)
    a2=al*((d-1)*math.log(2)-math.log(rho_half)-d*H(2.0/d))
    a3=d/2*math.log(d/(d-1))-d*math.log(2)/(2*(d-1))
    print('  d=%2d  al*ln(2rho)=%.9f   (exponent route)=%.9f   closed=%.9f   diff=%.2e'%(d,a1,a2,a3,abs(a1-a2)))
