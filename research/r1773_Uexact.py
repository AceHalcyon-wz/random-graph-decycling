
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
# ---------- exact sampler formula: U_n = 2^{dk} * k! [x^k] F  / ( C(dk,2k) * (2k-1)!! ),
#   F = exp(Utilde), Utilde = -(1/2) ln(1-phi), phi = x G''(B), B = x G'(B), G = pgf of Bin(d,1/2)
def egf_half(d,N):
    Gp=[0.0]*(N+1); Gpp=[0.0]*(N+1)
    for j in range(d):
        Gp[j]=(j+1)*math.comb(d,j+1)/2**d
    for j in range(d-1):
        Gpp[j]=(j+2)*(j+1)*math.comb(d,j+2)/2**d
    def smul(a,b):
        c=[0.0]*(N+1)
        for i,x in enumerate(a):
            if x==0.0: continue
            for j in range(N+1-i):
                y=b[j]
                if y: c[i+j]+=x*y
        return c
    def comp(coef,B):
        out=[0.0]*(N+1); p=[0.0]*(N+1); p[0]=1.0
        for j,cf in enumerate(coef):
            if cf:
                for i in range(N+1): out[i]+=cf*p[i]
            p=smul(p,B)
        return out
    B=[0.0]*(N+1)
    for _ in range(3000):
        ph=comp(Gp,B)
        new=[0.0]*(N+1)
        for i in range(N): new[i+1]=ph[i]
        diff=max(abs(new[i]-B[i]) for i in range(N+1))
        B=new
        if diff<1e-19: break
    phb=comp(Gpp,B)
    phi=[0.0]*(N+1)
    for i in range(N): phi[i+1]=phb[i]
    Ut=[0.0]*(N+1); cur=[0.0]*(N+1); cur[0]=1.0
    for n in range(1,N+1):
        cur=smul(cur,phi)
        for i in range(N+1): Ut[i]+=cur[i]/(2*n)
    Fc=[0.0]*(N+1); Fc[0]=1.0
    for n in range(1,N+1):
        Fc[n]=sum(i*Ut[i]*Fc[n-i] for i in range(1,n+1))/n
    return [Fc[n]*math.factorial(n) for n in range(N+1)]  # c_k
def dfact(n):
    r=1
    for i in range(n,0,-2): r*=i
    return r
def Uexact(d,n):
    k=(d*n)//(2*d-2)
    assert (2*d-2)*k==d*n, (d,n,k)
    m=n-k
    c=egf_half(d,k+2)
    num=(2.0**(d*k))*c[k]
    den=math.comb(d*k,2*k)*dfact(2*k-1)
    return num/den,k,m
print('--- exact U_n for the sampler (hypergeom count formula) ---')
meas={3:{20:0.339895,28:0.180125,36:0.095115,44:0.04964,52:0.0253,60:0.013325,4:0.96428571},
      4:{12:0.4894,15:0.3668,18:0.2749,21:0.2030,24:0.1492,27:0.1103,30:0.0799,36:0.0424,42:0.0223,48:0.0118,60:0.0033}}
res={}
for d in (3,4):
    res[d]={}
    for n in sorted(meas[d]):
        u,k,m=Uexact(d,n)
        res[d][n]=dict(exact=u,meas=meas[d][n],ratio=u/meas[d][n],k=k,m=m,lnperN=math.log(u)/n)
        print('  d=%d n=%2d k=%2d  exact=%.6f  meas=%.6f  ratio=%.4f  lnU/n=%.5f'%(d,n,k,u,meas[d][n],u/meas[d][n],math.log(u)/n))
json.dump({str(d):{str(n):v for n,v in res[d].items()} for d in res},open('logs/r1773_Uexact.json','w'),indent=1)