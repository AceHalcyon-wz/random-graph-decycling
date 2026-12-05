# r1882_check2.py : validate w-series against direct evaluation (B via convergent power series)
import mpmath as mp, json
mp.mp.dps=40
N=12
def build(d,N=12):
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(1+Bf(e))**(d-1)
    x0=xf(mp.mpf(0))
    cu=mp.taylor(lambda e: 1-xf(e)/x0, 0, N)
    def smul(a,b):
        c=[mp.mpf(0)]*(N+1)
        for i,x0v in enumerate(a):
            if x0v:
                for j,y in enumerate(b):
                    if i+j>N: break
                    if y: c[i+j]+=x0v*y
        return c
    a=[mp.mpf(0)]*(N+1); a[1]=1/mp.sqrt(cu[2])
    for n in range(3,N+1):
        epsW=[a[i] for i in range(n)]+[mp.mpf(0)]*(N+1-n)
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N; tot=[mp.mpf(0)]*(N+1)
        for m in range(1,N+1):
            pw=smul(pw,epsW)
            if cu[m]: tot=[tot[i]+cu[m]*pw[i] for i in range(N+1)]
        a[n-1]=(0-tot[n])/(2*cu[2]*a[1])
    # fw series
    z=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): z[i]=a[i]/a[1]
    binom=[mp.mpf(1)]
    for i in range(1,N+1): binom.append(binom[-1]*((mp.mpf(-1)/2)-(i-1))/i)
    acc=[mp.mpf(1)]+[mp.mpf(0)]*N
    pw=[mp.mpf(1)]+[mp.mpf(0)]*N
    for m in range(1,N+1):
        pw=smul(pw,z); acc=[acc[i]+binom[m]*pw[i] for i in range(N+1)]
    s=a[1]**(mp.mpf(-1)/2)
    ehalf=[s*acc[i] for i in range(N+1)]
    FW={}
    for j in (0,1,2,3,4):
        cS=mp.taylor(lambda e,j=j: (d-1)**j*(1-e)**j*(d-1-e)**(-j+mp.mpf(1)/2)*(d-2)**(mp.mpf(-1)/2), 0, N)
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N; SW=[mp.mpf(0)]*(N+1)
        for m in range(N+1):
            if m>0: pw=smul(pw,[a[i] for i in range(N+1)])
            if cS[m]: SW=[SW[i]+cS[m]*pw[i] for i in range(N+1)]
        FW[j]=smul(SW,ehalf)
    return a,FW,x0
def Bseries(d,x,K=0):
    c=mp.mpf(d)/2**d
    return (1/(x*c))**(mp.mpf(1)/(d-1))-1
out={}
for d in (3,4):
    a,FW,x0=build(d,N)
    print("d=%d a1..a5=%s"%(d,[mp.nstr(a[i],10) for i in range(1,6)]))
    for w in (mp.mpf('0.05'), mp.mpf('0.1')):
        eps_ser=sum(a[i]*w**i for i in range(1,N+1))
        x=x0*(1-w*w)
        B=Bseries(d,x)
        eps_true=1-(d-2)*B
        phi_true=(d-1)*(1-eps_true)/(d-1-eps_true)
        F_true=((d-1-eps_true)/(d-2))**(mp.mpf(1)/2)*eps_true**(mp.mpf(-1)/2)
        print(" w=%s eps err=%.2e"%(mp.nstr(w,4),float(eps_ser-eps_true)))
        for j in (0,1,2):
            ftrue=(phi_true**j)*F_true
            fser=sum(FW[j][i]*w**(i-mp.mpf(1)/2) for i in range(N+1))
            print("   j=%d true=%s ser=%s rel=%.2e"%(j,mp.nstr(ftrue,14),mp.nstr(fser,14),float(fser/ftrue-1)))
json.dump(out,open("logs/r1882.json","w"))
