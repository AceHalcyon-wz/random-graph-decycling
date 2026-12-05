# r1881_check.py : numeric validation of the w-series at a small w (d=3,4)
import mpmath as mp
mp.mp.dps=40
def build(d,N=12):
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(1+Bf(e))**(d-1)
    x0=xf(mp.mpf(0))
    cu=mp.taylor(lambda e: 1-xf(e)/x0, 0, N)
    def smul(a,b):
        c=[mp.mpf(0)]*(N+1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if i+j>N: break
                    if y: c[i+j]+=x*y
        return c
    a=[mp.mpf(0)]*(N+1); a[1]=1/mp.sqrt(cu[2])
    for n in range(3,N+1):
        epsW=[a[i] for i in range(n)]+[mp.mpf(0)]*(N+1-n)
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N; tot=[mp.mpf(0)]*(N+1)
        for m in range(1,N+1):
            pw=smul(pw,epsW)
            if cu[m]: tot=[tot[i]+cu[m]*pw[i] for i in range(N+1)]
        a[n-1]=(0-tot[n])/(2*cu[2]*a[1])
    return a,cu,x0
for d in (3,4):
    N=12
    a,cu,x0=build(d,N)
    print("d=%d a=%s"%(d,[mp.nstr(x,10) for x in a[1:6]]))
    print("   cu=%s"%[mp.nstr(x,10) for x in cu[2:6]])
    # direct check
    for w in (mp.mpf('0.02'), mp.mpf('0.05')):
        eps_ser=sum(a[i]*w**i for i in range(1,N+1))
        x=x0*(1-w*w)
        # solve B = x*(d/2^d)*(1+B)^(d-1)
        B=mp.mpf('0.5')
        for _ in range(200):
            f=B-x*(mp.mpf(d)/2**d)*(1+B)**(d-1)
            df=1-x*(mp.mpf(d)/2**d)*(d-1)*(1+B)**(d-2)
            B2=B-f/df
            if abs(B2-B)<mp.mpf(10)**(-30): B=B2; break
            B=B2
        eps_true=1-(d-2)*B
        print("   w=%s eps_ser=%s eps_true=%s diff=%.2e"%(mp.nstr(w,5),mp.nstr(eps_ser,12),mp.nstr(eps_true,12),float(eps_ser-eps_true)))
        # f_0 = (d-1-eps)^(1/2)*(d-2)^(-1/2)*eps^(-1/2)
        for j in (0,1,2):
            phi=(d-1)*(1-eps_true)/(d-1-eps_true)
            F=((1+eps_true)/(1-(d-2)*Bf_(d,eps_true)))**(mp.mpf(1)/2) if False else None
            F=((d-1-eps_true)/(d-2))**(mp.mpf(1)/2)*eps_true**(mp.mpf(-1)/2)
            ftrue=(phi**j)*F
            fser=sum(a[i]*w**i for i in range(1,N+1))  # placeholder
            print("      j=%d true f_j=%s"%(j, mp.nstr(ftrue,14)))
