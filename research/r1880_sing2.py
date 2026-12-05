# r1880_sing2.py : corrected branch-point analysis -> A_j, B_j (k^{-1/2}, k^{-1}) constants
import mpmath as mp, json
mp.mp.dps = 40

def taylor(f, n): return mp.taylor(f, 0, n)
def smul(a,b,N):
    c=[mp.mpf(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>N: break
                if y: c[i+j]+=x*y
    return c
def sadd(a,b,N): return [a[i]+b[i] for i in range(N+1)]
def sscale(a,s,N): return [x*s for x in a]

def build(d, N=10):
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(d*(1+Bf(e))**(d-1))
    x0 = xf(mp.mpf(0))
    def uf(e): return 1 - xf(e)/x0
    cu = taylor(uf, N)            # u = sum_{m>=2} cu[m] eps^m
    a=[mp.mpf(0)]*(N+1)
    a[1] = 1/mp.sqrt(cu[2])
    # equation order n (>=3) determines a_{n-1}: coef of w^n in u(eps(w)) must be 0
    for n in range(3, N+1):
        epsW=[a[i] for i in range(n)]+[mp.mpf(0)]*(N+1-n)   # a_n..a_N = 0
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N
        tot=[mp.mpf(0)]*(N+1)
        for m in range(1,N+1):
            pw=smul(pw,epsW,N)
            if cu[m]: tot=sadd(tot,sscale(pw,cu[m],N),N)
        a[n-1] = (mp.mpf(0)-tot[n])/(2*cu[2]*a[1])
    epsW=[a[i] for i in range(N+1)]
    # verify reversion
    pw=[mp.mpf(1)]+[mp.mpf(0)]*N
    tot=[mp.mpf(0)]*(N+1)
    for m in range(1,N+1):
        pw=smul(pw,epsW,N)
        if cu[m]: tot=sadd(tot,sscale(pw,cu[m],N),N)
    err=[tot[i]-(1 if i==2 else 0) for i in range(N+1)]
    # eps^{-1/2} = a1^{-1/2} w^{-1/2} (1+z)^{-1/2}
    z=[mp.mpf(0)]*(N+1)
    for i in range(1,N+1): z[i]=a[i+1]/a[1] if i+1<=N else 0
    binom=[mp.mpf(1)]
    for i in range(1,N+1): binom.append(binom[-1]*((mp.mpf(-1)/2)-(i-1))/i)
    acc=[mp.mpf(1)]+[mp.mpf(0)]*N
    pw=[mp.mpf(1)]+[mp.mpf(0)]*N
    for m in range(1,N+1):
        pw=smul(pw,z,N)
        acc=sadd(acc,sscale(pw,binom[m],N),N)
    s=a[1]**(mp.mpf(-1)/2)
    ehalf=[s*acc[i] for i in range(N+1)]        # f = w^{-1/2} * sum ehalf[i] w^i
    FW={}
    for j in (0,1,2,3,4):
        def Sj(e, j=j):
            return (d-1)**j * (1-e)**j * (d-1-e)**(-j+mp.mpf(1)/2) * (d-2)**(mp.mpf(-1)/2)
        cS=taylor(Sj,N)
        pw=[mp.mpf(1)]+[mp.mpf(0)]*N
        SW=[mp.mpf(0)]*(N+1)
        for m in range(0,N+1):
            if m>0: pw=smul(pw,epsW,N)
            if cS[m]: SW=sadd(SW,sscale(pw,cS[m],N),N)
        FW[j]=smul(SW,ehalf,N)                  # f_j = sum_i FW[j][i] w^{i-1/2}
    return a, FW, err

GR = lambda: mp.gamma(mp.mpf(1)/4)/(4*mp.gamma(mp.mpf(3)/4))
res={}
for d in (3,4,5,6):
    a,FW,err = build(d, 12)
    print("d=%d a1=%.10f a2=%.10f a3=%.10f  reversion err=%.2e"%(d,a[1],a[2],a[3],max(abs(e) for e in err)))
    # [x^k] w^{i-1/2} = [x^k] u^{(i-1/2)/2} ; exponent alpha = (i-1/2)/2 = i/2-1/4
    # for i even -> alpha = integer-1/4 : u^{-1/4}, u^{3/4}, u^{7/4}...
    # coefficient ~ xs^{-k} k^{-alpha-1}/Gamma(-alpha)
    Ai={}
    for j in (0,1,2,3,4):
        f0=FW[j][0]; f1=FW[j][1]; f2=FW[j][2]
        # i=0: alpha=-1/4 -> leading ; i=1: alpha=1/4 -> rel k^{-1/2}; i=2: alpha=3/4 -> rel k^{-1}
        # A_j = (f1/f0)*Gamma(1/4)/Gamma(-1/4)    [ratio of k^{-1/2} coeff to leading]
        A = ((f1-FW[0][1])/FW[0][0])*mp.gamma(mp.mpf(1)/4)/mp.gamma(mp.mpf(-1)/4)
        # B_j: rel k^{-1} coefficient:
        # lead: xs^{-k} k^{-3/4}/Gamma(1/4) ; i=2: xs^{-k}k^{-7/4}/Gamma(-3/4)
        GR2 = mp.gamma(mp.mpf(1)/4)/mp.gamma(mp.mpf(-3)/4)
        GRr = mp.gamma(mp.mpf(1)/4)/mp.gamma(mp.mpf(-1)/4)
        d1 = f1-FW[0][1]; d2 = f2-FW[0][2]
        B = GR2*d2/FW[0][0] - GRr**2*d1*FW[0][1]/FW[0][0]**2
        Ai[j]=(A,B)
    print("   fw: j=0 %s"%[mp.nstr(FW[0][i],10) for i in range(4)])
    print("   fw: j=1 %s"%[mp.nstr(FW[1][i],10) for i in range(4)])
    print("   A_1=%s (expect 2*(EL-1/2)sqrtk), A_2=%s, A_3=%s, A_4=%s"%(mp.nstr(Ai[1][0],10),mp.nstr(Ai[2][0],10),mp.nstr(Ai[3][0],10),mp.nstr(Ai[4][0],10)))
    print("   B_1=%s B_2=%s B_3=%s B_4=%s"%(mp.nstr(Ai[1][1],10),mp.nstr(Ai[2][1],10),mp.nstr(Ai[3][1],10),mp.nstr(Ai[4][1],10)))
    varcoef = -Ai[1][0]/4 + Ai[2][0]/8 + Ai[3][0]/4 + Ai[4][0]/16
    print("   Var k^{-1/2} coef = %s"%mp.nstr(varcoef,10))
    res[d]=dict(a=[mp.nstr(x,20) for x in a[:6]],
                fw={str(j):[mp.nstr(FW[j][i],20) for i in range(6)] for j in FW},
                A={str(j):[mp.nstr(Ai[j][0],20), mp.nstr(Ai[j][1],20)] for j in Ai},
                varcoef=mp.nstr(varcoef,20))
    # also check c(d)=sqrt(2(d-2)/(d-1)) vs -A_1/GR... 
    print("   c(d)=%s  A_1/GR=%s"%(mp.nstr(mp.sqrt(2*mp.mpf(d-2)/(d-1)),10), mp.nstr(Ai[1][0]/GR(),10)))
json.dump(res, open("logs/r1880_sing2.json","w"), indent=1)
