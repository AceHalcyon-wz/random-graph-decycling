
import mpmath as mp
mp.mp.dps = 40
exec(open("research/r1880_sing2.py").read().split("GR = lambda")[0])
kappa = mp.gamma(mp.mpf(1)/4)/(4*mp.gamma(mp.mpf(3)/4))
GR2 = mp.gamma(mp.mpf(1)/4)/mp.gamma(mp.mpf(-3)/4)
GRr = mp.gamma(mp.mpf(1)/4)/mp.gamma(mp.mpf(-1)/4)
print("kappa=",mp.nstr(kappa,12)," GR2=",mp.nstr(GR2,10)," GRr=",mp.nstr(GRr,10))
for d in (3,4,5,6):
    a,FW,err = build(d, 12)
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(d*(1+Bf(e))**(d-1))
    # eta = 1-phi as series in w = sqrt(u): eta = (d-2)eps/(d-1-eps), eps = eps(w)
    eta=[mp.mpf(0)]*(13)
    # eta(eps) taylor
    f=lambda e: (d-2)*e/(d-1-e)
    ce=mp.taylor(f,0,12)
    pw=[mp.mpf(1)]+[mp.mpf(0)]*12
    for m in range(0,13):
        if m>0: pw=smul(pw,[a[i] for i in range(13)],12)
        if ce[m]:
            for i in range(13-m): eta[i]+=ce[m]*pw[i]
    c2 = mp.sqrt(2*mp.mpf(d-2)/(d-1))       # c(d) = c' *sqrt(x*)
    # eta = c(d)*w*(1 + h1 w + h2 w^2 + ...)
    h=[None, eta[2]/c2, eta[3]/c2]
    print("d=%d c=%s h1=%s h2=%s fw1_0/fw0=%s (-h1/2=%s)"%(d,mp.nstr(c2,10),mp.nstr(h[1],10),mp.nstr(h[2],10),mp.nstr(FW[0][1]/FW[0][0],10),mp.nstr(-h[1]/2,10)))
    A={}; Bv={}
    for j in (1,2,3,4):
        d1=FW[j][1]-FW[0][1]; d2=FW[j][2]-FW[0][2]
        A[j]=GRr*d1/FW[0][0]
        Bv[j]=GR2*d2/FW[0][0]-GRr**2*d1*FW[0][1]/FW[0][0]**2
    print("   A:",[mp.nstr(A[j],10) for j in (1,2,3,4)], " A_j/(kappa*c):",[mp.nstr(A[j]/(kappa*c2),8) for j in (1,2,3,4)])
    P=(mp.mpf(3)/8-kappa**2/2)*c2*h[1]; Q=mp.mpf(3)/8*c2**2
    pred=[P*j-Q*j*(j-1) for j in (1,2,3,4)]
    print("   B(code):",[mp.nstr(Bv[j],10) for j in (1,2,3,4)])
    print("   B(pred):",[mp.nstr(p,10) for p in pred])
    wts=[mp.mpf(-1)/4,mp.mpf(1)/8,mp.mpf(3)/4,mp.mpf(1)/16]
    Bbr=sum(wts[j-1]*Bv[j] for j in (1,2,3,4))
    Bvar=Bbr-A[1]**2
    print("   Var: A1=%s Bvar=%s"%(mp.nstr(A[1],10),mp.nstr(Bvar,10)))
