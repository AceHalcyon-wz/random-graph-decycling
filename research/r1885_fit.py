
import mpmath as mp
mp.mp.dps = 50
exec(open("research/r1880_sing2.py").read().split("GR = lambda")[0])

def phi_of(B,d): return (d-1)*B/(1+B)
def Btrue(x,d):
    c = mp.mpf(d)/2**d
    lo, hi = mp.mpf(0), mp.mpf(1)/(d-2)
    f = lambda B: B - x*c*(1+B)**(d-1)
    for _ in range(400):
        mid=(lo+hi)/2
        if f(mid)>0: hi=mid
        else: lo=mid
    return (lo+hi)/2

for d in (3,4,5):
    a,FW,err = build(d, 12)
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(d*(1+Bf(e))**(d-1))
    x0 = xf(mp.mpf(0))
    print("d=%d  code fw0(j=1)=%s fw1(j=1)=%s"%(d, mp.nstr(FW[1][0],12), mp.nstr(FW[1][1],12)))
    for j in (0,1):
        vals=[]
        for wexp in (-3,-4,-6):
            w = mp.mpf(10)**wexp
            x = x0*(1-w**2)
            B = Btrue(x,d); phi = phi_of(B,d)
            F = 1/mp.sqrt(1-phi)
            fj = F*phi**j
            fw0 = fj*mp.sqrt(w)
            fw1 = (fw0 - FW[j][0])/(w)
            vals.append((wexp, fw0, fw1))
        print("   j=%d"%j, [(e, mp.nstr(v0,10), mp.nstr(v1,8)) for e,v0,v1 in vals])
