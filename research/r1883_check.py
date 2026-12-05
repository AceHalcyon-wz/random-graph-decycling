
import mpmath as mp
mp.mp.dps = 40
exec(open("research/r1880_sing2.py").read().split("GR = lambda")[0])

def phi_of(B,d): return (d-1)*B/(1+B)
def Btrue(x,d):
    c = mp.mpf(d)/2**d
    # x(B) = B/(c(1+B)^{d-1}) ; increasing on [0,B*]; bisect
    lo, hi = mp.mpf(0), mp.mpf(1)/(d-2)
    f = lambda B: B - x*c*(1+B)**(d-1)
    for _ in range(200):
        mid=(lo+hi)/2
        if f(mid)>0: hi=mid
        else: lo=mid
    return (lo+hi)/2

for d in (3,4,5):
    a,FW,err = build(d, 12)
    def Bf(e): return (1-e)/(d-2)
    def xf(e): return Bf(e)*2**d/(d*(1+Bf(e))**(d-1))
    x0 = xf(mp.mpf(0))
    print("d=%d x0=%s  B(x0)=%s (should be 1/(d-2)=%s)"%(d, mp.nstr(x0,12), mp.nstr(Btrue(x0,d),12), mp.nstr(1/mp.mpf(d-2),12)))
    for w in (mp.mpf("0.02"), mp.mpf("0.05"), mp.mpf("0.1")):
        x = x0*(1-w**2); u = 1-x/x0
        B = Btrue(x,d); phi = phi_of(B,d)
        F = 1/mp.sqrt(1-phi)
        print("  w=%s eps_true=%s"%(mp.nstr(w,4), mp.nstr(1-B,6)))
        for j in (0,1):
            fj = F*phi**j
            ser = sum(FW[j][i]*w**(i-mp.mpf(1)/2) for i in range(6))
            print("    j=%d true=%.12f ser=%.12f rel=%.2e"%(j, float(fj), float(ser), float(abs(fj-ser)/abs(fj))))
