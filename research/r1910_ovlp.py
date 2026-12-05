# r1910: 4-block LD rate for two overlapping independent sets (d=4), validate R(0)=2*r_inf
import numpy as np, math, json, sys
sys.stdout.reconfigure(encoding='utf-8')
def sq(x): return math.lgamma(x+1) if x>0 else 0.0
def lnfact(x): return math.lgamma(x+1) if x>1e-12 else 0.0

def r_inf(d):
    a=d/(2*d-2); b=(d-2)/(2*d-2)
    return -(d*b*math.log(2)+d*a*math.log(d*a)-d*a+(d/2)*math.log(d/2)-d/2-a*math.log(a)+a-d*math.log(d)+d)
d=4.0
print('r_inf(4)=%.6f  2r=%.6f'%(r_inf(d),2*r_inf(d)))
# ---- block structure for overlap sigma (s = sigma*m), m = n*(d-2)/(2d-2)
def rate(sigma,d=4.0,verbose=False):
    # block density ratios (per n)
    alpha=d/(2*d-2); beta=(d-2)/(2*d-2)   # k/n, m/n
    m=beta; s=sigma*m
    b1=s; b2=m-s; b3=m-s; b4=1.0-2*m+s
    if b2<-1e-12 or b4<-1e-12: return None,None
    N=d  # total stubs / n
    # free var x = m23/n ; m24 = b2*d/2? careful: stub constraint
    # block i has d*b_i stubs. class stubs: cross class (i,j) has 2*m_ij stubs (m_ij edges)
    # block1 -> all to block4: 2*m14 = d*b1 -> m14 = d*b1/2
    m14=d*b1/2.0
    # block2: 2*m23+2*m24 = d*b2
    # block3: 2*m23+2*m34 = d*b3
    # block4: 2*m14+2*m24+2*m34+2*m44 = d*b4
    best=-1e18; bestx=None
    for x in np.linspace(0, min(d*b2/2.0,d*b3/2.0), 20001):
        m23=x; m24=d*b2/2.0-x; m34=d*b3/2.0-x
        m44=(d*b4/2.0)-m14-m24-m34
        if m24<-1e-12 or m34<-1e-12 or m44<-1e-12: continue
        # ln count/n
        val=0.0
        for b in (b1,b2,b3,b4):
            if b>1e-14: val+= (d*b)*math.log(d*b) - d*b
        cross=[(m14,m14),(m23,m23),(m24,m24),(m34,m34)]
        for m,m_ in [(m14,m14),(m23,m23),(m24,m24),(m34,m34)]:
            pass
        for (i,j,mij) in [(0,3,m14),(1,2,m23),(1,3,m24),(2,3,m34)]:
            if mij>1e-14:
                val-= (2*mij)*math.log(2*mij) - 2*mij
        for mii in (m44,):
            if mii>1e-14:
                val-= (2*mii)*math.log(2*mii) - 2*mii
                # (2m_ii-1)!! = (2m)!/ (2^m m!)  -> ln = ln((2m)!)-m ln2 - ln(m!)
                val+= lnfact(2*mii) - mii*math.log(2) - lnfact(mii)
        if val>best: best=val; bestx=x
    # total ln (N-1)!! /n  = ln(N!) - (N/2)ln2 - ln((N/2)!) , N=d*n -> N/n=d
    Nt=d
    lntot= lnfact(Nt) - (Nt/2)*math.log(2) - lnfact(Nt/2)
    R= -(best - lntot)
    return R,bestx

for sig in (0.0,0.15,0.3,0.5,0.75,1.0):
    R,x=rate(sig)
    print('sigma=%.2f  R=%.6f  (R-2r=%+.6f)  x*=%.4f'%(sig,R,R-2*r_inf(d),x))
