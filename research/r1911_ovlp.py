# r1911: overlap-class LD rate for two independent m-sets (d=4): R(sigma), H_pairs, Phi
import math, json
L0=lambda d:(d/2)*(math.log(d)-1.0)
def r_inf(d):
    a=d/(2*d-2); b=(d-2)/(2*d-2)
    return -(d*b*math.log(2)+d*a*math.log(d*a)-d*a+(d/2)*math.log(d/2)-d/2-a*math.log(a)+a-d*math.log(d)+d)
def xlnx(x):
    return 0.0 if x<=1e-15 else x*math.log(x)-x
def Fval(b,x,d):
    # b=(b1,b2,b3,b4) densities; x=e23/n free
    b1,b2,b3,b4=b
    N=[d*b1,d*b2,d*b3,d*b4]
    e14=N[0]                      # all block1 stubs cross to block4
    e23=x
    e24=N[1]-x; e34=N[2]-x
    e44=(N[3]-e14-e24-e34)/2.0
    if b2<-1e-14 or b3<-1e-14 or e24<-1e-14 or e34<-1e-14 or e44<-1e-14: return None
    val=xlnx(N[0])+xlnx(N[1])+xlnx(N[2])+xlnx(N[3])
    val-=xlnx(e14)+xlnx(e23)+xlnx(e24)+xlnx(e34)
    val-=e44*math.log(2.0)+xlnx(e44)
    return val
def Rrate(sigma,d=4.0,ngrid=400001):
    m=(d-2)/(2*d-2); s=sigma*m
    b=(s,m-s,m-s,1.0-2*m+s)
    lo=max(0.0,d*b[1]-d*b[2]+0.0)*0  # placeholder
    lo=max(0.0,d*b[1]-d*b[2]) if False else 0.0
    # feasible x range from e24,e34,e44 >= 0
    xmin=max(0.0, d*b[1]-d*b[3]+d*b[0])  # from e44>=0 combined later
    # solve explicitly: e24=N2-x>=0 -> x<=N2 ; e34->x<=N3 ; e44>=0: N4-e14-e24-e34>=0 -> N4-N1-(N2-x)-(N3-x)>=0 -> 2x >= N1+N2+N3-N4
    xlo=max(0.0,(d*b[0]+d*b[1]+d*b[2]-d*b[3])/2.0)
    xhi=min(d*b[1],d*b[2])
    if xhi<xlo-1e-12: return None,None
    best=-1e18; bx=None
    N=ngrid
    for i in range(N+1):
        x=xlo+(xhi-xlo)*i/N
        v=Fval(b,x,d)
        if v is not None and v>best: best=v; bx=x
    return -(best-L0(d)), bx
d=4.0
r=r_inf(d)
print('r_inf(4)=%.6f  2r=%.6f  L0=%.6f'%(r,2*r,L0(d)))
print('sigma      R        R-2r      x*')
sig_list=[0.0,0.1,0.2,1/3,0.5,0.7,0.85,0.95,1.0]
out=[]
for sig in sig_list:
    R,x=Rrate(sig,d)
    print('%.3f  %.6f  %+.6f  %.4f'%(sig,R,R-2*r,x))
    out.append((sig,R,x))
json.dump(out,open('logs/r1911_ovlp.json','w'))
