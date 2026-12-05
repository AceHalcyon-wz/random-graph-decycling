
import mpmath as mp
mp.mp.dps = 40
exec(open("research/r1873_mom_asym.py").read().split("def main")[0])
cache={}
for d,kmax in ((3,[400,800,1600,3200,6400]),(4,[400,800,1600,3200])):
    for k in kmax:
        R=Rj(d,k,cache)
        t=1/mp.sqrt(k)
        def y(r): return (r-1)/t
        EL2=R[2]/4+R[1]/2; ED=R[2]/4; ED2=R[4]/16+R[2]/4; ELD=R[3]/8; EL=R[1]/2
        var=EL2+ED2+2*ELD-(EL+ED)**2
        print("d=%d k=%5d (R1-1)/t=%.9f (R2-1)/t=%.9f (R3-1)/t=%.9f (R4-1)/t=%.9f (var-.75)/t=%.9f"%(
            d,k,y(R[1]),y(R[2]),y(R[3]),y(R[4]),(var-mp.mpf(3)/4)/t),flush=True)
