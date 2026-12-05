
import mpmath as mp
mp.mp.dps = 40
exec(open("research/r1873_mom_asym.py").read().split("def main")[0])
cache={}
for d in (4,5):
    for k in (100,200,400,800,1200,1600):
        R = Rj(d,k,cache)
        print("d=%d k=%5d R1=%s (R1-1)sqrtk=%s R2=%s (R2-1)sqrtk=%s"%(d,k,mp.nstr(R[1],12),mp.nstr((R[1]-1)*mp.sqrt(k),10),mp.nstr(R[2],12),mp.nstr((R[2]-1)*mp.sqrt(k),10)),flush=True)
