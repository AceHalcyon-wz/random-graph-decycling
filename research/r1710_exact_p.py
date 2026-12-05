
import sys,math
from fractions import Fraction
sys.stdout.reconfigure(encoding='utf-8')
def dfact(N):  # (N-1)!! for even N>=2
    if N<2: return 1
    r=1
    for x in range(N-1,0,-2): r*=x
    return r
def F_exact(N,s):
    tot=0
    for j in range(0,min(s//2,N//2)+1):
        if s-2*j<0: break
        # ways: s!/(2^j j! (s-2j)!)
        w=math.factorial(s)//(2**j*math.factorial(j)*math.factorial(s-2*j))
        tot+= (-1)**j * w * dfact(N-2*j)
    return tot
print('=== exact big-int (no cancellation issues) ===')
for d,ns in [(4,[12,15,18,21,24,27,30]),(3,[12,16,20,24,28,32])]:
    for n in ns:
        k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m
        F=F_exact(N,s); T=dfact(N)
        p=Fraction(F,T)
        # rate = -(1/n) log p
        rate=-math.log(F/T)/n
        print('d=%d n=%2d N=%3d s=%3d p=%.6e rate=%.6f  (F/T exact denom digits %d)'%(d,n,N,s,float(p),rate,len(str(p.denominator))))
