
import sys,math
sys.stdout.reconfigure(encoding='utf-8')
def dfact(N):
    if N<2: return 1
    r=1
    for x in range(N-1,0,-2): r*=x
    return r
def F_ie(N,s):
    tot=0
    for j in range(0,min(s//2,N//2)+1):
        if s-2*j<0: break
        w=math.factorial(s)//(2**j*math.factorial(j)*math.factorial(s-2*j))
        tot+=(-1)**j*w*dfact(N-2*j)
    return tot
def F_prod(N,s):
    # injective maps from S-stubs to A-stubs, then pair the rest
    inj=1
    for t in range(s): inj*=(N-s-t)
    return inj*dfact(N-2*s)
for (d,n) in [(4,12),(4,15),(3,12),(3,16)]:
    k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m
    a=F_ie(N,s); b=F_prod(N,s)
    print('d=%d n=%d N=%d s=%d  IE=%d  PROD=%d  ratio=%.6f  p_ie=%.8e p_prod=%.8e'%(d,n,N,s,a,b,b/a if a else 0,a/dfact(N),b/dfact(N)))
