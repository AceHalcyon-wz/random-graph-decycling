
import sys,mpmath as mp
sys.stdout.reconfigure(encoding='utf-8')
mp.mp.dps=80
def log_dfact(N):  # log((N-1)!!)
    if N%2: return mp.log(mp.factorial(N))/(1)
    return 0
def log_ddouble(N):
    # log((N-1)!!) for even N>=2
    return mp.loggamma(N)-mp.log(2)*((N)//2)-mp.loggamma(N//2+1)
def rate(d,n):
    k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m
    assert N%2==0, (d,n,N)
    tot=mp.mpf(0)
    for j in range(0,min(s//2,N//2)+1):
        # number of ways to pick j disjoint pairs inside S: s!/(2^j j! (s-2j)!)
        if s-2*j<0: break
        la=mp.loggamma(s+1)-j*mp.log(2)-mp.loggamma(j+1)-mp.loggamma(s-2*j+1)
        # pair remaining N-2j stubs: (N-2j-1)!!
        if N-2*j<2:
            lb=mp.mpf(0)
        else:
            lb=log_ddouble(N-2*j)
        term=(-1)**j*mp.e**(la+lb)
        tot+=term
    p=tot/mp.e**log_ddouble(N)
    return float(-mp.log(p)/n), float(p)
print('d=4:')
for n in [12,15,18,21,24,27,30,33,36,39,42,45,48,51]:
    r,p=rate(4,n); print('n=%2d  rate=%.4f  p=%.3e'%(n,r,p))
print('d=3:')
for n in [12,16,20,24,28,32,36,40]:
    r,p=rate(3,n); print('n=%2d  rate=%.4f  p=%.3e'%(n,r,p))
