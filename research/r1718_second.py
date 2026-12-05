
import sys,math
sys.stdout.reconfigure(encoding='utf-8')
def rate_n(d,n):
    k=d*n//(2*d-2); m=n-k
    lnp=d*m*math.log(2)+math.lgamma(d*k+1)+math.lgamma(d*n/2+1)-math.lgamma(k+1)-math.lgamma(d*n+1)
    return -lnp/n
def rinf(d):
    a=d/(2*d-2); b=1-a
    return -(d*b*math.log(2)+d*a*math.log(d*a)-d*a+(d/2)*math.log(d/2)-d/2-a*math.log(a)+a-d*math.log(d)+d)
for d in (4,3):
    R=rinf(d)
    print('d=%d rinf=%.9f'%(d,R))
    for n in (600,1200,2400,4800,9600,19200):
        rn=rate_n(d,n)
        print('   n=%5d rate=%.9f  (r-rn)*n=%.6f'%(n,rn,(R-rn)*n))
