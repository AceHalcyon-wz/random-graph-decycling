import sys, math
sys.path.insert(0,'research'); sys.stdout.reconfigure(encoding='utf-8')
from r1671_exactR import exact_R, cnt_deg, cross_count, log_dfact, p_CM
for (d,n) in [(3,8),(4,12),(4,15),(3,12)]:
    try:
        r=exact_R(d,n)
    except Exception as e:
        print(d,n,'ERR',type(e).__name__,e); continue
    Ntot=int(r['Ntot']); m=r['m']
    lgpi=math.log(Ntot)+n*math.lgamma(d+1)-log_dfact(d*n)
    pi=math.exp(lgpi)
    print('  check: pi=%.8f  P1=R*pi=%.8f  -lnpi=%.6f -lnP1=%.6f'%(pi,r['R']*pi,-math.log(pi),-math.log(r['R']*pi)))
