
import sys,json,mpmath as mp,numpy as np
sys.stdout.reconfigure(encoding='utf-8')
mp.mp.dps=120
def log_doublefact(N):
    return mp.loggamma(N+1)-mp.log(2)*(N//2)-mp.loggamma(N//2+1)
def rate_cm(d,n):
    k=d*n//(2*d-2); m=n-k; N=d*n; s=d*m
    assert N%2==0
    tot=mp.mpf(0)
    for j in range(0,min(s//2,N//2)+1):
        if s-2*j<0: break
        la=mp.loggamma(s+1)-j*mp.log(2)-mp.loggamma(j+1)-mp.loggamma(s-2*j+1)
        lb=log_doublefact(N-2*j) if N-2*j>=2 else mp.mpf(0)
        tot+= (-1)**j*mp.e**(la+lb)
    p=tot/mp.e**log_doublefact(N)
    return float(-mp.log(p)/n)
out={}
for d,ns in [(4,list(range(12,151,3))),(3,list(range(12,101,4)))]:
    rs=[]
    for n in ns:
        r=rate_cm(d,n); rs.append(r)
    out[d]=(ns,rs)
    # fit r_n = rinf + a/n + b/n^2 via lstsq on tail
    print('d=%d'%d)
    for n,r in zip(ns,rs):
        if n%12==0 or n>=ns[-1]-6: print('  n=%3d rate=%.6f'%(n,r))
    for deg in (1,2):
        idx=[i for i,n in enumerate(ns) if n>=max(24,ns[0])]
        A=np.array([[1.0/n**p for p in range(1,deg+1)] for i,n in enumerate(ns) if i in idx])
        y=np.array([rs[i] for i in idx])
        coef,res,rank,sv=np.linalg.lstsq(A,y,rcond=None)
        print('  poly deg %d: lim=%.6f coefs=%s'%(deg,coef[0],np.round(coef[1:],4)))
    out[d]=(ns,rs)
json.dump({str(d):{'n':ns,'rate':rs} for d,(ns,rs) in out.items()},open('logs/r1708_annealed.json','w'))
print('saved logs/r1708_annealed.json')
# compare with far EX_raw
rows=[r for r in json.load(open('logs/r1705_far_floor.json')) if r['n']<=51 and r['n']>=12]
print('\nn   EX_raw(far)   rate_num   rate_cm    diff*n    factor')
import math
for r in rows:
    n=r['n']; d=4; k=4*n//6; m=n-k
    C=math.comb(n,m)
    rn=(math.log(C)-math.log(r['EX_raw']))/n
    rc=[x for nn,x in zip(out[4][0],out[4][1]) if nn==n]
    if not rc: continue
    rc=rc[0]
    print('%2d %11.2f %9.4f %9.4f %8.4f %8.3f'%(n,r['EX_raw'],rn,rc,(rc-rn)*n,math.exp((rc-rn)*n)))
