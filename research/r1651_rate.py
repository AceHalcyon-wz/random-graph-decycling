import glob, json, math, os, sys
import numpy as np
from math import lgamma, log
sys.stdout.reconfigure(encoding='utf-8')

def lnC(n,m):
    return lgamma(n+1)-lgamma(m+1)-lgamma(n-m+1)
def H(p):
    return -p*log(p)-(1-p)*log(1-p)

# d=4 pooled EX_raw from the pooled main table
main=json.load(open('logs/r1625z_main.json'))
d4={}
for r in main:
    d4[int(r['n'])]=float(r['EX'])
print('d4 n/EX:',sorted(d4.items())[:5],'...',sorted(d4.items())[-3:])

# d=3 pooled from far d3 files
d3={}; d3G={}
for p in glob.glob('logs/r1624a_far*d3*.json'):
    dd=json.load(open(p))
    if isinstance(dd,dict): dd=[dd]
    for rec in dd:
        n=int(rec['n']); G=float(rec.get('G',1)); E=float(rec['EX'])
        d3[n]=d3.get(n,0.0)+E*G; d3G[n]=d3G.get(n,0.0)+G
d3={n:d3[n]/d3G[n] for n in d3}
print('d3 n/G/EX:',[(n,int(d3G[n]),round(d3[n],1)) for n in sorted(d3)])

rows=[]
for tag,dmap,d in (('d4',d4,4),('d3',d3,3)):
    print('==',tag)
    for n in sorted(dmap):
        k=d*n//(2*d-2); m=n-k
        E=dmap[n]
        if E<=0: continue
        rate=(lnC(n,m)-log(E))/n
        rows.append(dict(sys=tag,n=n,m=m,EX=E,H=H(m/n),rate=rate,lnRate=log(E)/n))
        print('  n=%2d m=%2d EX=%12.1f  lnEX/n=%.4f  H=%.4f  rate=%.4f'%(n,m,E,log(E)/n,H(m/n),rate))
json.dump(rows,open('logs/r1651_rate.json','w'),indent=0)

# fits: rate = r_inf + a/n  (and ln EX/n = h_inf + b/n)
for tag in ('d4','d3'):
    R=[r for r in rows if r['sys']==tag]
    n=np.array([r['n'] for r in R],float); rate=np.array([r['rate'] for r in R]);
    lr=np.array([r['lnRate'] for r in R])
    A=np.column_stack([np.ones(len(n)),1.0/n])
    c,*_=np.linalg.lstsq(A,rate,rcond=None); res=rate-A@c
    c2,*_=np.linalg.lstsq(A,lr,rcond=None); res2=lr-A@c2
    d=4 if tag=='d4' else 3
    cd=(1/math.sqrt(6) if d==3 else 1/math.sqrt(2))
    print('%s: rate_inf=%.4f (a=%.4f) resid %.4f | lnEX/n_inf=%.4f (b=%.4f) resid %.4f | Gaussian c^2/2=%.4f | ratio %.3f'%(
        tag,c[0],c[1],res.std(ddof=2),c2[0],c2[1],res2.std(ddof=2),cd*cd/2,c[0]/(cd*cd/2)))
