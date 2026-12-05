# -*- coding: utf-8 -*-
import json, math
from math import lgamma, comb

def log_dfact(mm):
    assert mm % 2 == 0 and mm >= 2
    return lgamma(mm+1) - 0.5*mm*math.log(2) - lgamma(mm//2+1)

def log_pcm(d,n,m):
    k=n-m; N=d*n
    return lgamma(d*k+1)-lgamma(d*k-d*m+1)+log_dfact(d*k-d*m)-log_dfact(N)

Rexact={(4,12):1.1857629048046834,(4,15):1.1912690395008185,(4,18):1.1944709492751902,
        (4,21):1.1965528215024317,(4,24):1.198012,(3,12):1.2790484315675446,
        (3,16):1.270172366566537,(3,20):1.2653297186953274,(3,24):1.262280,(3,28):1.260183,(3,32):1.258652}
def Ecm(d,n):
    k=(d*n)//(2*d-2); m=n-k
    return comb(n,m)*math.exp(log_pcm(d,n,m))
rows=[]
for line in open('logs/r1602_simple2.log',encoding='utf-8'):
    line=line.strip()
    if not line.startswith('{'): continue
    rows.append(json.loads(line))
print('d  n   Eraw        dev_vs_exact  rr(±)            k_raw    Epf        rp(±)            k_pf    maxX/Epf  K_pf=rp  1/sqrt(n)*(rp-1)')
for d in rows:
    n=d['n']; dd=d['d']
    sr=d['sEraw']/d['Eraw']; sp=d['sEpf']/d['Epf']
    e2r=d['sEraw2']/d['Eraw2']; e2p=d['sEpf2']/d['Epf2']
    srr=(e2r**2+4*sr**2)**0.5*d['ratio_raw']; srp=(e2p**2+4*sp**2)**0.5*d['ratio_pf']
    ec=Ecm(dd,n); ex=Rexact.get((dd,n))
    exs='n/a' if ex is None else '%.6f'%(ex*ec)
    dev='n/a' if ex is None else '%+.3f%%'%((d['Eraw']/(ex*ec)-1)*100)
    print('%d %2d  %10.4f  %9s  %.4f±%.4f  %+.4f  %9.3f  %.4f±%.4f  %+.4f  %.2f  %.4f  %.4f'%(
        dd,n,d['Eraw'],dev,d['ratio_raw'],srr,d['kappa_raw'],d['Epf'],d['ratio_pf'],srp,d['kappa_pf'],
        d['maxX']/d['Epf'],d['ratio_pf'],(d['ratio_pf']-1)*math.sqrt(n)))
print()
for dd,n in [(4,12),(4,15),(4,18),(4,21),(4,24),(3,12),(3,16),(3,20),(3,24)]:
    ec=Ecm(dd,n); ex=Rexact.get((dd,n))
    print('E_CM(%d,%d)=%.6f  R_exact=%s  E_s_exact=%s'%(dd,n,ec,ex,('%.6f'%(ex*ec)) if ex else 'n/a'))
