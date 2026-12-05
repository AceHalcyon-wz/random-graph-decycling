# -*- coding: utf-8 -*-
import sys, math, time, json
sys.stdout.reconfigure(encoding='utf-8')
exec(open('research/r1839_final.py').read().split("PI=json.load")[0])
t=time.time()
F,la,ld=series_marked(4,110)
print('series time %.1fs'%(time.time()-t))
lam=lambda k: la[k]+ld[k]
def lamCM(d,n):
    N=d*n; C2=d*(d-1)/2
    return n*C2/(N-1)+n*(n-1)/2*2*C2*C2/((N-1)*(N-3))
for n in (90,120,150,180,240,300,450):
    k=(4*n)//6
    if k>110: 
        # k^-1/2 fit for lambda^A_pf
        L=0.75+0.82/math.sqrt(k); tag='fit'
    else:
        L=lam(k); tag='EGF'
    pred=math.exp(lamCM(4,n)-L-2.0)
    print('n=%3d k=%3d lamA=%.4f(%s) lamCM=%.5f Rpf_pred=%.4f'%(n,k,L,tag,lamCM(4,n),pred))
print('k=60 exact',lam(60),' k=100 exact',lam(100))
for k in (40,60,80,100,110):
    print('  k=%3d lamA=%.5f  excess*sqrt(k)=%.4f'%(k,lam(k),(lam(k)-0.75)*math.sqrt(k)))
json.dump({str(k):lam(k) for k in range(1,111)},open('logs/r1844_lamA_series.json','w'),indent=1)
