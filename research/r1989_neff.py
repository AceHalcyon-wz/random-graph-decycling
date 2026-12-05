# -*- coding: utf-8 -*-
# r1989_neff.py : N_eff=1/sum share^2, rho_bar=A/sum share^2 与指数
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1983_carriers.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
def fit(xs,ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    p=sxy/sxx; c=my-p*mx
    rms=math.sqrt(sum((y-(c+p*x))**2 for x,y in zip(xs,ys))/n)
    return p,c,rms
out={}
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d ===='%d)
    print('  n   sum_share2  N_eff   rho_bar   A       A*N_eff/shared')
    tab=[]
    for r in S:
        EX1=r['EX1']; Y=r['Y']; S2b=r['S2b']; E2=EX1*EX1
        sh=[Y[b]/EX1 for b in range(NB)]
        ss=sum(x*x for x in sh); neff=1.0/ss if ss>0 else 0
        A=sum(S2b)/E2; rb=A/ss if ss>0 else 0
        print('%3d  %9.5f %7.2f %8.4f %8.5f'%(r['n'],ss,neff,rb,A))
        tab.append(dict(n=r['n'],ss=ss,neff=neff,rb=rb,A=A))
    xs=[math.log(t['n']) for t in tab]
    for key in ('ss','neff','rb','A'):
        p,c,rms=fit(xs,[math.log(t[key]) for t in tab])
        print('  exponent %-5s %+.3f (rms %.3f)  c=%.3f'%(key,p,rms,c))
    out[d]=tab
json.dump({str(k):v for k,v in out.items()},open('D:/Users/15272/Desktop/AI4MATH/logs/r1989_neff.json','w'))
print('DONE')
