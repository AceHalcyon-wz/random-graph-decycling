# -*- coding: utf-8 -*-
# r1985_carrier_an.py : 用载环数 KC 做 A_b 的因子分解
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1983_carriers.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
def logfit(xs,ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    if sxx==0: return float('nan'),0.0
    p=sxy/sxx; c=my-p*mx
    rms=math.sqrt(sum((y-(c+p*x))**2 for x,y in zip(xs,ys))/n)
    return p,rms
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d ===='%d)
    print('%3s %4s %8s %8s %8s %8s %8s %8s'%('n','G','EX1','R11-1','A','W','Cov','chk'))
    for r in S:
        E2=r['EX1']**2; Y=r['Y']; Y2=r['Y2']; S2b=r['S2b']; YY=r['YY']
        A=sum(S2b)/E2
        W=sum(Y2[b]-Y[b]**2-S2b[b] for b in range(NB))/E2
        CC=sum(YY[b][c]-Y[b]*Y[c] for b in range(NB) for c in range(NB) if b!=c)/E2
        print('%3d %4d %8.1f %8.5f %8.5f %+8.5f %+8.5f %8.1e'%(r['n'],r['G'],r['EX1'],r['R11']-1,A,W,CC,abs(A+W+CC-(r['R11']-1))))
    print('-- 每 bin: E KC, E Y, lambda=EY/EKC, E[Z^2]/EKC=lambda^2(1+cv^2), cv^2, A_b=ES2_b/E2 --')
    for r in S:
        E2=r['EX1']**2; m=r['G']; Y=r['Y']; S2b=r['S2b']
        EK=[sum(p[4][b] for p in r['pairs'])/m for b in range(NB)]
        EX2=[sum(p[3][b] for p in r['pairs'])/m for b in range(NB)]
        print('n=%2d  '%r['n']+' '.join('%d:'%BINS[b][0]+('%.2f/%.2f/%.2f/%.2f/%+.3f/%.4f'%(
            EK[b],Y[b],(Y[b]/EK[b] if EK[b]>0 else 0),(EX2[b]/EK[b] if EK[b]>0 else 0),
            ((EX2[b]/EK[b])/((Y[b]/EK[b])**2)-1 if EK[b]>0 and Y[b]>0 else 0),S2b[b]/E2)) for b in range(min(NB,6))))
    print('-- 指数（对 n 的 log-log 斜率）--')
    ns=[r['n'] for r in S]
    for lab,fn in [('A',lambda r:sum(r['S2b'])/r['EX1']**2),
                   ('EY3',lambda r:r['Y'][0]),
                   ('EYtot',lambda r:sum(r['Y'])),
                   ('EKC3',lambda r:r['KCm'][0] if 'KCm' in r else sum(p[4][0] for p in r['pairs'])/r['G']),
                   ('EY4',lambda r:r['Y'][1]),
                   ('EY5',lambda r:r['Y'][2])]:
        try: ys=[fn(r) for r in S]
        except Exception as e:
            print(lab,'skip',e); continue
        if any(y<=0 for y in ys): print(lab,'has zero'); continue
        p,rms=logfit([math.log(x) for x in ns],[math.log(y) for y in ys])
        print('%-6s exponent %+.3f  rms %.3f'%(lab,p,rms))
print('DONE')
