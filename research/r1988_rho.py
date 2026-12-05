# -*- coding: utf-8 -*-
# r1988_rho.py : 逐 bin 的 rho_b 与份额
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('D:/Users/15272/Desktop/AI4MATH/logs/r1983_carriers.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
allr=[]
for d in (4,3):
    print('\n==== d=%d  rho_b = E S2_b/(E Y_b)^2 ; share_b = E Y_b/E X1 ===='%d)
    for r in [x for x in rows if x['d']==d]:
        Y=r['Y']; S2b=r['S2b']; EX1=r['EX1']
        rho=[(S2b[b]/(Y[b]**2) if Y[b]>0 else 0) for b in range(NB)]
        sh=[Y[b]/EX1 for b in range(NB)]
        allr += [v for v in rho if v>0]
        print('n=%2d '%r['n']+' '.join('%d:%.3f/%.3f'%(BINS[b][0],rho[b],sh[b]) for b in range(min(NB,7))))
print('\n全局 rho_b 最大 %.3f、非零个数 %d；分 d: d4 max=%.3f, d3 max=%.3f'%(
    max(allr),len(allr),
    max(v for r in rows if r['d']==4 for v in [(r['S2b'][b]/(r['Y'][b]**2) if r['Y'][b]>0 else 0) for b in range(NB)]),
    max(v for r in rows if r['d']==3 for v in [(r['S2b'][b]/(r['Y'][b]**2) if r['Y'][b]>0 else 0) for b in range(NB)])))
# 长环类质量份额：short (l<=6) vs long
for d in (4,3):
    print('d=%d 短环(<=6)质量份额/长环份额/A 分解:'%d)
    for r in [x for x in rows if x['d']==d]:
        Y=r['Y']; EX1=r['EX1']; S2b=r['S2b']; E2=EX1*EX1
        shorts=sum(Y[:4]); longs=sum(Y[4:])
        A_sh=sum(S2b[:4])/E2; A_lg=sum(S2b[4:])/E2
        print('  n=%2d  Yshort=%.1f Ylong=%.1f  share_short=%.3f  A_short=%.5f A_long=%.5f'%(
            r['n'],shorts,longs,shorts/EX1,A_sh,A_lg))
print('DONE')
