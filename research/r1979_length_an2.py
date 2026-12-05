# -*- coding: utf-8 -*-
# r1979_length_an2.py : 修正版长度分辨分解（Var Y_b 而非 E Y_b^2）
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1977_length.json'))
BINS=rows[0]['BINS']; NB=len(BINS)
def parts(r):
    m=r['G']; EX1=r['EX1']; E2=EX1*EX1
    Y=r['Y']; Y2=r['Y2']; S2b=r['S2b']; YY=r['YY']
    ES2=sum(S2b)
    A=ES2/E2
    Wb=[(Y2[b]-Y[b]**2-S2b[b])/E2 for b in range(NB)]
    CC=sum(YY[b][c]-Y[b]*Y[c] for b in range(NB) for c in range(NB) if b!=c)/E2
    return dict(E2=E2,EX1=EX1,A=A,Wb=Wb,W=sum(Wb),CC=CC,Rm1=r['R11']-1,ES2=ES2,
                U=[(Y2[b]-S2b[b])/E2 for b in range(NB)])
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d ===='%d)
    print('%3s %4s %9s %8s %8s %8s %8s %9s %8s'%('n','G','EX1','R11-1','A','W','Cov','A+W+Cov','resid'))
    for r in S:
        p=parts(r); lhs=p['A']+p['W']+p['CC']
        print('%3d %4d %9.1f %8.5f %8.5f %+8.5f %+8.5f %9.5f %8.1e'%(r['n'],r['G'],p['EX1'],p['Rm1'],p['A'],p['W'],p['CC'],lhs,abs(lhs-p['Rm1'])))
    print('-- U_b=(E Y_b^2 - E S2_b)/E2（原始"同长度不同环"对）与 W_b（扣掉 (EY_b)^2）--')
    print('  n ' + ' '.join('%9s'%('%d-%d'%(BINS[b][0],BINS[b][1])) for b in range(NB)))
    for r in S:
        p=parts(r); print('U%2d '%r['n'] + ' '.join('%+9.4f'%p['U'][b] for b in range(NB)))
    for r in S:
        p=parts(r); print('W%2d '%r['n'] + ' '.join('%+9.4f'%p['Wb'][b] for b in range(NB)))
print('\n-- d=4 A_b/E2 份额（各长度 bin 对 A 的贡献）--')
for r in [x for x in rows if x['d']==4]:
    E2=r['EX1']**2
    print('%3d '%r['n'] + ' '.join('%8.4f'%(r['S2b'][b]/E2) for b in range(NB)) + '  sum=%.4f'%(sum(r['S2b'])/E2))
print('\n-- d=4 E Y_b（各长度承载对象数）--')
for r in [x for x in rows if x['d']==4]:
    print('%3d '%r['n'] + ' '.join('%8.2f'%r['Y'][b] for b in range(NB)) + '  sum=%.2f'%sum(r['Y']))
print('\n-- d=4 (E Y_b)^2/E2（Var Y_b 的"均值平方"项）--')
for r in [x for x in rows if x['d']==4]:
    E2=r['EX1']**2
    print('%3d '%r['n'] + ' '.join('%8.4f'%(r['Y'][b]**2/E2) for b in range(NB)) + '  sum=%.4f'%(sum(x**2 for x in r['Y'])/E2))
print('\n-- 单 bin 的 Var Y_b/E2 --')
for r in [x for x in rows if x['d']==4]:
    E2=r['EX1']**2
    print('%3d '%r['n'] + ' '.join('%8.4f'%((r['Y2'][b]-r['Y'][b]**2)/E2) for b in range(NB)))
print('DONE')
