# -*- coding: utf-8 -*-
# r1978_length_an.py : 长度分辨分解的汇总与拟合
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1977_length.json'))
BINS=rows[0]['BINS']
NB=len(BINS)
print('bins:',BINS)
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d ===='%d)
    print('%3s %4s %9s %8s %8s %8s %8s %8s %8s'%('n','G','EX1','R11-1','A','W/EY2','Cov/EY2','B-1','chk'))
    for r in S:
        EX1=r['EX1']; E2=EX1*EX1
        W=sum(r['Y2'][b]-r['S2b'][b] for b in range(NB))
        CC=sum(r['YY'][b][c]-r['Y'][b]*r['Y'][c] for b in range(NB) for c in range(NB) if b!=c)
        chk=abs(r['A']+(W+CC)/E2-(r['R11']-1))
        print('%3d %4d %9.1f %8.5f %8.5f %+8.5f %+8.5f %+8.5f %8.1e'%(r['n'],r['G'],EX1,r['R11']-1,r['A'],W/E2,CC/E2,(W+CC)/E2,chk))
    print('-- A_b 分解（占 A 的份额）--')
    print('  n ' + ' '.join('%7s'%str(BINS[b][0]) for b in range(NB)))
    for r in S:
        A=r['A'] if r['A']>0 else 1
        print('%3d '%r['n'] + ' '.join('%7.4f'%(r['S2b'][b]/r['EX1sq']) for b in range(NB)))
    print('-- W_b/E2（同长度不同环对）--')
    for r in S:
        E2=r['EX1sq']
        print('%3d '%r['n'] + ' '.join('%+7.4f'%((r['Y2'][b]-r['S2b'][b])/E2) for b in range(NB)))
    print('-- 均值 Y_b（各长度类承载的环对象数）--')
    for r in S:
        print('%3d '%r['n'] + ' '.join('%7.2f'%r['Y'][b] for b in range(NB)))
    print('-- 跨长度相关系数（最大 n 点）--')
    r=S[-1]; EY=r['Y']; YY=r['YY']; E2=r['EX1sq']
    hdr='     '+' '.join('%6d'%BINS[b][0] for b in range(NB))
    print(hdr)
    for b in range(NB):
        line='%4d '%BINS[b][0]
        for c in range(NB):
            if b==c: line+='  1.00'; continue
            cov=YY[b][c]-EY[b]*EY[c]
            vb=YY[b][b]-EY[b]**2; vc=YY[c][c]-EY[c]**2
            cr=cov/math.sqrt(vb*vc) if vb>1e-12 and vc>1e-12 else 0.0
            line+=' %6.2f'%cr
        print(line)
# 幂律拟合 A_b 与 n（d=4）
def fit(xs,ys):
    m=len(xs); mx=sum(xs)/m; my=sum(ys)/m
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    p=sxy/sxx; q=my-p*mx
    res=[abs(y-(p*x+q)) for x,y in zip(xs,ys)]
    return p,q,max(res)
S=[r for r in rows if r['d']==4]
xs=[math.log(r['n']) for r in S]
print('\n-- d=4 各长度 bin 的 A_b 幂律 A_b ∝ n^p --')
for b in range(NB):
    ys=[math.log(max(r['S2b'][b]/r['EX1sq'],1e-12)) for r in S]
    p,q,rms=fit(xs,ys)
    print('bin %2d-%2d: p=%+.3f  A_b(n=48)=%.5f'%(BINS[b][0],BINS[b][1],p,S[-1]['S2b'][b]/S[-1]['EX1sq']))
print('\n-- d=4 W_b 与 Cov 的 n 依赖（除以 E2）--')
for b in range(NB):
    w=[(r['Y2'][b]-r['S2b'][b])/r['EX1sq'] for r in S]
    print('bin %2d-%2d: W_b/E2 = %s'%(BINS[b][0],BINS[b][1],' '.join('%+.4f'%z for z in w)))
print('DONE')
