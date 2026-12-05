# -*- coding: utf-8 -*-
# r1980_length_an3.py : A_b 幂律 + 跨长度协方差的秩一诊断
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1977_length.json'))
BINS=[[3,3],[4,4],[5,5],[6,6],[7,7],[8,8],[9,9],[10,10],[11,12],[13,16],[17,99]]
NB=len(BINS)
def fit(xs,ys):
    m=len(xs); mx=sum(xs)/m; my=sum(ys)/m
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    p=sxy/sxx; q=my-p*mx; res=max(abs(y-(p*x+q)) for x,y in zip(xs,ys))
    return p,q,res
for d in (4,3):
    S=[r for r in rows if r['d']==d]
    print('\n==== d=%d : A_b 幂律 ===='%d)
    print('%4s'%'bin'+''.join('%8d'%r['n'] for r in S)+'   p      share3@last')
    for b in range(NB):
        vals=[r['S2b'][b]/(r['EX1']**2) for r in S]
        if max(vals)<1e-9: 
            print('%4s'%('%d-%d'%tuple(BINS[b]))+''.join('%8.4f'%v for v in vals)); continue
        xs=[math.log(r['n']) for r in S]; ys=[math.log(max(v,1e-12)) for v in vals]
        p,q,res=fit(xs,ys)
        print('%4s'%('%d-%d'%tuple(BINS[b]))+''.join('%8.4f'%v for v in vals)+'  %+.3f'%p)
    A=[sum(r['S2b'])/r['EX1']**2 for r in S]
    print('A   '+''.join('%8.4f'%v for v in A))
    print('A3/A '+''.join('%8.3f'%(r['S2b'][0]/(r['EX1']**2)/A[i]) for i,r in enumerate(S)))
    print('\n-- 跨长度协方差的秩一诊断 q_bc=Cov(Y_b,Y_c)/(m_b m_c)；秩一要求 q_bc 与 (b,c) 无关且 =Var(xi) --')
    print('%3s %14s %10s %10s %8s'%('n','q_bc(mean)','q_bc(sd)','rel sd','R11-1'))
    for r in S:
        E2=r['EX1']**2; m=r['Y']; YY=r['YY']
        qs=[]
        for b in range(NB):
            for c in range(b+1,NB):
                if m[b]<0.05*sum(m) or m[c]<0.05*sum(m): continue
                cov=YY[b][c]-m[b]*m[c]; qs.append(cov/(m[b]*m[c]))
        if not qs: 
            print('%3d  -- (too few active bins)'%r['n']); continue
        mean=sum(qs)/len(qs); sd=(sum((q-mean)**2 for q in qs)/(len(qs)-1))**0.5 if len(qs)>1 else 0.0
        print('%3d %14.4f %10.4f %8.2f %8.4f  (pairs=%d)'%(r['n'],mean,sd,(sd/abs(mean) if mean else 0),r['R11']-1,len(qs)))
    print('\n-- Cov(Y_b,Y_c) 矩阵 (d4 最大 n) --')
    r=S[-1]; m=r['Y']; YY=r['YY']; E2=r['EX1']**2
    print('     '+''.join('%9s'%('%d-%d'%tuple(BINS[b])) for b in range(NB)))
    for b in range(NB):
        print('%4s '%('%d'%BINS[b][0])+''.join('%+9.5f'%((YY[b][c]-m[b]*m[c])/E2) for c in range(NB)))
print('DONE')
