# -*- coding: utf-8 -*-
import json,sys
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1969_cycobj_ext.json'))
def mean(x): return sum(x)/len(x)
def corr(a,b):
    n=len(a); ma=mean(a); mb=mean(b)
    sa=sum((x-ma)**2 for x in a); sb=sum((x-mb)**2 for x in b)
    sab=sum((x-ma)*(y-mb) for x,y in zip(a,b))
    return sab/((sa*sb)**0.5) if sa>0 and sb>0 else 0
print('%-3s %-2s %4s %8s %8s %8s %9s %8s %7s %7s %7s %7s %7s'%('n','d','G','EX1','R11-1','A','B-1','C11','K','lam','D','share3','c3'))
tab=[]
for r in rows:
    P=r['pairs']; m=len(P)
    X1=[p[0] for p in P]; S2=[p[1] for p in P]; K=[p[2] for p in P]
    l3=[p[4] for p in P]; T3=[p[7] for p in P]
    Ds=[]
    for x,s2,kk in zip(X1,S2,K):
        if kk<2: continue
        lam=x/kk; v=(s2-x*x/kk)/(kk-1)
        Ds.append(v/lam if lam>0 else 0)
    D=mean(Ds)
    EX1=r['EX1']
    b=corr(l3,T3); 
    # slope
    n=len(l3); mx=mean(T3); my=mean(l3)
    sxx=sum((t-mx)**2 for t in T3); sxy=sum((t-mx)*(y-my) for t,y in zip(T3,l3))
    bsl=sxy/sxx if sxx>0 else 0
    vT=sxx/n; vX3=sum((y-my)**2 for y in l3)/n
    c3=(bsl*bsl*vT)/(EX1*EX1)
    c3tot=vX3/(EX1*EX1)
    # cross-length correlations
    l4=[p[5] for p in P]; l5=[p[6] for p in P]
    r34=corr(l3,l4); r35=corr(l3,l5); r45=corr(l4,l5)
    r3X=corr(l3,X1)
    tab.append(dict(n=r['n'],d=r['d'],G=m,EX1=EX1,R11m1=r['R11']-1,C11=(r['R11']-1)*r['n']**0.5,A=r['A'],Bm1=r['B']-1,
        K=r['mK'],lam=EX1/r['mK'],D=D,share3=my/EX1,bsl=bsl,rT3=b,c3=c3,c3tot=c3tot,
        T3=mx,T4=r['mT4'],T5=r['mT5'],ml4=r['ml4'],ml5=r['ml5'],fsame=r['fsame'],
        r34=r34,r35=r35,r45=r45,r3X=r3X))
    print('%2d  %d %4d %9.2f %8.5f %8.5f %+9.5f %8.4f %7.2f %7.2f %7.4f %7.3f %8.5f'%(
        r['n'],r['d'],m,EX1,r['R11']-1,r['A'],r['B']-1,(r['R11']-1)*r['n']**0.5,r['mK'],EX1/r['mK'],D,my/EX1,c3))
print()
print('%-3s %-2s %7s %7s %7s %7s %7s %7s %7s %7s %7s'%('n','d','bsl','rT3','c3','c3tot','share4','share5','r34','r35','r45'))
for q in tab:
    print('%2d  %d %7.3f %7.3f %8.5f %8.5f %7.4f %7.4f %+7.3f %+7.3f %+7.3f'%(
        q['n'],q['d'],q['bsl'],q['rT3'],q['c3'],q['c3tot'],q['ml4']/q['EX1'],q['ml5']/q['EX1'],q['r34'],q['r35'],q['r45']))
# 拟合 A 与 K 的幂律、C11 趋势、plateau
d4=[q for q in tab if q['d']==4]
import math
xs=[math.log(q['n']) for q in d4]; ys=[math.log(q['A']) for q in d4]
n=len(xs); mx=mean(xs); my=mean(ys)
sl=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
print()
print('d4: A ~ n^%.3f'%sl)
pl=[q['Bm1'] for q in d4 if q['n']>=18]
print('d4 B-1 (n>=18): mean %.5f sd %.5f sem %.5f  list %s'%(mean(pl),(sum((x-mean(pl))**2 for x in pl)/(len(pl)-1))**0.5,(sum((x-mean(pl))**2 for x in pl)/(len(pl)-1))**0.5/len(pl)**0.5,['%.4f'%v for v in pl]))
pl3=[q['Bm1'] for q in tab if q['d']==3 and q['n']>=20]
print('d3 B-1 (n>=20): mean %.5f sd %.5f  list %s'%(mean(pl3),(sum((x-mean(pl3))**2 for x in pl3)/(len(pl3)-1))**0.5,['%.4f'%v for v in pl3]))
print('d4 C11 list',['%.3f'%q['C11'] for q in d4])
print('d4 R11-1 list',['%.4f'%q['R11m1'] for q in d4])
json.dump(tab,open('logs/r1970_cycobj_an.json','w'))
print('DONE')
