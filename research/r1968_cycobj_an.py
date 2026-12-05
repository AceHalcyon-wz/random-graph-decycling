# -*- coding: utf-8 -*-
import json,sys
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open('logs/r1967_cycobj.json'))
print('%-4s %-3s %5s %8s %8s %8s %8s %7s %7s %7s %7s %7s'%('n','d','G','EX1','R11','A','B-1','Kbar','lam','D','Apois','fsame'))
out=[]
for r in rows:
    P=r['pairs']; m=len(P)
    X1=[p[0] for p in P]; S2=[p[1] for p in P]; K=[p[2] for p in P]
    l3=[p[4] for p in P]; T3=[p[6] for p in P]
    # block dispersion index per graph
    Ds=[]; Lams=[]
    for x,s2,kk in zip(X1,S2,K):
        if kk<2: continue
        lam=x/kk
        v=(s2-x*x/kk)/(kk-1)
        Ds.append(v/lam if lam>0 else 0); Lams.append(lam)
    D=sum(Ds)/len(Ds)
    lam=sum(X1)/sum(K)
    Apois=(1+1/lam)/(sum(K)/m)
    # triangle channel regression X3 = a + b*T3
    n=len(X1); mx=sum(T3)/n; my=sum(l3)/n
    sxx=sum((t-mx)**2 for t in T3); sxy=sum((t-mx)*(y-my) for t,y in zip(T3,l3))
    b=sxy/sxx if sxx>0 else 0; a=my-b*mx
    res=[y-a-b*t for t,y in zip(T3,l3)]
    vres=sum(e*e for e in res)/max(1,n-2); vT=sxx/n; vX3=sum((y-my)**2 for y in l3)/n
    EX1=r['EX1']
    c3=(b*b*vT)/(EX1*EX1) if EX1>0 else 0
    c3tot=vX3/(EX1*EX1)
    row=dict(n=r['n'],d=r['d'],G=m,EX1=EX1,R11=r['R11'],A=r['A'],Bm1=r['B']-1,Kbar=sum(K)/m,
             lam=lam,D=D,Apois=Apois,fsame=r['fsame'],
             tri=dict(b=b,a=a,R2=(1-vres/vX3) if vX3>0 else 0,vT=vT,vres=vres,c3=c3,c3tot=c3tot,
                      share3=my/EX1,T3bar=mx))
    out.append(row)
    print('%2d   %d  %4d %8.2f %8.5f %8.5f %+8.5f %7.2f %7.2f %7.3f %7.4f %7.4f'%(r['n'],r['d'],m,EX1,r['R11'],r['A'],r['B']-1,sum(K)/m,lam,D,Apois,r['fsame']))
print()
print('三角形通道: n d b a R2 vT vres c3 c3tot share3 T3bar')
for q in out:
    t=q['tri']
    print('%2d %d %7.3f %7.3f %6.3f %7.3f %7.3f %8.5f %8.5f %6.3f %6.3f'%(q['n'],q['d'],t['b'],t['a'],t['R2'],t['vT'],t['vres'],t['c3'],t['c3tot'],t['share3'],t['T3bar']))
json.dump(out,open('logs/r1968_cycobj_an.json','w'))
print('DONE')
