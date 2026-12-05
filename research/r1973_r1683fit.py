# -*- coding: utf-8 -*-
import json,sys,math
sys.stdout.reconfigure(encoding='utf-8')
ext=json.load(open('logs/r1969_cycobj_ext.json'))
an=json.load(open('logs/r1970_cycobj_an.json'))
sec1=json.load(open('logs/r1965_msec.json'))
sec2=json.load(open('logs/r1972_sector2.json'))
def mean(x): return sum(x)/len(x)
def norm(r):
    if 'ex11' in r: return r
    G=r['G']; s=r['sectors']; EX=r['EX']; EX1=r['EX1']; EXm=EX-EX1
    P11=s['1-1']; P12=s['1-2']; P22=s['2-2']
    EX1sq=P11/G; EX1Xm=P12/G; EXmsq=P22/G
    ex11=(EX1sq-EX1*EX1)/(EX*EX); ex12=2*(EX1Xm-EX1*EXm)/(EX*EX); ex22=(EXmsq-EXm*EXm)/(EX*EX)
    r=dict(r); r.update(ex11=ex11,ex12=ex12,ex22=ex22,R11=EX1sq/(EX1*EX1),
        rho_x=EX1Xm/(EX1*EXm),Rmm=EXmsq/(EXm*EXm))
    return r
print('=== 扇区分解（r1965 + r1972）d4 ===')
print('%3s %8s %8s %8s %8s %7s %7s %7s %7s %5s'%('n','ratio-1','ex11','ex12','ex22','rho_x','Rmm','Cnet','R11-1','G'))
rows=[]
for r in [norm(x) for x in sec1+sec2]:
    if r['d']!=4: continue
    rows.append((r['n'],r['ratio']-1,r['ex11'],r['ex12'],r['ex22'],r['rho_x'],r['Rmm'],(r['ratio']-1)*r['n']**0.5,r['R11']-1,r['G']))
rows.sort()
for t in rows:
    print('%3d %8.5f %+8.5f %+8.5f %+8.5f %7.4f %7.3f %7.4f %8.5f %5d'%t)
print()
print('=== 环块分解 d4 ===')
print('%3s %4s %7s %8s %8s %8s %7s %6s %6s %6s %8s'%('n','G','EX1','R11-1','A','B-1','C11','K','lam','D','Apred'))
for q in an:
    if q['d']!=4: continue
    Apred=(1+q['D']/q['lam'])/q['K']
    print('%3d %4d %7.2f %8.5f %8.5f %+8.5f %7.4f %6.2f %6.2f %6.3f %8.5f'%(
        q['n'],q['G'],q['EX1'],q['R11m1'],q['A'],q['Bm1'],q['C11'],q['K'],q['lam'],q['D'],Apred))
print()
print('=== d3 ===')
print('%3s %4s %9s %8s %8s %8s %7s %7s %6s %8s'%('n','G','EX1','R11-1','A','B-1','C11','K','lam','D'))
for q in an:
    if q['d']!=3: continue
    print('%3d %4d %9.2f %8.5f %8.5f %+8.5f %7.4f %7.2f %6.2f %8.3f'%(
        q['n'],q['G'],q['EX1'],q['R11m1'],q['A'],q['Bm1'],q['C11'],q['K'],q['lam'],q['D']))
print()
d4=[q for q in an if q['d']==4]
xs=[math.log(q['n']) for q in d4]; ys=[math.log(q['A']) for q in d4]
mx=mean(xs); my=mean(ys); p=-sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
res=[y-(my+p*(x-mx)) for x,y in zip(xs,ys)]
sp=(sum(e*e for e in res)/(len(xs)-2)/sum((x-mx)**2 for x in xs))**0.5
c=math.exp(my+p*mx)
print('d4: A = %.4f n^{-%.3f+-%.3f}  rms %.4f'%(c,p,sp,(sum(e*e for e in res)/len(res))**0.5))
best=None
for pp in [1.5+0.02*i for i in range(56)]:
    X=[q['n']**(-pp) for q in d4]; Y=[q['R11m1'] for q in d4]
    n=len(X); mx2=mean(X); my2=mean(Y)
    cc=sum((x-mx2)*(y-my2) for x,y in zip(X,Y))/sum((x-mx2)**2 for x in X); pi=my2-cc*mx2
    rms=(sum((y-cc*x-pi)**2 for x,y in zip(X,Y))/n)**0.5
    if best is None or rms<best[0]: best=(rms,pp,cc,pi)
print('joint: R11-1 = %.4f n^-%.2f + %.5f  rms %.5f'%(best[2],best[1],best[3],best[0]))
pp=best[1]; cc=best[2]; pi=best[3]
for q in d4:
    print('  n=%2d C11 pred %.4f obs %.4f | R11-1 pred %.5f obs %.5f'%(q['n'],(cc*q['n']**(-pp)+pi)*q['n']**0.5,q['C11'],cc*q['n']**(-pp)+pi,q['R11m1']))
if pi>0:
    nstar=((2*(pp-0.5)*cc)/pi)**(1.0/pp)
    print('C11 极小 n*=%.1f C11(n*)=%.4f'%(nstar,(cc*nstar**(-pp)+pi)*nstar**0.5))
json.dump(dict(A_fit=dict(c=c,p=p,sp=sp),joint=dict(c=cc,p=pp,pi=pi,rms=best[0]),
               sector=[dict(n=t[0],ratio_m1=t[1],ex11=t[2],ex12=t[3],ex22=t[4],rho_x=t[5],Rmm=t[6],Cnet=t[7],R11m1=t[8],G=t[9]) for t in rows]),
          open('logs/r1973_r1683fit.json','w'))
print('DONE')
