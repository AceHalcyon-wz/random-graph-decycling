# -*- coding: utf-8 -*-
# r2017b_frac1_law.py : 简单图 frac1 序列 vs CM 精确 frac1；n^{-1/4} 归一化
import json, math, sys
sys.path.insert(0,'research')
from r2016_frac1 import solve2
pts={}
for f in ('logs/r1965_msec.json','logs/r1971_sector_ext.json','logs/r1972_sector2.json','logs/r1974_cycobj_big.json'):
    for r in json.load(open(f)):
        if r.get('d')!=4: continue
        n=r['n']; f1=r.get('frac1', (r['EX1']/r['EX'] if 'EX1' in r and r.get('EX') else None))
        if f1 is None: continue
        pts.setdefault(n,[]).append((f,f1,r.get('G')))
rows=[]
for n in sorted(pts):
    vals=[(f,v,g) for f,v,g in pts[n]]
    f1=sum(v for f,v,g in vals)/len(vals)
    spread=max(v for f,v,g in vals)-min(v for f,v,g in vals)
    k,Wk,Bk=solve2(4,n)
    fcm=float(Wk/Bk)
    rows.append((n,f1,spread,fcm,f1/fcm,math.log(f1)+0.25*math.log(n)))
    print('n=%2d simple=%.4f (spread %.4f, %d batch) CM=%.4f ratio=%.3f  ln f1+0.25ln n=%.4f'%(n,f1,spread,len(vals),fcm,f1/fcm,math.log(f1)+0.25*math.log(n)))
# fits
def fit(xs,ys):
    m=len(xs); S=[sum(x**i for x in xs) for i in range(5)]; T=[sum((x**i)*y for x,y in zip(xs,ys)) for i in range(3)]
    # 2 param
    A=[[S[0],S[1]],[S[1],S[2]]]; b=[T[0],T[1]]
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    a=(b[0]*A[1][1]-A[0][1]*b[1])/det; p=(A[0][0]*b[1]-b[0]*A[1][0])/det
    rms=(sum((y-(a+p*x))**2 for x,y in zip(xs,ys))/m)**0.5
    return a,p,rms
xs=[math.log(r[0]) for r in rows]; ys=[math.log(r[1]) for r in rows]
a,p,rms=fit(xs,ys)
print('simple frac1 ~ n^%.4f (prefactor e^a=%.3f rms=%.4f)'%(p,math.exp(a),rms))
xs2=[math.log(r[0]) for r in rows if r[0]>=21]; ys2=[math.log(r[1]) for r in rows if r[0]>=21]
a2,p2,rms2=fit(xs2,ys2)
print('n>=21 subset: n^%.4f (prefactor %.3f rms %.4f)'%(p2,math.exp(a2),rms2))
# ratio simple/CM growth
xs3=[r[0] for r in rows]; ys3=[math.log(r[4]) for r in rows]
print('ratio simple/CM:', ' '.join('%.2f@%d'%(r[4],r[0]) for r in rows))
a3,p3,rms3=fit([math.log(x) for x in xs3],ys3)
print('ratio ~ n^%.4f (rms %.4f)'%(p3,rms3))
