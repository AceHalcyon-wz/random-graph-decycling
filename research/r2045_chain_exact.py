# -*- coding: utf-8 -*-
# r2045_chain_exact.py : 在 (n,d) 精确点验证 R1652 三重分解链（全部量精确，无 MC）
import sys,json
from math import comb,factorial
from fractions import Fraction as F
sys.path.insert(0,r'D:/Users/15272/Desktop/AI4MATH/research')
from r2021_cm_ratio import lnp, ratio_raw
import math
sys.stdout.reconfigure(encoding='utf-8')

# 精确数据：CM 侧来自 R1694 exact_pf2；simple 侧来自本轮完全枚举
DATA=[
 dict(n=4,d=3,k=3,G=1,CM_EX=2.8051948051948052,CM_EX2=9.163636363636364,EX=4.0,EX2=16.0),
 dict(n=6,d=4,k=4,G=15,CM_EX=2.09772943,CM_EX2=7.53367310,EX=3.0,EX2=9.0),
 dict(n=8,d=3,k=6,G=19355,CM_EX=9.70584564,CM_EX2=112.70952464,EX=15.739602169981916,EX2=248.1880650994575),
 dict(n=9,d=4,k=6,G=1024380,CM_EX=3.2536764270381573,CM_EX2=18.814553411294174,EX=5.88929889298893,EX2=37.16605166051661),
]
def dbld(x):  # (x-1)!! with x even
    return math.exp(math.lgamma(x+1)-math.lgamma(x//2+1)-x/2*math.log(2.0))
out=[]
for D in DATA:
    n,d,k,G=D['n'],D['d'],D['k'],D['G']; m=n-k
    EXraw_CM=comb(n,m)*math.exp(lnp(n,d,k,m))
    ratio_raw_CM,_=ratio_raw(n,d)
    pi=G*factorial(d)**n/dbld(d*n)
    U=D['CM_EX']/EXraw_CM
    J=pi*U*(D['EX']/D['CM_EX'])
    ratio_CM_pf=D['CM_EX2']/D['CM_EX']**2
    ratio_simple_pf=D['EX2']/D['EX']**2
    V=ratio_CM_pf*U*U/ratio_raw_CM
    S=ratio_simple_pf*J*J/(ratio_raw_CM*pi)
    Rpf=D['EX']/D['CM_EX']
    pred2=ratio_raw_CM*V/(U*U); pred3=ratio_raw_CM*pi*S/(J*J)
    row=dict(n=n,d=d,k=k,G=G,EXraw_CM=EXraw_CM,EX_pf_CM=D['CM_EX'],EX_pf_simple=D['EX'],
             pi=pi,U=U,J=J,ratio_raw_CM=ratio_raw_CM,ratio_CM_pf=ratio_CM_pf,
             ratio_simple_pf=ratio_simple_pf,Vbar=V,Sbar=S,Rpf=Rpf,
             chk2=pred2-ratio_CM_pf,chk3=pred3-ratio_simple_pf,
             Lambda=ratio_simple_pf/ratio_CM_pf,
             over_simple=ratio_simple_pf-1,over_CM=ratio_CM_pf-1,
             suppression=(ratio_simple_pf-1)/(ratio_CM_pf-1) if ratio_CM_pf>1 else None)
    out.append(row)
    print('n=%d d=%d G=%d'%(n,d,G))
    for key in ['EXraw_CM','EX_pf_CM','EX_pf_simple','pi','U','J','ratio_raw_CM','ratio_CM_pf','ratio_simple_pf','Vbar','Sbar','Rpf','chk2','chk3','Lambda','suppression']:
        v=row[key]; print('   %-16s %.10f'%(key,v))
json.dump(out,open(r'D:/Users/15272/Desktop/AI4MATH/logs/r2045_chain.json','w'),indent=1)
