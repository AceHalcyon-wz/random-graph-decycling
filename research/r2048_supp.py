# -*- coding: utf-8 -*-
# r2048_supp.py : 补充量：U_simple、pi_B=P(simple|B indep)=J/U_simple、pi_B/pi、Lambda、抑制因子；精确有理数
import sys,json
from fractions import Fraction as Fr
sys.stdout.reconfigure(encoding='utf-8')
rows=json.load(open(r'D:/Users/15272/Desktop/AI4MATH/logs/r2045_chain.json'))
print(' n  d   U_CM      U_simple   pi        pi_B      pi_B/pi  Lambda    suppr    Vbar     Sbar')
for R in rows:
    Us=R['EX_pf_simple']/ (R['EX_pf_simple']*0+R['EXraw_CM'])  # placeholder
    Usimple=None
    rows2=R
    # U_simple = J/pi_B；用简单侧实测 Xraw 精确值
    EXraw_simple={ (4,3):4.0,(6,4):3.0,(8,3):16.0,(9,4):6.0}[(R['n'],R['d'])]
    Us=R['EX_pf_simple']/EXraw_simple
    piB=R['J']/Us
    print('%2d %2d  %8.5f  %8.5f  %8.6f  %8.6f %7.4f %8.5f %8.5f %8.5f %8.6f'%(
      R['n'],R['d'],R['U'],Us,R['pi'],piB,piB/R['pi'],R['Lambda'],R['suppression'],R['Vbar'],R['Sbar']))
# (8,3) 精确有理数
p=Fr(16835,19355); EX=Fr(14)+2*p; EX2=Fr(196)+60*p
print('(8,3) EX=',EX,float(EX),' EX2=',EX2,float(EX2),' ratio=',float(EX2/EX**2))
print('(8,3) bad 总数=',19355-16835,' 其中 X_pf=14 的图=',2520,' bad 均值=',float(Fr(2*2520,19355)))
# (4,3),(6,4) 精确
print('(4,3) ratio=1 ;(6,4) ratio=1')
