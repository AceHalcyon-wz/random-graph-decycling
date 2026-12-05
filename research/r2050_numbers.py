# -*- coding: utf-8 -*-
# r2050_numbers.py : 汇总 R1695 body 要引用的所有数字（含精确分数）
import json,sys
from fractions import Fraction as Fr
sys.stdout.reconfigure(encoding='utf-8')
base=r'D:/Users/15272/Desktop/AI4MATH/logs/'
ch=json.load(open(base+'r2045_chain.json'))
d83=json.load(open(base+'r2047_83_detail.json'))
d94=json.load(open(base+'r2046_94_detail.json'))
ov=json.load(open(base+'r2049_ovl.json'))
print('--- 精确枚举（四点的 EX/EX2/ratio）---')
for R,n,d,G,EX,EX2 in [(ch[0],4,3,1,4.0,16.0),(ch[1],6,4,15,3.0,9.0),
                       (ch[2],8,3,19355,Fr(8704,553),Fr(137248,553)),
                       (ch[3],9,4,1024380,Fr(100548,17073),None)]:
    print(n,d,'G=',G,'EX=',EX if isinstance(EX,int) else (EX,float(EX)),
          'EX2=',EX2)
# (9,4) 精确整数
G=1024380; xpf_tot=d94['cdist'][1]+d94['cdist'][2]; xraw_tot=6*G; bad_tot=xraw_tot-xpf_tot
print('(9,4) Xraw 总数',xraw_tot,'Xpf 总数',xpf_tot,'bad 总数',bad_tot,'EX=',Fr(xpf_tot,G),float(Fr(xpf_tot,G)))
print('(9,4) EX^2 小数',37.16605166051661)
print('(9,4) T3 直方图',d94['T3h'])
print('(9,4) Xpf 直方图',d94['Xpfh'])
print('(8,3) Xpf 直方图',d83['Xpfh'],'Xraw',d83['Xrawh'],'cdist',d83['cdist'])
print('(8,3) EX=8704/553=',float(Fr(8704,553)),' EX2=137248/553=',float(Fr(137248,553)),
      ' ratio=',float(Fr(137248,553)/Fr(8704,553)**2))
print('--- 链 ---')
for R in ch:
    print(R['n'],R['d'],'pi=%.10f U=%.10f J=%.10f rawCM=%.10f CMpf=%.10f Vbar=%.10f Sbar=%.10f Rpf=%.10f Lambda=%.10f'%(
        R['pi'],R['U'],R['J'],R['ratio_raw_CM'],R['ratio_CM_pf'],R['Vbar'],R['Sbar'],R['Rpf'],R['Lambda']))
print('--- 重叠剖面绝对贡献 ---')
for o in ov:
    n,d=o['n'],o['d']
    for tag in ('raw','pf'):
        pr=o[tag]['prof']; EX=o[tag]['EX']
        print(n,d,tag,'EX=%.6f'%EX,[(s,round(pr[s],6),round(pr[s]/(o[tag]['EX2'])*100,2)) for s in sorted(pr)])
print('--- CM 侧 t 分块（R1694）---')
print('(9,4) shares 0.2766/0.3160/0.2345/0.1729 ; EX2CM=',ch[3]['EX_pf_CM'],ch[3]['CM_EX2'] if 'CM_EX2' in ch[3] else '')
