# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
exec(open('research/r1845_pred.py').read().split("o4=moments")[0])
o=moments(4,240)
g=math.gamma(0.25)/(4.0*math.gamma(0.75))
c4=math.sqrt(2*2/3.0)
print('pred coef loops/doubles=%.5f sum=%.5f'%(g*c4*0.5,g*c4*1.0))
for k in (40,60,80,100,120,160,200,240):
    r=o[k]
    print('k=%3d EL-1/2*%.4f ED-1/4*%.4f sum*%.4f  VarL=%.4f VarD=%.4f Cov=%+.4f VarSum=%.4f'%(
      k,(r['EL']-0.5)*math.sqrt(k),(r['ED']-0.25)*math.sqrt(k),(r['EL']+r['ED']-0.75)*math.sqrt(k),
      r['VarL'],r['VarD'],r['Cov'],r['VarSum']))
