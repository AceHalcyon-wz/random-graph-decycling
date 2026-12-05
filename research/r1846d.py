# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
g=math.gamma(0.25)/(4*math.gamma(0.75))
print('gamma const=%.6f'%g)
for d in (3,4,5,6,7):
    c=math.sqrt(2.0*(d-2)/(d-1))
    print('d=%d c=%.6f loops/doubles coef=%.5f sum=%.5f'%(d,c,g*c*0.5,g*c))
