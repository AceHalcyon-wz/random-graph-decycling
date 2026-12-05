# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().decode('utf-8')
L=raw.split('\n')
for i in range(1145,1158):
    l=L[i-1]
    print('\n[%d] len=%d :: %s'%(i,len(l),l[:1500]))
