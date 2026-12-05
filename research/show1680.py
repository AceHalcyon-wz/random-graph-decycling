# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
d=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read().split(b'\n')
for i in (1608,2176):
    s=d[i-1].decode('utf-8')
    print('LINE',i,'pipes=',s.count('|'),'chars=',len(s))
    print(s)
    print('---')
