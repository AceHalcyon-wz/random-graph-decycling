# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=b.split(b'\n')
for idx in [1634,2215,1631,2210]:
    s=lines[idx-1].decode('utf-8')
    print('=== ',idx,'pipes=',s.count('|'))
    print(s)
    print()
