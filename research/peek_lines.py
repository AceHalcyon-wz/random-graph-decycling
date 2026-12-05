# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
b=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=b.split(b'\n')
for idx in [1633,1634,2214,2215,1189,1190]:
    s=lines[idx-1].decode('utf-8')
    print(idx,'pipes=',s.count('|'),'len=',len(s))
    print('   ',s[:300])
