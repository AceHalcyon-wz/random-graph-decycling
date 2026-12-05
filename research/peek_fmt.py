# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
for i in (1568,1569,1570,1571,2117,2118,2119,2120):
    print(i+1, lines[i].decode('utf-8')[:400])
    print('   pipes', lines[i].decode('utf-8').count('|'))
