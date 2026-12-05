# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open(r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
bl=[l for l in lines if l.startswith('**R1665（'.encode())][0].decode('utf-8')
import re
i=bl.find('精确枚举在')
print(bl[i:i+520])
j=bl.find('已推到')
print('...',bl[j-60:j+150])
