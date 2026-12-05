# -*- coding: utf-8 -*-
import sys, shutil, time, os
sys.stdout.reconfigure(encoding='utf-8')
MD='D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); txt=raw.decode('utf-8')
import re
for m in re.finditer(r'2\.456\(90\)',txt):
    print('CTX>>',repr(txt[m.start()-60:m.start()+120]))
    print('---')
print('count 2.456(90):',txt.count('2.456(90)'))
