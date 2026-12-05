# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('D:/Users/15272/Desktop/AI4MATH/随机图去环数.md','rb').read()
lines=raw.split(b'\n')
for i,l in enumerate(lines):
    if l.startswith(b'| R1664 |'): print(i+1, l.decode('utf-8')[:700]); print('---')
    if l.startswith(b'- **\xe5\x89\xa9\xe4\xbd\x99\xe7\xa1\xac\xe6\xad\xa5**'): print('HARD line',i+1,'len',len(l))
