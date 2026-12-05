# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); dol0=raw.count(b'$')
pairs=[(b'$67\\$',b'$67\\%$'),(b'$61\\$',b'$61\\%$')]
tot=0
for a,b in pairs:
    c=raw.count(a); tot+=c
    raw=raw.replace(a,b)
    print(a,c)
print('total replaced',tot)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0
print('dollars',raw.count(b'$'),'even',raw.count(b'$')%2==0)
open(MD,'wb').write(raw)
print('bytes',len(raw))
