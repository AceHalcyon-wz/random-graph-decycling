# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read(); cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); d0=raw.count(b'$')
a=r'（$n\ge24$ 平台 $0.617\pm0.014$）'.encode('utf-8')
b=r'（$n\ge24$ 平台 $0.617\pm0.007$）'.encode('utf-8')
c=raw.count(a); print('occ',c); assert c==1
raw=raw.replace(a,b)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0 and raw.count(b'$')==d0
open(MD,'wb').write(raw); print('ok bytes',len(raw))
