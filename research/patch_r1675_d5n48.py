# -*- coding: utf-8 -*-
import sys
sys.stdout.reconfigure(encoding='utf-8')
MD=r'D:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
raw=open(MD,'rb').read()
cr0=raw.count(b'\r'); lf0=raw.count(b'\n'); d0=raw.count(b'$')
pairs=[
 (r'$d=5$ 的 $\mathbb{E}X_{\mathrm{pf}}=0.31/0.50/0.133/0.0519/0.075$（$n=16/24/32/40/40$，$G=231/18/78/135/200$，后两点独立批）',
  r'$d=5$ 的 $\mathbb{E}X_{\mathrm{pf}}=0.31/0.50/0.133/0.0519/0.075/0.050$（$n=16/24/32/40/40/48$，$G=231/18/78/135/200/120$，$n=40$ 的两批独立）'),
 (r'在 $n=16$–$40$ 上不增反降', r'在 $n=16$–$48$ 上不增反降'),
]
for a,b in pairs:
    A=a.encode('utf-8');B=b.encode('utf-8')
    c=raw.count(A); print('occ',c,a[:28]); assert c==1
    raw=raw.replace(A,B)
assert raw.count(b'\r')==cr0 and raw.count(b'\n')==lf0, 'line endings changed'
assert raw.count(b'$')==d0+2, ('dollar',d0,raw.count(b'$'))
assert raw.count(b'$')%2==0
open(MD,'wb').write(raw)
print('bytes',len(raw),'LF',raw.count(b'\n'),'CR',raw.count(b'\r'),'dollar',raw.count(b'$'))
