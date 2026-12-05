
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
a=next(i for i,l in enumerate(L) if l.startswith('### 9.4'))
b=next(i for i,l in enumerate(L) if l.startswith('### 9.5'))
tot=0
for i in range(a,b):
    l=L[i]
    if len(l)>260:
        tot+=len(l)
        print(i+1,len(l),l[:110])
print('sum long chars',tot,'region',b-a)
