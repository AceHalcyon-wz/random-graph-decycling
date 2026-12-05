
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
a=next(i for i,l in enumerate(L) if l.startswith('## 12.'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
for i in range(a,b):
    l=L[i]
    if not l.strip(): continue
    print(i+1,'|',len(l),'|',l[:150])
