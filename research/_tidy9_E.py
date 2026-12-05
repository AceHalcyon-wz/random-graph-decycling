
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
a=next(i for i,l in enumerate(L) if l.startswith('## 附录 E'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 F'))
for i in range(a,b):
    if L[i].startswith('|'): print(i+1,'|',L[i][:600])
