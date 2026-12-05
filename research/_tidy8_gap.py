
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
# GAP rows
a=next(i for i,l in enumerate(L) if l.startswith('### 10.2'))
b=next(i for i,l in enumerate(L) if i>a and l.startswith('### '))
g=[i for i in range(a,b) if L[i].startswith('| **GAP')]
print('GAP rows',len(g),'bytes',sum(len(L[i]) for i in g))
for i in g:
    if len(L[i])>500: print(i+1,len(L[i]),L[i][:80])
print()
# 10.3 / other subsections
for i in range(a,b):
    if L[i].startswith('### ') or (L[i].startswith('**') and len(L[i])<120): print(i+1,L[i][:80])
