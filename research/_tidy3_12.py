
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
a=next(i for i,l in enumerate(L) if l.startswith('## 12.'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
print('sec12',a+1,b,'lines',b-a)
for i in range(a,b):
    l=L[i]
    print(i+1,len(l),l[:100])
