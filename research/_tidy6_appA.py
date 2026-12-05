
# -*- coding: utf-8 -*-
import io, re
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
a=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
print('appA',a+1,b,'lines',b-a)
rows=[i for i in range(a,b) if L[i].startswith('|')]
print('table rows',len(rows))
tot=sum(len(L[i]) for i in rows)
print('row chars',tot)
# sub-headers
for i in range(a,b):
    if L[i].startswith('###') or (L[i].startswith('**') and len(L[i])<200):
        print(i+1,L[i][:90])
