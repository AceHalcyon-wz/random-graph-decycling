
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 B'))
for i in range(b,b+12): print(i+1,'|',L[i][:420])
print('....')
c=next(i for i,l in enumerate(L) if l.startswith('## 附录 C'))
rows=[(i,l) for i,l in enumerate(L[b:c]) if l.startswith('| D-')]
import random
random.seed(1)
for i,l in random.sample(rows,10): print(i+b+1,'|',l[:420])
