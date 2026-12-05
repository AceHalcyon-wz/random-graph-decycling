
# -*- coding: utf-8 -*-
import io
P='AGENT.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
print('head:'); 
for i in range(0,8): print(i+1,'|',L[i][:200])
a=next(i for i,l in enumerate(L) if l.startswith('### 6.4'))
b=next(i for i,l in enumerate(L) if l.startswith('### 6.5'))
print('6.4 at',a+1,'to',b)
print('bytes',len(chr(10).join(L[a:b]).encode('utf-8')))
Q='随机图去环数.md'
L2=io.open(Q,'r',encoding='utf-8',newline='').read().split(chr(10))
c=next(i for i,l in enumerate(L2) if l.startswith('## 附录 H'))
for i in range(c,min(c+14,len(L2))): print(i+1,'|',L2[i][:300])
