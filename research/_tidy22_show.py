
# -*- coding: utf-8 -*-
import io
P='AGENT.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
a=next(i for i,l in enumerate(L) if l.startswith('### 6.4'))
b=next(i for i,l in enumerate(L) if l.startswith('### 6.5'))
for i in range(a,b): print(i+1,'|',L[i][:400])
