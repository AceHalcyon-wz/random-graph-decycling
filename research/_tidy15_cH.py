
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split(chr(10))
a=next(i for i,l in enumerate(L) if l.startswith('## 附录 C'))
b=next(i for i,l in enumerate(L) if l.startswith('## 附录 D'))
print('C bytes',len(chr(10).join(L[a:b]).encode('utf-8')))
for i in range(a,b): print(i+1,'|',len(L[i]),'|',L[i][:200])
print('=== H rows tail ===')
c=next(i for i,l in enumerate(L) if l.startswith('## 12.'))
d=next(i for i,l in enumerate(L) if l.startswith('## 附录 A'))
Hs=[(i,l) for i,l in enumerate(L[c:d],start=c) if l.startswith('| **H-')]
print(len(Hs))
for i,l in Hs[:3]+Hs[-6:]: print(i+1,'|',len(l),'|',l[:100])
