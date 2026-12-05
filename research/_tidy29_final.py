
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
s=io.open(P,'r',encoding='utf-8',newline='').read()
L=s.split(chr(10))
print('bytes',len(s.encode('utf-8')),'split',len(L))
hs=[(i,l) for i,l in enumerate(L) if l.startswith('## ')]
for k,(i,l) in enumerate(hs):
    j=hs[k+1][0] if k+1<len(hs) else len(L)
    b=len(chr(10).join(L[i:j]).encode('utf-8'))
    print('SEC %-34s line %5d bytes %7d'%(l[3:37],i+1,b))
print()
# 9.4 compressed table head
i=next(i for i,l in enumerate(L) if '逐里程碑审稿结论压缩' in l or l.startswith('| 里程碑 |'))
for k in range(i,min(i+6,len(L))): print(k+1,'|',L[k][:180])
print()
# appendix H last rows
c=next(i for i,l in enumerate(L) if l.startswith('## 附录 H'))
for k in range(c,min(c+16,len(L))): print(k+1,'|',L[k][:150])
