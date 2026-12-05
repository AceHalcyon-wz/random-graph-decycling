
# -*- coding: utf-8 -*-
import io
P='随机图去环数.md'
L=io.open(P,'r',encoding='utf-8',newline='').read().split('\n')
for idx in [1578,1693]:
    l=L[idx-1]
    print('---',idx,'len',len(l))
    print(repr(l[:120]))
    print(repr(l[-180:]))
    print('pipe ctx:',[ (i,repr(l[max(0,i-25):i+25])) for i,ch in enumerate(l) if ch=='|' ])
